"""Test the five remaining Paris 4 legacy path directories against the requested CT box."""

import argparse
from hashlib import file_digest
import itertools
import json
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
import requests

from collect import apply_affine


ROOT = "https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/paths/"
GRID_IDS = ["20240101215220", "20240107134630", "20240109095720"]
SIZES = {
    "20240101215220": 195417673,
    "20240107134630": 26748744,
    "20240109095720": 21333384,
    "20230813_real_1": 1184631,
    "20231231235900_GP": 1057241440,
}
REAL = "20230813_real_1"
GP = "20231231235900_GP"


def cached(url, path, size):
    if path.exists() and path.stat().st_size == size:
        return path
    partial = path.with_suffix(path.suffix + ".part")
    with requests.Session() as client, partial.open("wb") as out:
        for start in range(0, size, 16 << 20):
            end = min(start + (16 << 20), size) - 1
            for attempt in range(3):
                try:
                    reply = client.get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=(10, 45))
                    reply.raise_for_status()
                    if (
                        reply.status_code != 206
                        or reply.headers.get("Content-Range") != f"bytes {start}-{end}/{size}"
                        or len(reply.content) != end - start + 1
                    ):
                        raise ValueError("Unexpected source byte range")
                    break
                except (requests.RequestException, ValueError):
                    if attempt == 2:
                        raise
            out.write(reply.content)
    partial.replace(path)
    return path


def sha(path):
    with path.open("rb") as source:
        return file_digest(source, "sha256").hexdigest()


def check_grid(path, box):
    with path.open("rb") as file:
        header = file.read(256)
    end = header.index(b"<>\n") + 3
    properties = dict(row.split(": ", 1) for row in header[: end - 3].decode().splitlines())
    if any(
        properties[key] != value
        for key, value in {"ordered": "true", "type": "double", "dim": "3", "version": "1"}.items()
    ):
        raise ValueError(f"Unexpected point grid format in {path}")
    width, height = int(properties["width"]), int(properties["height"])
    if path.stat().st_size != end + width * height * 3 * 8:
        raise ValueError("Incomplete double-precision point grid")
    points = np.memmap(path, dtype="<f8", mode="r", offset=end, shape=(height * width, 3))
    lo, hi = np.full(3, np.inf), np.full(3, -np.inf)
    for start in range(0, len(points), 200000):
        part = points[start : start + 200000]
        if not np.isfinite(part).all() or np.any(part < 0):
            raise ValueError("Invalid grid coordinates require explicit handling")
        lo, hi = np.minimum(lo, part.min(0)), np.maximum(hi, part.max(0))
    gap = np.maximum(box[0] - hi, lo - box[1]).clip(min=0)
    return {
        "grid_shape_yx": [height, width],
        "vertices": len(points),
        "min_xyz": lo.tolist(),
        "max_xyz": hi.tolist(),
        "axis_gaps_from_padded_box_voxels": gap.tolist(),
        "entire_grid_outside": bool(np.any(gap > 0)),
    }


def check_triangles(path, box, n_vertices, n_triangles):
    """AABB disjointness rules out a triangle even if all its vertices are distant."""
    vertices = np.empty((n_vertices, 3), dtype=np.float64)
    nv, nf, candidates, closest = 0, 0, 0, float("inf")
    with path.open("rb") as source:
        while block := source.read(4 << 20):
            block += source.readline()
            lines = re.findall(rb"(?m)^v ([^\r\n]+)", block)
            if lines:
                pts = np.fromstring(b" ".join(lines), dtype=float, sep=" ").reshape(len(lines), 3)
                if not np.isfinite(pts).all():
                    raise ValueError("Nonfinite vertex in source mesh")
                vertices[nv : nv + len(pts)] = pts
                nv += len(pts)
            lines = re.findall(rb"(?m)^f ([^\r\n]+)", block)
            if lines:
                indices = re.sub(rb"/[^\s]+", b"", b" ".join(lines))
                ids = np.fromstring(indices, dtype=np.int32, sep=" ").reshape(len(lines), 3)
                if ids.min() < 1 or ids.max() > nv:
                    raise ValueError("Invalid or forward OBJ vertex reference")
                tris = vertices[ids - 1]
                gaps = np.maximum(box[0] - tris.max(1), tris.min(1) - box[1]).max(1)
                candidates += int(np.count_nonzero(gaps <= 0))
                closest = min(closest, float(gaps.min()))
                nf += len(ids)
    if (nv, nf) != (n_vertices, n_triangles):
        raise ValueError(f"Unexpected OBJ geometry counts: {nv} vertices, {nf} faces")
    return {
        "vertices": nv,
        "triangles": nf,
        "min_xyz": vertices.min(0).tolist(),
        "max_xyz": vertices.max(0).tolist(),
        "triangle_aabbs_overlapping_padded_box": candidates,
        "lower_bound_chebyshev_distance_from_padded_box_voxels": max(0, closest),
    }


def audit(folder, cache):
    cache.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    registration = json.loads((folder / "local-registration.json").read_text(encoding="utf-8"))
    overlap = json.loads((folder / "legacy-overlap.json").read_text(encoding="utf-8"))
    corners = list(
        itertools.product(
            *zip(manifest["reference"]["low_xyz"], np.array(manifest["reference"]["stop_xyz"]) - 1)
        )
    )
    catalog = apply_affine(np.array(manifest["legacy"]["reference_to_legacy_xyz"]), corners)
    corners_a = np.vstack([catalog, catalog + registration["fitted_shift_legacy_xyz"]])
    corners_b = apply_affine(np.linalg.inv(overlap["legacy_1b_to_1a_xyz"]), corners_a)
    boxes = {
        key: np.array([np.floor(pts.min(0)) - 10, np.ceil(pts.max(0)) + 10])
        for key, pts in [("1A", corners_a), ("1B", corners_b)]
    }
    records = {}
    for name in [*GRID_IDS, REAL, GP]:
        grid = name in GRID_IDS
        frame = "1B" if grid else "1A"
        volume = "20230206171837" if grid else "20230205180739"
        base = ROOT + name + "/"
        if name == REAL:
            frame_source = base + name + "_webknossos.zip"
            zpath = cached(frame_source, cache / ("junction-path-" + name + "-webknossos.zip"), 316866)
            with ZipFile(zpath) as archive, archive.open(name + ".obj.nml") as file:
                header = file.read(1000)
            if (
                b'<experiment name="scroll1a"' not in header
                or b'<scale x="7.91" y="7.91" z="7.91"' not in header
            ):
                raise ValueError("Unrecognized mesh coordinate frame")
        else:
            frame_source = base + "meta.json"
            resp = requests.get(frame_source, timeout=30)
            resp.raise_for_status()
            if resp.json()["volume"] != volume:
                raise ValueError("Legacy path metadata identifies a different volume")
        filename = "pointset.vcps" if grid else name + ".obj"
        path = cached(
            base + filename, cache / ("junction-path-" + name + Path(filename).suffix), SIZES[name]
        )
        if grid:
            result = check_grid(path, boxes[frame])
        else:
            counts = (11644, 22970) if name == REAL else (6567047, 13107222)
            result = check_triangles(path, boxes[frame], *counts)
        records[name] = dict(
            coordinate_frame=frame,
            archived_volume=volume,
            frame_source=frame_source,
            source=base + filename,
            file_bytes=path.stat().st_size,
            sha256=sha(path),
            **result,
        )
    report = {
        "prior_278_directory_check": "https://github.com/ScrollPrize/villa/issues/2310#issuecomment-7178572976",
        "method": "Enclose the eight extreme reference voxel centers under both the catalog and locally corrected transformations; round outwards and add ten legacy voxels on every side. Test all grid vertices for a separating axis, or the bounding box of each original OBJ triangle. A positive axis gap rules out intersection. A box overlap alone would not prove contact.",
        "test_boxes_xyz": {k: v.tolist() for k, v in boxes.items()},
        "legacy_spacing_um": 7.91,
        "paths": records,
    }
    (folder / "legacy-path-audit.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    for name, r in records.items():
        print(
            name,
            r.get("axis_gaps_from_padded_box_voxels", r.get("triangle_aabbs_overlapping_padded_box")),
            r.get("lower_bound_chebyshev_distance_from_padded_box_voxels", ""),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument(
        "cache", type=Path, help="Directory for about 1.3 GB of original mesh and point-grid files"
    )
    args = parser.parse_args()
    audit(args.folder, args.cache)
