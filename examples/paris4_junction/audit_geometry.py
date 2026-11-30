"""Measure archived patch, fiber and winding geometry around the Paris 4 junction."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np

from patch_distances import analyze_grid


ROOT = "https://dl.ash2txt.org/datasets/spiral_datasets/PHercParis4/"
SPACE = "PHercParis4/20260411134726@L0"
TARGETS = {"junction": [23880, 15992, 40976], "A": [23872, 15992, 40976], "B": [23880, 15992, 40984]}
FIRST = np.array([23752, 15864, 40848])
LAST = FIRST + 255
PITCH = 2.4


def read_json(path):
    return json.loads(path.read_bytes())


def sources(cache):
    manifest = Path(__file__).with_name("geometry-sources.sha256")
    entries = [line.split("  ", 1) for line in manifest.read_text().splitlines()]

    def fetch(entry):
        expected, name = entry
        path = cache / name
        if path.is_file():
            data = path.read_bytes()
        else:
            with urlopen(ROOT + name, timeout=60) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError("Unexpected SHA-256 for " + name)
        if not path.is_file():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        return path

    with ThreadPoolExecutor(max_workers=4) as workers:
        return list(workers.map(fetch, entries))


def nearest_segment(start, edge, length2, target):
    t = np.clip(np.sum((target - start) * edge, axis=1) / np.where(length2 == 0, 1., length2), 0, 1)
    projection = start + t[:, None] * edge
    distances = np.linalg.norm(projection - target, axis=1)
    k = int(np.argmin(distances))
    return {"segment_index": k, "fraction": float(t[k]), "xyz_l0": projection[k].tolist(),
            "distance_um": float(distances[k] * PITCH)}


def clipped_segments(start, edge):
    """Clip every closed segment to the box joining the extreme voxel centers."""
    parallel = edge == 0
    outside = np.any(parallel & ((start < FIRST) | (start > LAST)), axis=1)
    denom = np.where(parallel, 1., edge)
    t0 = (FIRST - start) / denom
    t1 = (LAST - start) / denom
    entry = np.maximum(0., np.where(parallel, -np.inf, np.minimum(t0, t1)).max(axis=1))
    leave = np.minimum(1., np.where(parallel, np.inf, np.maximum(t0, t1)).min(axis=1))
    hit = np.flatnonzero(~outside & (entry <= leave))
    chunks = np.split(hit, np.flatnonzero(np.diff(hit) > 1) + 1) if len(hit) else []
    # Split adjacent source segments if their shared vertex lies outside the box.
    runs = []
    for chunk in chunks:
        breaks = np.flatnonzero((leave[chunk[:-1]] < 1.) | (entry[chunk[1:]] > 0.)) + 1
        for ids in np.split(chunk, breaks):
            i, j = int(ids[0]), int(ids[-1])
            first = start[i] + entry[i] * edge[i]
            last = start[j] + leave[j] * edge[j]
            positions = np.vstack([first, start[i + 1:j + 1], last])
            runs.append({"first_segment": i, "last_segment": j, "xyz_l0": positions.tolist()})
    return runs


def fibers(files):
    groups = {}
    for path in files:
        data = read_json(path)
        space = data.get("vc_open_data_coordinate_space")
        if data.get("type") != "vc3d_fiber" or space not in (None, SPACE):
            raise ValueError("Unrecognized fiber record " + path.name)
        if space and (data["vc_open_data_source_coordinate_level"],
                      data["vc_open_data_source_coordinate_scale_factor"],
                      data["vc_open_data_source_original_resolution"]) != (0, 1, PITCH):
            raise ValueError("Inconsistent coordinate metadata for " + path.name)
        group = "explicit_reference_l0" if space else "dataset_convention_only"
        if group not in groups:
            groups[group] = {"file_count": 0, "line_point_count": 0, "segment_count": 0,
                             "files_without_a_line": [], "nearest": {}, "intersections": []}
        info = groups[group]
        info["file_count"] += 1
        line = np.array(data.get("line_points", []), dtype="float64")
        info["line_point_count"] += len(line)
        if len(line) < 2:
            info["files_without_a_line"].append(path.name)
            continue
        if line.ndim != 2 or line.shape[1] != 3 or not np.isfinite(line).all():
            raise ValueError("Invalid polyline in " + path.name)
        start, edge = line[:-1], np.diff(line, axis=0)
        length2 = np.sum(edge * edge, axis=1)
        info["segment_count"] += len(edge)
        for name, xyz in TARGETS.items():
            result = nearest_segment(start, edge, length2, xyz)
            if name not in info["nearest"] or result["distance_um"] < info["nearest"][name]["distance_um"]:
                info["nearest"][name] = {"filename": path.name, **result}
        runs = clipped_segments(start, edge)
        if runs:
            classification = data.get("hv_classification", {})
            info["intersections"].append({
                "filename": path.name, "manual_tag": classification.get("manual_tag"),
                "automatic_tag": classification.get("automatic_tag"),
                "branch_links_in_record": len(data.get("branches", [])), "runs": runs,
            })
    return groups


def winding_points(path):
    records = [(key, collection["name"], number, note) for key, collection in read_json(path)["collections"].items()
               for number, note in collection.get("points", {}).items()]
    points = np.array([note["p"] for _, _, _, note in records], dtype="float64")
    if not np.isfinite(points).all():
        raise ValueError("Invalid winding point in " + path.name)
    nearest = {}
    for name, xyz in TARGETS.items():
        ds = np.linalg.norm(points - np.array(xyz) / 4, axis=1)
        i = int(ds.argmin())
        key, collection, number, _ = records[i]
        nearest[name] = {"collection_id": key, "collection_name": collection, "point_id": number,
                         "xyz_l2": points[i].tolist(), "distance_um": float(ds[i] * 9.6)}
    return {"point_count": len(points), "nearest_stored_points": nearest}


def run(cache):
    paths = sources(cache)
    patches = sorted({path.parent for path in paths if path.parent.parent.name == "verified_patches"})
    grids = {}
    for patch in patches:
        meta = read_json(patch / "meta.json")
        grids[patch.name] = {"reviewed_tag": meta["tags"]["reviewed"], **analyze_grid(patch, TARGETS)}
    point_files = [p for p in paths if p.parent == cache and p.suffix == ".json"]
    return {
        "source_root": ROOT, "source_files": len(paths), "target_xyz_l0": TARGETS,
        "coordinate_conventions": "https://scrollprize.org/data/datasets/spiral-input-PHercParis4-README.md",
        "box_extreme_centers_xyz_l0": [FIRST.tolist(), LAST.tolist()], "l0_pitch_um": PITCH,
        "bilinear_grids": grids,
        "fibers": fibers([p for p in paths if p.parent.name == "eval_fibers"]),
        "winding_point_records": {p.name: winding_points(p) for p in point_files},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = run(args.cache)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
