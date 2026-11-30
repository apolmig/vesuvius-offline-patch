"""Rebuild the CT evidence package requested in ScrollPrize/villa#2310."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import itertools
import json
from pathlib import Path
import sys
import uuid

import numpy as np
import tifffile
import zarr

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scroll_window import Store, copy_volume, dump

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/volumes/"
REFERENCE = "20260411134726-2.400um-0.2m-78keV-masked.zarr"
FINE = "20260608103018-1.129um-0.2m-78keV-masked.zarr"
OTHER = "20260323153942-2.400um-0.2m-137keV-masked.zarr"
LEGACY = "https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumes/20230205180739"
LOW = np.array([23752, 15864, 40848])
STOP = LOW + 256
POINTS = np.array([[23880, 15992, 40976], [23872, 15992, 40976], [23880, 15992, 40984]])
POINT_NAMES = ["junction", "branch_a", "branch_b"]


def fetch_json(store, name, folder, filename):
    data = store.read(name)
    (folder / filename).write_bytes(data)
    return json.loads(data)


def apply_affine(affine, xyz):
    return np.asarray(xyz) @ affine[:3, :3].T + affine[:3, 3]


def registration(volume, folder, stem):
    store = Store(BUCKET + volume)
    values = fetch_json(store, "transform.json", folder, stem + "-transform.json")
    array = fetch_json(store, "0/.zarray", folder, stem + "-array.json")
    matrix = np.vstack([values["transformation_matrix"], [0, 0, 0, 1]])
    residual = apply_affine(matrix, values["moving_landmarks"]) - values["fixed_landmarks"]
    rms = float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))
    store.http.close()
    return (
        matrix,
        array["shape"][::-1],
        {
            "landmarks": len(residual),
            "fixed_volume": values["fixed_volume"],
            "in_sample_rms_fixed_voxels": rms,
        },
    )


def ome_stack(path, pixels, spacing):
    content_id = sha256(pixels.tobytes(order="C")).hexdigest()
    metadata = {"axes": "ZYX", "UUID": str(uuid.uuid5(uuid.NAMESPACE_URL, path.name + "/" + content_id))}
    for axis in "XYZ":
        metadata["PhysicalSize" + axis] = spacing
        metadata["PhysicalSize" + axis + "Unit"] = "µm"
    tifffile.imwrite(
        path,
        pixels,
        ome=True,
        metadata=metadata,
        photometric="minisblack",
        compression="zlib",
        compressionargs={"level": 6},
    )


def legacy_plane(z, lo, stop, volume=LEGACY, shape_yx=(7888, 8096)):
    """Read one rectangular window from the original little-endian 16-bit TIFF."""
    name = f"{z:05d}.tif"
    source = Store(volume)
    try:
        with source.open_tiff(name) as handle:
            with tifffile.TiffFile(handle) as tif:
                page = tif.pages[0]
                if not (
                    tif.byteorder == "<"
                    and page.shape == shape_yx
                    and page.dtype == np.uint16
                    and page.compression == 1
                    and page.samplesperpixel == 1
                    and page.predictor == 1
                    and not page.is_tiled
                    and len(page.dataoffsets) == 1
                ):
                    raise ValueError(f"Unexpected TIFF layout in {name}")
                width = page.imagewidth
                # One contiguous range per image, retaining only the requested columns.
                start = page.dataoffsets[0] + 2 * (int(lo[1]) * width + int(lo[0]))
                stop_byte = page.dataoffsets[0] + 2 * ((int(stop[1]) - 1) * width + int(stop[0]))
                handle.seek(start)
                data = handle.read(stop_byte - start)
                if len(data) != stop_byte - start:
                    raise ValueError(f"Incomplete TIFF window for {name}")
        rows, columns = int(stop[1] - lo[1]), int(stop[0] - lo[0])
        raw = np.frombuffer(data, dtype="<u2")
        cropped = np.ndarray((rows, columns), dtype="<u2", buffer=raw, strides=(2 * width, 2)).copy()
        return (
            z,
            cropped,
            {
                "file": name,
                "source_byte_range": [start, stop_byte],
                "range_sha256": sha256(data).hexdigest(),
                "pixels_sha256": sha256(cropped.tobytes()).hexdigest(),
            },
        )
    finally:
        source.http.close()


def collect(output):
    output.mkdir(parents=True, exist_ok=False)
    sources = output / "source-metadata"
    sources.mkdir()
    reference = Store(BUCKET + REFERENCE)
    ref_matrix, ref_shape, ref_fit = registration(REFERENCE, sources, "reference")
    fine_matrix, fine_shape, fine_fit = registration(FINE, sources, "fine")
    other_matrix, other_shape, other_fit = registration(OTHER, sources, "137keV")
    acquisition = fetch_json(reference, "metadata.json", sources, "reference-acquisition.json")
    old = Store(LEGACY)
    legacy_meta = fetch_json(old, "meta.json", sources, "legacy-acquisition.json")
    old.http.close()
    if not np.all(STOP <= ref_shape) or legacy_meta["voxelsize"] != 7.91:
        raise ValueError("Unexpected input coordinates or spacing")
    corners = np.array(list(itertools.product(*zip(LOW, STOP - 1))))
    coverage = {}
    for name, matrix, shape, fit in [
        (FINE, np.linalg.inv(fine_matrix), fine_shape, fine_fit),
        (OTHER, np.linalg.solve(other_matrix, ref_matrix), other_shape, other_fit),
    ]:
        loc = apply_affine(matrix, corners)
        coverage[name] = {
            "reference_to_volume_xyz": matrix.tolist(),
            "volume_shape_xyz": shape,
            "landmark_fit": fit,
            "mapped_points_xyz": apply_affine(matrix, POINTS).tolist(),
            "mapped_box_voxel_center_min_xyz": loc.min(axis=0).tolist(),
            "mapped_box_voxel_center_max_xyz": loc.max(axis=0).tolist(),
        }
    legacy_corners = apply_affine(ref_matrix, corners)
    lo = np.floor(legacy_corners.min(axis=0)).astype(int) - 12
    stop = np.ceil(legacy_corners.max(axis=0)).astype(int) + 13
    if np.any(lo < 0) or np.any(
        stop > [legacy_meta["width"], legacy_meta["height"], legacy_meta["slices"]]
    ):
        raise ValueError("Legacy crop extends beyond its scan")
    manifest = {
        "request": "https://github.com/ScrollPrize/villa/issues/2310",
        "axis_convention": "Coordinates and affine matrices use XYZ voxel centers at integer indices. TIFF arrays use ZYX. Integer crop bounds are lower inclusive, upper exclusive.",
        "reference": {
            "source": BUCKET + REFERENCE,
            "spacing_um": 2.4,
            "low_xyz": LOW.tolist(),
            "stop_xyz": STOP.tolist(),
            "export": acquisition["zarr_export"],
        },
        "points_reference_xyz": dict(zip(POINT_NAMES, POINTS.tolist())),
        "legacy": {
            "source": LEGACY,
            "spacing_um": 7.91,
            "low_xyz": lo.tolist(),
            "stop_xyz": stop.tolist(),
            "reference_to_legacy_xyz": ref_matrix.tolist(),
            "landmark_fit": ref_fit,
            "mapped_points_xyz": apply_affine(ref_matrix, POINTS).tolist(),
        },
        "coverage": coverage,
    }
    legacy_pixels = np.empty(tuple((stop - lo)[::-1]), dtype="<u2")
    plane_hashes = []
    with ThreadPoolExecutor(max_workers=3) as executor:
        planes = [executor.submit(legacy_plane, z, lo, stop) for z in range(int(lo[2]), int(stop[2]))]
        # Use the existing exporter's exact-source crop while the legacy strips are arriving.
        clipped = output / "reference.zarr"
        clipped.mkdir()
        copied = copy_volume(
            reference, clipped, (LOW, STOP - 1), margin=0, max_chunks=48, compact_ct=True
        )
        dump(sources / "reference-chunks.json", copied)
        region = tuple(slice(int(a), int(b)) for a, b in zip(LOW[::-1], STOP[::-1]))
        pixels = np.asarray(zarr.open_array(str(clipped / "0"), mode="r")[region])
        if pixels.shape != (256, 256, 256) or pixels.dtype != np.uint8:
            raise ValueError("Unexpected reference export")
        ome_stack(output / "reference-2.400um.ome.tif", pixels, 2.4)
        for future in planes:
            z, plane, record = future.result()
            legacy_pixels[z - lo[2]] = plane
            plane_hashes.append(record)
    reference.http.close()
    ome_stack(output / "legacy-7.910um.ome.tif", legacy_pixels, 7.91)
    for key, array in [("reference", pixels), ("legacy", legacy_pixels)]:
        manifest[key].update(
            {
                "dtype": str(array.dtype),
                "shape_zyx": list(array.shape),
                "pixels_sha256": sha256(array.tobytes(order="C")).hexdigest(),
                "minimum": int(array.min()),
                "maximum": int(array.max()),
            }
        )
    dump(sources / "legacy-ranges.json", plane_hashes)
    dump(output / "manifest.json", manifest)
    print(json.dumps({k: manifest[k]["pixels_sha256"] for k in ("reference", "legacy")}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "output", type=Path, help="A new directory for the two native CT crops and their metadata"
    )
    collect(parser.parse_args().output)
