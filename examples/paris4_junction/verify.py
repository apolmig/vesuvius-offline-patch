"""Validate the released intensities against independent representations of the scans."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct
from xml.etree import ElementTree as ET

import numpy as np
import requests
import tifffile
import zarr


def read_stack(path, record):
    with tifffile.TiffFile(path) as file:
        pixels = file.asarray()
        attributes = ET.fromstring(file.ome_metadata).find(".//{*}Pixels").attrib
        for axis in "XYZ":
            if (
                float(attributes["PhysicalSize" + axis]) != record["spacing_um"]
                or attributes["PhysicalSize" + axis + "Unit"] != "µm"
            ):
                raise ValueError("Incorrect voxel calibration")
    if (
        list(pixels.shape) != record["shape_zyx"]
        or sha256(pixels.tobytes()).hexdigest() != record["pixels_sha256"]
    ):
        raise ValueError("Stack does not match the manifest")
    return pixels


def http_range(session, url, start, stop):
    r = session.get(url, headers={"Range": f"bytes={start}-{stop - 1}"}, timeout=30)
    r.raise_for_status()
    if (
        r.status_code != 206
        or not r.headers.get("Content-Range", "").startswith(f"bytes {start}-{stop - 1}/")
        or len(r.content) != stop - start
    ):
        raise ValueError("Unexpected HTTP range response")
    return r.content


def independent_uint16(session, url, x, y):
    """Locate the one-strip TIFF sample by decoding classic TIFF tags directly."""
    header = http_range(session, url, 0, 8)
    order, magic, directory = struct.unpack("<2sHI", header)
    if (order, magic) != (b"II", 42):
        raise ValueError("Expected a classic little-endian TIFF")
    count = struct.unpack("<H", http_range(session, url, directory, directory + 2))[0]
    raw = http_range(session, url, directory + 2, directory + 2 + 12 * count)
    tags = {}
    for tag, kind, size, value in struct.iter_unpack("<HHII", raw):
        if size == 1 and kind in (3, 4):
            tags[tag] = value & 65535 if kind == 3 else value
    if (tags[256], tags[257], tags[258], tags[259], tags.get(277, 1), tags[278]) != (
        8096,
        7888,
        16,
        1,
        1,
        7888,
    ):
        raise ValueError("Unexpected source layout")
    address = tags[273] + 2 * (y * tags[256] + x)
    return struct.unpack("<H", http_range(session, url, address, address + 2))[0]


def verify(folder):
    data = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    reference, legacy = data["reference"], data["legacy"]
    native = read_stack(folder / "reference-2.400um.ome.tif", reference)
    old = read_stack(folder / "legacy-7.910um.ome.tif", legacy)
    packed_url = reference["source"].removesuffix(".zarr") + "-fast-q1-c64-v0.3.2.vcd3d.zarr/0"
    store = zarr.storage.FsspecStore.from_url(
        packed_url, read_only=True, storage_options={"client_kwargs": {"trust_env": True}}
    )
    array = zarr.open_array(store, mode="r", zarr_format=3)
    box = tuple(slice(lo, hi) for lo, hi in zip(reference["low_xyz"][::-1], reference["stop_xyz"][::-1]))
    encoded = np.asarray(array[box])
    if encoded.dtype != native.dtype or not np.array_equal(encoded, native):
        raise ValueError("Independent sharded reconstruction differs")
    lo = np.array(legacy["low_xyz"])
    hi = np.array(legacy["stop_xyz"]) - 1
    points = [lo, hi, [lo[0], hi[1], lo[2]], [hi[0], lo[1], hi[2]]]
    points.extend(np.rint(legacy["mapped_points_xyz"]).astype(int))
    points.extend(np.random.default_rng(2310).integers(lo, hi + 1, size=(12, 3)))
    samples = []
    with requests.Session() as session:
        for xyz in points:
            x, y, z = map(int, xyz)
            value = independent_uint16(session, f"{legacy['source']}/{z:05d}.tif", x, y)
            if value != old[tuple((np.array(xyz) - lo)[::-1])]:
                raise ValueError("Legacy pixel mismatch")
            samples.append({"xyz": [x, y, z], "value": value})
    report = {
        "independent_reference": packed_url,
        "reference_voxels_checked": int(native.size),
        "reference_pixels_sha256": sha256(encoded.tobytes()).hexdigest(),
        "legacy_original_tiff_spot_checks": samples,
    }
    (folder / "verification.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Verified {native.size:,} reference voxels and {len(samples)} native 16-bit legacy samples.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    verify(parser.parse_args().folder)
