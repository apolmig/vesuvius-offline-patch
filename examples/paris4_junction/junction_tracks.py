"""Read the two original packed machine tracks and the published comparison raster."""

import argparse
import hashlib
import json
from pathlib import Path
import struct
from urllib.request import Request, urlopen

import numcodecs
import numpy as np


BASE = "https://dl.ash2txt.org/datasets/spiral_datasets/PHercParis4/tracks/"
STORE = BASE + "2um_ds2_ps256_surf_v2.dbm.vctracks/"
RASTER = BASE + "2um_ds2_ps256_tracks.zarr/"
ROWS = [(166444, 128849019564, "horizontal"), (13465064, 8254927145898, "vertical")]
TARGETS = {"junction": [5970, 3998, 10244], "A": [5968, 3998, 10244], "B": [5970, 3998, 10246]}


def byte_range(name, start, size, count, log):
    end = start + size - 1
    with urlopen(Request(STORE + name, headers={"Range": f"bytes={start}-{end}"}), timeout=30) as response:
        if response.status != 206 or response.headers["Content-Range"] != f"bytes {start}-{end}/{count}":
            raise ValueError("Server did not return the requested range of " + name)
        data = response.read(size + 1)
    if len(data) != size:
        raise ValueError("Unexpected range length")
    log.append({"file": name, "byte_bounds_inclusive": [start, end],
                "sha256": hashlib.sha256(data).hexdigest()})
    return data


def read_tracks():
    with urlopen(STORE + "metadata.json", timeout=30) as response:
        metadata = json.load(response)
    n, points = metadata["track_count"], metadata["point_count"]
    tracks, coordinates = [], []
    for row, expected, name in ROWS:
        log = []
        source_id, = struct.unpack("<Q", byte_range("source_ids.u64", row * 8, 8, n * 8, log))
        begin, end = struct.unpack("<qq", byte_range("offsets.i64", row * 8, 16, (n + 1) * 8, log))
        family, = struct.unpack("<b", byte_range("family_codes.i8", row, 1, n, log))
        zrange = struct.unpack("<ii", byte_range("z_bounds.i32", row * 8, 8, n * 8, log))
        raw = byte_range("coordinates.i32", begin * 12, (end - begin) * 12, points * 12, log)
        xyz = np.frombuffer(raw, dtype="<i4").reshape(-1, 3)[:, ::-1]
        if source_id != expected or family != {"horizontal": 0, "vertical": 1}[name]:
            raise ValueError("Packed store row has changed")
        if tuple(zrange) != (xyz[:, 2].min(), xyz[:, 2].max()):
            raise ValueError("Stored Z bounds differ from vertices")
        positions = {k: np.flatnonzero(np.all(xyz == p, axis=1)).tolist() for k, p in TARGETS.items()}
        coordinates.append(set(map(tuple, xyz.tolist())))
        tracks.append({
            "family": name, "source_id": source_id, "packed_row": row, "point_offsets_half_open": [begin, end],
            "target_vertex_indices": positions, "xyz_l2": xyz.tolist(), "source_bytes": log,
        })
    with urlopen(RASTER + ".zattrs", timeout=30) as response:
        attrs = json.load(response)
    with urlopen(RASTER + "0/.zarray", timeout=30) as response:
        array = json.load(response)
    shape = np.array(array["chunks"])
    zyx = np.array(list(TARGETS.values()))[:, ::-1]
    block = zyx // shape
    if not np.all(block == block[0]) or array["order"] != "C":
        raise ValueError("Unexpected comparison chunk layout")
    chunk_url = RASTER + "0/" + array["dimension_separator"].join(map(str, block[0]))
    with urlopen(chunk_url, timeout=30) as response:
        raw = response.read()
    labels = np.frombuffer(numcodecs.get_codec(array["compressor"]).decode(raw), dtype=array["dtype"]).reshape(shape)
    values = {k: int(labels[tuple(v % shape)]) for k, v in zip(TARGETS, zyx)}
    return {
        "packed_store": STORE, "packing_code": "https://github.com/ScrollPrize/villa/blob/"
        "fc2482c0f131da27bcaa0bbbae2af22fbe7b87d1/spiral-fitting/tracks.py",
        "kind": "machine-extracted skeleton curves from intersecting surface-prediction slabs",
        "reference": "PHercParis4/20260411134726", "xyz_l2_pitch_um": 9.6,
        "l0_per_l2": 4, "target_xyz_l2": TARGETS, "tracks": tracks,
        "shared_vertex_positions_xyz_l2": [list(p) for p in sorted(coordinates[0] & coordinates[1])],
        "comparison_raster": {"chunk": chunk_url, "sha256": hashlib.sha256(raw).hexdigest(),
                              "labels": values, "label_mode": attrs["label_mode"],
                              "overlap_policy": attrs["overlap_policy"]},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(read_tracks(), indent=2) + "\n", encoding="utf-8")
