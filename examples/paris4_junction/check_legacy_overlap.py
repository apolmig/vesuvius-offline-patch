"""Check the published community 1B-to-1A transform against original CT around this junction."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import itertools
import json
from pathlib import Path

import numpy as np
import requests
from scipy.ndimage import map_coordinates
import tifffile

from align import correlation
from collect import LEGACY, apply_affine, legacy_plane


B_VOLUME = LEGACY.rsplit("/", 1)[0] + "/20230206171837"
COMMUNITY = "https://paris4-scan-registration.aashim91.chatgpt.site/registration.json"
COMMUNITY_SHA = "8e2949a784d2b7ece4aafc99e6144c580602cdc56471be0d29c9874f16de493b"


def check(folder):
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    source = requests.get(COMMUNITY, timeout=25)
    source.raise_for_status()
    if sha256(source.content).hexdigest() != COMMUNITY_SHA:
        raise ValueError("The community registration has changed. Review its new parameters first.")
    study = source.json()
    target = study["targets"]["1a"]
    if study["source"]["id"] != "20230206171837" or target["id"] != "20230205180739":
        raise ValueError("Unexpected source or target volume")
    matrix = np.asarray(target["matrix_xyz"])
    reference_to_a = np.asarray(manifest["legacy"]["reference_to_legacy_xyz"])
    reference_to_b = np.linalg.solve(matrix, reference_to_a)
    center = np.rint(apply_affine(reference_to_b, manifest["points_reference_xyz"]["junction"])).astype(
        int
    )
    half = 20
    low, stop = center - half, center + half + 1
    meta = requests.get(B_VOLUME + "/meta.json", timeout=25)
    meta.raise_for_status()
    original = meta.json()
    if any(low < 0) or any(stop > [original["width"], original["height"], original["slices"]]):
        raise ValueError("Junction is outside legacy 1B")
    (folder / "source-metadata" / "legacy-1b-acquisition.json").write_bytes(meta.content)
    z_samples = np.arange(low[2], stop[2], 2)
    y, x = np.mgrid[low[1] : stop[1] : 2, low[0] : stop[0] : 2]
    samples, coordinates, records = [], [], []
    with ThreadPoolExecutor(max_workers=4) as pool:
        jobs = [
            pool.submit(
                legacy_plane, int(z), low, stop, B_VOLUME, (original["height"], original["width"])
            )
            for z in z_samples
        ]
        for job in jobs:
            z, plane, record = job.result()
            samples.append(plane[::2, ::2].ravel())
            coordinates.append(np.column_stack((x.ravel(), y.ravel(), np.full(x.size, z))))
            records.append(record)
    (folder / "source-metadata" / "legacy-1b-ranges.json").write_text(
        json.dumps(records, indent=2) + "\n", encoding="utf-8"
    )
    fixed = tifffile.imread(folder / "legacy-7.910um.ome.tif").astype(float)
    observed = np.concatenate(samples).astype(float)
    mapped = apply_affine(matrix, np.concatenate(coordinates)) - manifest["legacy"]["low_xyz"]

    def score(delta):
        points = (mapped + delta)[:, ::-1].T
        if np.any(points < 0) or np.any(points > np.array(fixed.shape)[:, None] - 1):
            raise ValueError("A displaced comparison would leave the native 1A crop")
        matched = map_coordinates(fixed, points, order=1, prefilter=False)
        return correlation(observed, matched)

    shifts = [s * a for a in np.eye(3, dtype=int) for s in (-10, 10)]
    corners = np.array(
        list(
            itertools.product(
                *zip(manifest["reference"]["low_xyz"], np.array(manifest["reference"]["stop_xyz"]) - 1)
            )
        )
    )
    b_corners = apply_affine(reference_to_b, corners)
    report = {
        "registration_published_by_github": "Annenberg-Grindr",
        "registration_publication": "https://github.com/ScrollPrize/villa/issues/2312#issuecomment-7217192829",
        "registration_source": COMMUNITY,
        "registration_source_sha256": COMMUNITY_SHA,
        "source_1b": B_VOLUME,
        "legacy_1b_to_1a_xyz": matrix.tolist(),
        "reference_to_1b_xyz": reference_to_b.tolist(),
        "reference_junction_in_1b_xyz": apply_affine(
            reference_to_b, manifest["points_reference_xyz"]["junction"]
        ).tolist(),
        "reference_box_in_1b_min_xyz": b_corners.min(axis=0).tolist(),
        "reference_box_in_1b_max_xyz": b_corners.max(axis=0).tolist(),
        "correlation_method": "Original 16-bit 1B samples at integer centers every two voxels in a 41-voxel box, compared with trilinearly interpolated original 16-bit 1A. The published rigid transform is used without fitting on this box.",
        "test_box_1b_low_xyz": low.tolist(),
        "test_box_1b_stop_xyz": stop.tolist(),
        "samples": len(observed),
        "ncc_published_transform": score(np.zeros(3)),
        "displaced_controls": [
            {"additional_1a_voxels_xyz": d.tolist(), "ncc": score(d)} for d in shifts
        ],
    }
    (folder / "legacy-overlap.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(
        json.dumps(
            {
                k: report[k]
                for k in (
                    "reference_junction_in_1b_xyz",
                    "samples",
                    "ncc_published_transform",
                    "displaced_controls",
                )
            }
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
