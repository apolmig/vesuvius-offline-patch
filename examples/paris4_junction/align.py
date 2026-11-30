"""Measure local cross-scan registration with disjoint fit and check regions."""

import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
import tifffile


def correlation(a, b):
    a = a - a.mean()
    b = b - b.mean()
    return float((a @ b) / (np.linalg.norm(a) * np.linalg.norm(b)))


def fit(folder):
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    registration = np.asarray(manifest["legacy"]["reference_to_legacy_xyz"])
    source = tifffile.imread(folder / "reference-2.400um.ome.tif").astype("float32")
    old = tifffile.imread(folder / "legacy-7.910um.ome.tif").astype("float32")
    # Mild low-pass filter before matching a 2.4 µm acquisition to one sampled at 7.91 µm.
    blurred = gaussian_filter(source, 1.5)
    grid = np.arange(12, source.shape[0] - 12, 7)
    z, y, x = np.meshgrid(grid, grid, grid, indexing="ij")
    reference_xyz = np.stack([x.ravel(), y.ravel(), z.ravel()], axis=1)
    # Keep the central 24 voxels between octants out of both fits and checks.
    keep = (np.abs(reference_xyz - 127.5) >= 12).all(axis=1)
    reference_xyz = reference_xyz[keep]
    values = blurred[tuple(reference_xyz[:, ::-1].T)]
    if source.shape != (256, 256, 256):
        raise ValueError("Wrong reference volume")
    xyz = reference_xyz + manifest["reference"]["low_xyz"]
    mapped = xyz @ registration[:3, :3].T + registration[:3, 3] - manifest["legacy"]["low_xyz"]
    octants = (reference_xyz >= 128).astype(int) @ np.array([1, 2, 4])
    # Checkerboard split by spatial octant, independent of measured intensity.
    fit_mask = np.isin(octants, [0, 3, 5, 6])
    check_mask = ~fit_mask

    def score(mask, shift):
        positions = (mapped[mask] + shift)[:, ::-1].T
        upper = np.array(old.shape)[:, None] - 1
        if np.any(positions < 0) or np.any(positions > upper):
            raise ValueError("Interpolation would leave the native legacy crop")
        sampled = map_coordinates(old, positions, order=1, prefilter=False)
        return correlation(values[mask], sampled)

    def estimate(mask):
        coarse = max(
            itertools.product(range(-6, 7, 2), repeat=3), key=lambda d: score(mask, np.asarray(d))
        )
        result = minimize(
            lambda d: -score(mask, d),
            np.asarray(coarse, dtype=float),
            method="Powell",
            bounds=[(max(-7, d - 2), min(7, d + 2)) for d in coarse],
            options={"xtol": 1e-3, "ftol": 1e-7},
        )
        if not result.success:
            raise ValueError(result.message)
        return result.x

    shift = estimate(fit_mask)
    held = []
    for octant in [1, 2, 4, 7]:
        mask = octants == octant
        independent = estimate(mask)
        held.append(
            {
                "octant": octant,
                "points": int(mask.sum()),
                "ncc_catalog": score(mask, np.zeros(3)),
                "ncc_fitted_elsewhere": score(mask, shift),
                "best_shift_native_xyz": independent.tolist(),
                "distance_to_fit_um": float(
                    np.linalg.norm(independent - shift) * manifest["legacy"]["spacing_um"]
                ),
            }
        )
    report = {
        "method": "Zero-mean normalized cross-correlation of reference and trilinearly sampled legacy CT. Fit a translation only, in legacy voxel axes, using four non-touching interiors of octants. Check correlation at that fixed translation and the distance to independently fitted local peaks on the four held-out octants.",
        "reference_gaussian_sigma_voxels": 1.5,
        "reference_grid_step": 7,
        "training_octants": [0, 3, 5, 6],
        "training_samples": int(fit_mask.sum()),
        "validation_samples": int(check_mask.sum()),
        "fitted_shift_legacy_xyz": shift.tolist(),
        "displacement_um": float(np.linalg.norm(shift) * manifest["legacy"]["spacing_um"]),
        "training_ncc_catalog": score(fit_mask, np.zeros(3)),
        "training_ncc_shifted": score(fit_mask, shift),
        "held_out_ncc_catalog": score(check_mask, np.zeros(3)),
        "held_out_ncc_shifted": score(check_mask, shift),
        "held_out_octants": held,
        "meaning": "Image-correlation peaks measure consistency across these local subvolumes. They do not give a pointwise registration error or the identity of either papyrus branch.",
    }
    (folder / "local-registration.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    fit(parser.parse_args().folder)
