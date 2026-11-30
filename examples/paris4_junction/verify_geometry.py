"""Cross-check the six surface minima and the set of fiber segments entering the crop."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
import tifffile

from audit_geometry import FIRST, LAST, SPACE, TARGETS


def independent_surface_distance(grid, target):
    cells = np.stack([grid[:-1, :-1], grid[:-1, 1:], grid[1:, :-1], grid[1:, 1:]], axis=2).reshape(-1, 4, 3)
    cells = cells[np.isfinite(cells).all(axis=(1, 2)) & (cells[:, :, 0] != -1).all(axis=1)]
    gap = np.maximum(np.maximum(cells.min(axis=1) - target, target - cells.max(axis=1)), 0)
    bounds = np.linalg.norm(gap, axis=1)
    best = np.inf
    for k in np.argsort(bounds):
        if bounds[k] >= best:
            break
        a, b, c, d = cells[k]
        du, dv, twist = b - a, c - a, a - b - c + d

        def objective(pair):
            u, v = pair
            delta = a + u * du + v * dv + u * v * twist - target
            return delta @ delta, 2 * np.array([delta @ (du + v * twist), delta @ (dv + u * twist)])

        for seed in ((0, 0), (1, 0), (0, 1), (1, 1), (.5, .5)):
            fit = minimize(objective, seed, method="L-BFGS-B", jac=True, bounds=[(0, 1)] * 2,
                           options={"ftol": 1e-14, "gtol": 1e-10})
            best = min(best, np.sqrt(fit.fun))
    return best * 9.6


def intersecting_indices(line):
    # Separating-axis test for a box and a segment, independent of slab clipping.
    extent = (LAST - FIRST) / 2
    mid = (line[:-1] + line[1:] - FIRST - LAST) / 2
    half = np.diff(line, axis=0) / 2
    mag = np.abs(half)
    keep = np.all(np.abs(mid) <= extent + mag, axis=1)
    for i, j in ((0, 1), (1, 2), (2, 0)):
        keep &= np.abs(mid[:, i] * half[:, j] - mid[:, j] * half[:, i]) <= extent[i] * mag[:, j] + extent[j] * mag[:, i]
    return set(np.flatnonzero(keep))


def check(cache, output):
    results = json.loads(output.read_bytes())
    counter = 0
    for name, grid_info in results["bilinear_grids"].items():
        patch = cache / "verified_patches" / name
        grid = np.stack([tifffile.imread(patch / (c + ".tif")) for c in "xyz"], axis=-1).astype(float)
        for key, xyz in TARGETS.items():
            answer = independent_surface_distance(grid, np.array(xyz) / 4)
            lower, upper = grid_info["nearest"][key]["distance_bracket_um"]
            if not lower - 1e-8 <= answer <= upper + 1e-8:
                raise AssertionError((name, key, answer, (lower, upper)))
            counter += 1
    nearest = {}
    total, hits = 0, 0
    inputs = Path(__file__).with_name("geometry-sources.sha256").read_text().splitlines()
    for row in inputs:
        name = row.split("  ", 1)[1]
        if not name.startswith("eval_fibers/"):
            continue
        file = cache / name
        data = json.loads(file.read_bytes())
        group = "explicit_reference_l0" if data.get("vc_open_data_coordinate_space") == SPACE else "dataset_convention_only"
        line = np.array(data["line_points"])
        crossing = intersecting_indices(line)
        expected = {i for obj in results["fibers"][group]["intersections"] if obj["filename"] == file.name
                    for run in obj["runs"] for i in range(run["first_segment"], run["last_segment"] + 1)}
        if crossing != expected:
            raise AssertionError((file.name, crossing, expected))
        total += len(line) - 1
        hits += len(crossing)
        # Work out the distance along a unit direction, measuring longitudinal
        # distance from the midpoint rather than a parameter from the start.
        edges = np.diff(line, axis=0)
        lengths = np.linalg.norm(edges, axis=1)
        dirs = edges / np.where(lengths == 0, 1, lengths)[:, None]
        mids = (line[:-1] + line[1:]) / 2
        for key, target in TARGETS.items():
            along = np.clip(np.sum((target - mids) * dirs, axis=1), -lengths / 2, lengths / 2)
            gap = np.linalg.norm(target - mids - along[:, None] * dirs, axis=1)
            nearest[group, key] = min(nearest.get((group, key), np.inf), float(gap.min() * 2.4))
    for (group, key), value in nearest.items():
        if abs(value - results["fibers"][group]["nearest"][key]["distance_um"]) > 1e-7:
            raise AssertionError((group, key, value))
    print(f"Verified {counter} surface minima, {total} fiber segments and {hits} segment intersections.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    check(args.cache, args.results)
