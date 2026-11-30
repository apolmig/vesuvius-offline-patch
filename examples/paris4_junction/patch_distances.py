"""Bound the distance to the two named TIFXYZ surfaces, treated as bilinear grids."""

import heapq
import itertools

import numpy as np
import tifffile


def surface_point(corners, u, v):
    a, b, c, d = corners
    return (1 - v) * ((1 - u) * a + u * b) + v * ((1 - u) * c + u * d)


def nearest_triangle(point, vertices, uv):
    """Project onto the triangle face and each edge; also handles collapsed faces."""
    a, b, c = vertices
    edges = np.array([b - a, c - a])
    gram = edges @ edges.T
    if np.linalg.det(gram) > 1e-18:
        s, t = np.linalg.solve(gram, edges @ (point - a))
        if s >= 0 and t >= 0 and s + t <= 1:
            near = a + s * edges[0] + t * edges[1]
            return np.linalg.norm(point - near), uv[0] + s * (uv[1] - uv[0]) + t * (uv[2] - uv[0])
    candidates = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        edge = vertices[j] - vertices[i]
        length2 = edge @ edge
        t = np.clip((point - vertices[i]) @ edge / length2, 0, 1) if length2 else 0.
        near = vertices[i] + t * edge
        candidates.append((np.linalg.norm(point - near), uv[i] + t * (uv[j] - uv[i])))
    return min(candidates, key=lambda item: item[0])


UV = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])


def cell_bounds(point, corners):
    # Relative to the two affine triangles, the mixed coefficient differs by
    # at most 1/4. Subdividing halves each parameter span and quarters the error.
    projections = [nearest_triangle(point, corners[ix], UV[ix]) for ix in ([0, 1, 3], [0, 2, 3])]
    distance, uv = min(projections, key=lambda item: item[0])
    a, b, c, d = corners
    lower = max(0., distance - np.linalg.norm(a - b - c + d) / 4)
    near = surface_point(corners, *uv)
    return lower, np.linalg.norm(point - near), uv, near


def closest_grid_point(grid, point, tol=1e-4):
    """Enclose the global minimum within tol grid-coordinate units."""
    valid = np.isfinite(grid).all(axis=2) & (grid[:, :, 0] != -1)
    rows_cols = np.argwhere(valid[:-1, :-1] & valid[:-1, 1:] & valid[1:, :-1] & valid[1:, 1:])
    if not len(rows_cols):
        raise ValueError("Grid contains no complete cell")
    row, col = rows_cols.T
    cells = np.stack([grid[row, col], grid[row, col + 1], grid[row + 1, col], grid[row + 1, col + 1]], axis=1)
    # Distance to the axis-aligned bounding box is also a lower bound.
    gaps = np.maximum(np.maximum(point - cells.max(axis=1), cells.min(axis=1) - point), 0.)
    box_lower = np.linalg.norm(gaps, axis=1)
    queue = []
    counter = itertools.count()
    best = float("inf")
    nearest = None

    def consider(corners, rc, origin, span):
        nonlocal best, nearest
        lower, upper, uv, xyz = cell_bounds(point, corners)
        if upper < best:
            best = upper
            nearest = dict(cell_row_col=rc.tolist(), uv=(origin + span * uv).tolist(), xyz_l2=xyz.tolist())
        if lower < best:
            heapq.heappush(queue, (lower, next(counter), corners, rc, origin, span))

    for idx in np.argsort(box_lower):
        if box_lower[idx] >= best:
            break
        consider(cells[idx], rows_cols[idx], np.zeros(2), 1.)
    while queue and queue[0][0] < best - tol:
        _, _, corners, rc, origin, span = heapq.heappop(queue)
        for base in UV / 2:
            child = np.array([surface_point(corners, *pair) for pair in base + UV / 2])
            consider(child, rc, origin + span * base, span / 2)
    lower = min(best, queue[0][0]) if queue else best
    nearest["distance_bracket_um"] = [float(lower * 9.6), float(best * 9.6)]
    return nearest


def analyze_grid(folder, targets):
    grid = np.stack([tifffile.imread(folder / (axis + ".tif")) for axis in "xyz"], axis=-1).astype("float64")
    return {
        "grid_shape_row_col": list(grid.shape[:2]),
        "nearest": {key: closest_grid_point(grid, np.asarray(xyz) / 4) for key, xyz in targets.items()},
    }
