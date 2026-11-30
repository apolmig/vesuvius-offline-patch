"""Draw CT-plane intersections and orthogonal projections of nearby archived records."""

import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
import tifffile

from audit_geometry import FIRST, LAST, TARGETS


SCALE = 1.25
PANEL = 320
PALETTE = ["#42dbea", "#ffae4e"]
INK = "#182a31"
FIBER = "#ad3987"
PLANES = [(0, 1, 2, "Axial XY"), (0, 2, 1, "Coronal XZ"), (1, 2, 0, "Sagittal YZ")]


def cuts(grid, axis, value):
    valid = np.isfinite(grid).all(axis=2) & (grid[:, :, 0] != -4)
    row, col = np.nonzero(valid[:-1, :-1] & valid[:-1, 1:] & valid[1:, :-1] & valid[1:, 1:])
    cells = np.stack([grid[row, col], grid[row, col + 1], grid[row + 1, col], grid[row + 1, col + 1]], axis=1)
    lo, hi = cells.min(axis=1), cells.max(axis=1)
    use = (lo[:, axis] <= value) & (hi[:, axis] >= value) & np.all(hi >= FIRST, axis=1) & np.all(lo <= LAST, axis=1)
    t = np.linspace(0, 1, 9)
    u, v = t[None, :, None], t[:, None, None]
    for a, b, c, d in cells[use]:
        fine = (1 - v) * ((1 - u) * a + u * b) + v * ((1 - u) * c + u * d)
        quads = np.stack([fine[:-1, :-1], fine[:-1, 1:], fine[1:, :-1], fine[1:, 1:]], axis=2).reshape(-1, 4, 3)
        for ix in ([0, 1, 3], [0, 2, 3]):
            for triangle in quads[:, ix]:
                pts = []
                for m, n in ((0, 1), (1, 2), (2, 0)):
                    start, end = triangle[m], triangle[n]
                    if (start[axis] <= value < end[axis]) or (end[axis] <= value < start[axis]):
                        pts.append(start + (end - start) * ((value - start[axis]) / (end[axis] - start[axis])))
                if len(pts) == 2:
                    yield pts


def font(size):
    return ImageFont.load_default(size=size)


def draw_label(draw, pos, label, size=16):
    draw.text(pos, label, font=font(size), fill=INK)


def figure(cache, native, results, output):
    data = json.loads(results.read_bytes())
    scan = tifffile.imread(native)
    if scan.shape != (256, 256, 256) or scan.dtype != np.uint8:
        raise ValueError("Expected original reference TIFF from the junction package")
    lo, hi = np.percentile(scan, [1, 99])
    xyz = np.array(TARGETS["junction"])
    grids = []
    for name, record in data["bilinear_grids"].items():
        folder = cache / "verified_patches" / name
        grid = np.stack([tifffile.imread(folder / (ax + ".tif")) for ax in "xyz"], axis=-1)
        grids.append((grid.astype("float64") * 4, np.asarray(record["nearest"]["junction"]["xyz_l2"]) * 4))
    hits = [run for obj in data["fibers"]["explicit_reference_l0"]["intersections"] for run in obj["runs"]]
    canvas = Image.new("RGB", (1072, 909), "#faf9f5")
    draw = ImageDraw.Draw(canvas)
    draw_label(draw, (28, 16), "PHerc. Paris. 4   |   Geometry around the junction", 29)
    draw_label(draw, (29, 60), "CT through the junction with the two named patch surfaces intersected at each slice.")
    for i, (h, v, fixed, title) in enumerate(PLANES):
        left = 28 + i * 350
        draw_label(draw, (left, 92), title + "   |   " + "XYZ"[fixed] + " = " + str(xyz[fixed]), 17)
        plane = np.take(scan, xyz[fixed] - FIRST[fixed], axis=2 - fixed)
        image = Image.fromarray(np.clip((plane.astype(float) - lo) * 255 / (hi - lo), 0, 255).astype("uint8"))
        image = image.resize((PANEL, PANEL), Image.Resampling.BILINEAR).convert("RGB")
        marks = ImageDraw.Draw(image)

        def pixel(point):
            q = np.asarray(point) - FIRST
            return ((q[h] + .5) * SCALE - .5, (q[v] + .5) * SCALE - .5)

        for (grid, _), color in zip(grids, PALETTE):
            for p, q in cuts(grid, fixed, xyz[fixed]):
                marks.line([pixel(p), pixel(q)], fill=color, width=2)
        x, y = pixel(xyz)
        for dx, dy in ((0, 1), (0, -1), (1, 0), (-1, 0)):
            marks.line([(x + 3 * dx, y + 3 * dy), (x + 9 * dx, y + 9 * dy)], fill="black", width=4)
            marks.line([(x + 3 * dx, y + 3 * dy), (x + 9 * dx, y + 9 * dy)], fill="white", width=2)
        canvas.paste(image, (left, 122))

        diagram = Image.new("RGB", (PANEL, PANEL), "#e9edf0")
        marks = ImageDraw.Draw(diagram)
        marks.rectangle((0, 0, PANEL - 1, PANEL - 1), outline="#70878b")
        for run in hits:
            marks.line([pixel(p) for p in run["xyz_l0"]], fill=FIBER, width=4)
        for (_, point), color in zip(grids, PALETTE):
            x, y = pixel(point)
            marks.ellipse((x-5, y-5, x+5, y+5), fill=color, outline=INK, width=2)
        x, y = pixel(TARGETS["A"])
        marks.rectangle((x-3, y-3, x+3, y+3), fill="#faf9f5", outline=INK, width=2)
        x, y = pixel(TARGETS["B"])
        marks.polygon([(x, y-5), (x+5, y+4), (x-5, y+4)], fill=INK)
        bar = 100 / 2.4 * SCALE
        bar_start = PANEL - 14 - bar
        marks.line((bar_start, PANEL - 19, PANEL - 14, PANEL - 19), fill=INK, width=3)
        marks.text((bar_start, PANEL - 41), "0.1 mm", font=font(14), fill=INK)
        canvas.paste(diagram, (left, 529))

    for i, (color, label) in enumerate(zip(PALETTE, ["Patch ending in _9", "Patch ending in _15"])):
        x = 29 + i * 238
        draw.line((x, 462, x + 29, 462), fill=color, width=5)
        draw_label(draw, (x + 38, 451), label)
    draw_label(draw, (516, 451), "White cross marks the junction.")
    draw_label(draw, (29, 496), "Projections through the full cube. Dots show the nearest points on the patches to the junction.")
    draw.line((29, 878, 58, 878), fill=FIBER, width=4)
    draw_label(draw, (67, 867), "Fiber 000096 inside the cube")
    draw.rectangle((378, 874, 386, 882), outline=INK, width=2)
    draw_label(draw, (396, 867), "Branch sample A")
    draw.polygon([(625, 872), (631, 883), (619, 883)], fill=INK)
    draw_label(draw, (640, 867), "Branch sample B")
    canvas.save(output, optimize=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cache", "native", "results", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    figure(args.cache, args.native, args.results, args.output)
