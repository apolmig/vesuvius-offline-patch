"""Plot the central native TIFFs from a verified sharded example directory."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import tifffile
from matplotlib import patheffects


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workdir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cases = json.loads((Path(__file__).resolve().parents[1] / "examples.json").read_text(encoding="utf-8"))
    rows = [("PHerc0139", "PHerc. 139", 200), ("PHerc0211", "PHerc. 211", 200),
            ("PHercParis4", "PHerc. Paris. 4", 1000)]
    fig, axes = plt.subplots(3, 3, figsize=(8.5, 7.1), width_ratios=(0.85, 1.35, 1.35))
    fig.subplots_adjust(left=0.035, right=0.985, bottom=0.07, top=0.93, wspace=0.07, hspace=0.13)
    for col, title in enumerate(("Full mesh and raw CT", "Offline crop from sharded CT"), 1):
        axes[0, col].set_title(title, fontsize=12, color="#18233a", weight="bold", pad=10)
    for idx, (slug, label, bar_um) in enumerate(rows):
        case = cases[slug]
        slice_index = case["renders"]["central"]["slices"] // 2
        spacing = case["voxel_size_um"]
        axes[idx, 0].axis("off")
        axes[idx, 0].text(0, 0.75, label, fontsize=12, color="#18233a", weight="bold")
        axes[idx, 0].text(0, 0.49, f"{spacing:g} µm per voxel\nSlice {slice_index:02d}",
                          fontsize=10, linespacing=1.5, color="#435268")
        images = [tifffile.imread(args.workdir / slug / mode / "central" / f"{slice_index:02d}.tif")
                  for mode in ("reference", "offline")]
        np.testing.assert_array_equal(*images)
        for ax, data in zip(axes[idx, 1:], images):
            ax.imshow(data, cmap="gray", vmin=0, vmax=255, interpolation="nearest")
            ax.axis("off")
            y = data.shape[0] - 5
            line, = ax.plot([4, 4 + bar_um / spacing], [y, y], color="white", lw=2, solid_capstyle="butt")
            line.set_path_effects([patheffects.withStroke(linewidth=3.5, foreground="#151515")])
            scale_label = "1 mm" if bar_um == 1000 else f"{bar_um} µm"
            text = ax.text(4, y - 3, scale_label, color="white", fontsize=7, weight="bold")
            text.set_path_effects([patheffects.withStroke(linewidth=1.8, foreground="#151515")])
    fig.text(0.035, 0.022, "All panels use the same 8-bit grayscale. Scale bars use the acquisition voxel size.",
             fontsize=9, color="#435268")
    fig.savefig(args.output, dpi=145, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
