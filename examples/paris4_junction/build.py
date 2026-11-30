"""Create the offline browser review, contact sheet and distribution ZIP."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from shutil import copyfile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import map_coordinates
import tifffile


HERE = Path(__file__).resolve().parent
NAMES = {"reference": "reference-2.400um.ome.tif", "legacy": "legacy-7.910um.ome.tif"}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inspect_stack(path, meta):
    with tifffile.TiffFile(path) as file:
        if file.byteorder != "<":
            raise ValueError("Browser preview expects little-endian TIFF")
        pixels = file.asarray()
        if (
            list(pixels.shape) != meta["shape_zyx"]
            or sha256(pixels.tobytes()).hexdigest() != meta["pixels_sha256"]
        ):
            raise ValueError(f"{path.name} differs from the recorded native crop")
        strips = []
        for item in file.pages:
            page = item.aspage() if isinstance(item, tifffile.TiffFrame) else item
            if (
                int(page.compression) not in (8, 32946)
                or page.predictor != 1
                or len(page.dataoffsets) != 1
                or page.is_tiled
                or page.shape != pixels.shape[1:]
            ):
                raise ValueError("Expected one ordinary Deflate strip per plane")
            strips.append([page.dataoffsets[0], page.databytecounts[0]])
    info = {
        "filename": path.name,
        "sha256": digest(path),
        "low": meta["low_xyz"],
        "shape": list(pixels.shape),
        "bytes": pixels.dtype.itemsize,
        "strips": strips,
        "range": np.percentile(pixels, [1, 99]).tolist(),
    }
    return pixels, info


def contact_sheet(image, data, path):
    reference = image["reference"]
    legacy = image["legacy"]
    matrix = np.array(data["matrix"])
    old_low = np.array(data["legacy"]["low"])
    shift = np.array(data["shift"])
    reference_low = np.array(data["reference"]["low"])
    center = np.array(data["points"]["junction"]) - reference_low
    canvas = Image.new("RGB", (856, 696), "#f7f6f1")
    draw = ImageDraw.Draw(canvas)
    heading = ImageFont.load_default(size=28)
    label = ImageFont.load_default(size=17)
    small = ImageFont.load_default(size=14)
    draw.text((20, 12), "PHerc. Paris. 4", font=heading, fill="#20291f")
    draw.text((20, 52), "Junction in reference XYZ [23880, 15992, 40976]", font=label, fill="#34463b")
    columns = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]
    for i, (h, v, fixed) in enumerate(columns):
        x0 = 20 + i * 280
        xyz = np.empty((3, 256, 256), dtype=float)
        rows, cols = np.indices((256, 256))
        xyz[h], xyz[v], xyz[fixed] = cols, rows, center[fixed]
        local_legacy = (
            matrix[:3, :3] @ (xyz.reshape(3, -1) + reference_low[:, None])
            + (matrix[:3, 3] - old_low + shift)[:, None]
        )
        native = reference[tuple(xyz[::-1].astype(int))]
        sampled = map_coordinates(
            legacy.astype(float), local_legacy[::-1], order=1, prefilter=False
        ).reshape(256, 256)
        for name, values, top in [("reference", native, 108), ("legacy", sampled, 399)]:
            lo, hi = data[name]["range"]
            scaled = np.rint((values.astype(float) - lo) * 255 / (hi - lo))
            patch = Image.fromarray(np.clip(scaled, 0, 255).astype("uint8")).convert("RGB")
            target = ImageDraw.Draw(patch)
            cx, cy = int(center[h]), int(center[v])
            for line in [
                (cx - 8, cy, cx - 2, cy),
                (cx + 2, cy, cx + 8, cy),
                (cx, cy - 8, cx, cy - 2),
                (cx, cy + 2, cx, cy + 8),
            ]:
                target.line(line, fill="#4dfcd8")
            canvas.paste(patch, (x0, top))
        title = ("Axial XY", "Coronal XZ", "Sagittal YZ")[i]
        draw.text((x0, 81), title, font=label, fill="#20291f")
    draw.text(
        (20, 370), "Reference scan, 2.400 micrometers per voxel, 78 keV", font=small, fill="#20291f"
    )
    draw.text(
        (20, 663),
        "Independent scan, 7.910 micrometers per voxel, 54 keV, with the local translation",
        font=small,
        fill="#20291f",
    )
    canvas.save(path, optimize=True)


def build(folder, archive):
    manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
    alignment = json.loads((folder / "local-registration.json").read_text(encoding="utf-8"))
    checks = json.loads((folder / "verification.json").read_text(encoding="utf-8"))
    if checks["reference_voxels_checked"] != int(np.prod(manifest["reference"]["shape_zyx"])):
        raise ValueError("Incomplete reference verification")
    images, layout = {}, {}
    for name, filename in NAMES.items():
        images[name], layout[name] = inspect_stack(folder / filename, manifest[name])
    layout.update(
        matrix=manifest["legacy"]["reference_to_legacy_xyz"],
        shift=alignment["fitted_shift_legacy_xyz"],
        points=manifest["points_reference_xyz"],
    )
    tracks = json.loads((HERE / "track-records.json").read_bytes())["tracks"]
    layout["tracks"] = [
        {"family": t["family"], "id": str(t["source_id"]),
         "xyz": [[4 * v for v in point] for point in t["xyz_l2"]]}
        for t in tracks
    ]
    template = (HERE / "review.template.html").read_text(encoding="utf-8")
    if template.count("__LAYOUT__") != 1:
        raise ValueError("Missing review template slot")
    (folder / "review.html").write_text(
        template.replace('"__LAYOUT__"', json.dumps(layout, separators=(",", ":"))), encoding="utf-8"
    )
    contact_sheet(images, layout, folder / "overview.png")
    geometry_files = ["geometry-results.json", "geometry-sources.sha256", "track-records.json", "geometry.png"]
    for name in ["README.md", *geometry_files]:
        copyfile(HERE / name, folder / name)
    files = [
        folder / n
        for n in (
            *NAMES.values(),
            "manifest.json",
            "local-registration.json",
            "verification.json",
            "legacy-overlap.json",
            "legacy-path-audit.json",
            "overview.png",
            "review.html",
            "README.md",
            *geometry_files,
        )
    ]
    files.extend(sorted((folder / "source-metadata").glob("*.json")))
    sums = folder / "SHA256SUMS"
    sums.write_text(
        "".join(f"{digest(p)}  {p.relative_to(folder).as_posix()}\n" for p in files), encoding="utf-8"
    )
    # A fixed timestamp gives matching archive headers across independent rebuilds.
    with ZipFile(archive, "w", compression=ZIP_DEFLATED, compresslevel=6) as out:
        for p in sorted(files + [sums]):
            info = ZipInfo(p.relative_to(folder).as_posix(), date_time=(2026, 11, 30, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            out.writestr(info, p.read_bytes(), compress_type=ZIP_DEFLATED, compresslevel=6)
    print(f"{archive.name}  {archive.stat().st_size:,} bytes  {digest(archive)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("archive", type=Path)
    args = parser.parse_args()
    build(args.folder, args.archive)
