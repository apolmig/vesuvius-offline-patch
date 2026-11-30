"""Reproduce the full-mesh and offline VC3D renders for the two public examples."""

import argparse
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import requests
import tifffile

from scroll_window import dump, pack


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def prepare(case, work):
    bundle = work / "bundle"
    if not bundle.exists():
        pack(case["mesh"], case["volume"], case["window"], bundle)
    manifest = json.loads((bundle / "cutout.json").read_text(encoding="utf-8"))
    if (manifest["source_mesh"], manifest["source_volume"], manifest["requested_row_col_height_width"]
            ) != (case["mesh"], case["volume"], case["window"]):
        raise ValueError(f"existing bundle at {bundle} belongs to different inputs")
    full = work / "full.tifxyz"
    full.mkdir(exist_ok=True)
    with requests.Session() as http:
        for name, expected in case["full_mesh_sha256"].items():
            path = full / name
            if path.exists():
                data = path.read_bytes()
            else:
                response = http.get(f"{case['mesh']}/{name}", timeout=(15, 60))
                response.raise_for_status()
                data = response.content
            if sha256(data) != expected:
                raise ValueError(f"source digest mismatch for {path}")
            if not path.exists():
                path.write_bytes(data)


def render(binary, case, work, mode):
    bundle = work / "bundle"
    surface, volume = work / "full.tifxyz", case["volume"]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "2"
    if mode == "offline":
        surface, volume = bundle / "surface.tifxyz", bundle / "volume.zarr"
        for name in ("http_proxy", "https_proxy", "all_proxy"):
            env[name.upper()] = env[name] = "http://127.0.0.1:1"
        env["NO_PROXY"] = env["no_proxy"] = ""
    env["VC3D_CONFIG_DIR"] = str(work / mode / "config")
    Path(env["VC3D_CONFIG_DIR"]).mkdir(parents=True, exist_ok=True)
    for name, settings in case["renders"].items():
        x, y, w, h = settings["crop_xywh"]
        dest = work / mode / name
        if dest.exists():
            raise FileExistsError(f"render output already exists at {dest}. Use a fresh working directory.")
        with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
            pending = Path(tmp, "render")
            args = [str(binary), "-s", str(surface), "-v", str(volume), "-g", "0", "--scale", "1",
                    "-n", str(settings["slices"]), "--slice-step", str(settings["step"]), "--cache-gb", "1",
                    "--crop-x", str(x), "--crop-y", str(y), "--crop-width", str(w), "--crop-height", str(h),
                    "--tif-output", str(pending), "--log-path", str(dest.with_suffix(".log"))]
            if settings.get("flip_normals"):
                args.append("--flip-normals")
            try:
                subprocess.run(args, check=True, env=env, cwd=work / mode, timeout=300)
            except subprocess.TimeoutExpired as exc:
                raise RuntimeError(f"renderer timed out. See {dest.with_suffix('.log')}") from exc
            if len(list(pending.glob("*.tif"))) != settings["slices"]:
                raise ValueError(f"renderer produced an incomplete stack for {name}")
            pending.rename(dest)


def compare(work, settings, name, expected_spacing):
    online, offline = work / "reference" / name, work / "offline" / name
    names = sorted(p.name for p in online.glob("*.tif"))
    if len(names) != settings["slices"] or names != sorted(p.name for p in offline.glob("*.tif")):
        raise ValueError(f"unexpected slice count in {online} or {offline}")
    low, high = None, None
    digests = {}
    samples = nonzero = identical_files = 0
    for filename in names:
        full, patch = online / filename, offline / filename
        with tifffile.TiffFile(full) as f, tifffile.TiffFile(patch) as p:
            a, b = f.asarray(), p.asarray()
            _, _, w, h = settings["crop_xywh"]
            if a.shape != (h, w) or a.dtype != b.dtype or not np.array_equal(a, b):
                raise ValueError(f"pixel or shape mismatch in {filename}")
            for tag in ("XResolution", "YResolution", "ResolutionUnit"):
                if f.pages[0].tags[tag].value != p.pages[0].tags[tag].value:
                    raise ValueError(f"{tag} differs in {filename}")
            tags = p.pages[0].tags
            units_um = {2: 25400, 3: 10000}
            unit = int(tags["ResolutionUnit"].value)
            if unit not in units_um:
                raise ValueError(f"missing physical resolution in {filename}")
            spacing = []
            for axis in ("XResolution", "YResolution"):
                numerator, denominator = tags[axis].value
                spacing.append(units_um[unit] * denominator / numerator)
            if not np.allclose(spacing, expected_spacing, atol=1e-5, rtol=0):
                raise ValueError(f"unexpected physical pixel spacing in {filename}: {spacing}")
        digests[filename] = sha256(patch.read_bytes())
        identical_files += int(digests[filename] == sha256(full.read_bytes()))
        low = int(a.min()) if low is None else min(low, int(a.min()))
        high = int(a.max()) if high is None else max(high, int(a.max()))
        samples += a.size
        nonzero += int(np.count_nonzero(a))
    if high == low:
        raise ValueError("comparison contains only one intensity")
    return {"matching_samples": samples, "nonzero_samples": nonzero, "intensity_range": [low, high],
            "calibration_tags_match": True, "pixel_spacing_xy_um": spacing,
            "byte_identical_files": identical_files, "tiff_sha256": digests}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "reference", "offline"])
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--renderer", type=Path, help="path to vc_render_tifxyz")
    cases = json.loads(Path(__file__).with_name("examples.json").read_text(encoding="utf-8"))
    parser.add_argument("--case", choices=list(cases), help="default: both scrolls")
    args = parser.parse_args()
    if args.stage != "prepare" and (not args.renderer or not args.renderer.is_file()):
        parser.error("reference and offline require --renderer pointing to vc_render_tifxyz")
    for slug in ([args.case] if args.case else cases):
        case = cases[slug]
        work = args.workdir.resolve() / slug
        work.mkdir(parents=True, exist_ok=True)
        if args.stage == "prepare":
            prepare(case, work)
            continue
        render(args.renderer.resolve(), case, work, args.stage)
        if args.stage == "offline":
            manifest = json.loads((work / "bundle/cutout.json").read_text(encoding="utf-8"))
            report = {"mesh_http_bytes": manifest["mesh_http_bytes"],
                      "full_xyz_bytes": sum(manifest["mesh"]["source_file_bytes"][f"{c}.tif"] for c in "xyz"),
                      "volume_http_bytes": manifest["volume_http_bytes"],
                      "ct_chunks": len(manifest["volume"]["chunk_sha256"]),
                      "renders": {name: compare(work, setup, name, case["voxel_size_um"])
                                  for name, setup in case["renders"].items()}}
            dump(work / "report.json", report)
            print(f"Verified {slug}. Saved {work / 'report.json'}")


if __name__ == "__main__":
    main()
