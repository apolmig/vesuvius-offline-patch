"""Reproduce the full-mesh and offline VC3D renders for the two public examples."""

import argparse
import hashlib
import itertools
import json
import math
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import requests
import tifffile
import zarr

from scroll_window import dump, pack


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def prepare(case, work, compact_ct):
    bundle = work / "bundle"
    if not bundle.exists():
        pack(case["mesh"], case["volume"], case["window"], bundle, compact_ct=compact_ct)
    manifest = json.loads((bundle / "cutout.json").read_text(encoding="utf-8"))
    if (manifest["source_mesh"], manifest["source_volume"], manifest["requested_row_col_height_width"]
            ) != (case["mesh"], case["volume"], case["window"]):
        raise ValueError(f"existing bundle at {bundle} belongs to different inputs")
    if ("valid_start_zyx" in manifest["volume"]) != compact_ct:
        raise ValueError(f"existing bundle at {bundle} uses a different CT mode")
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


def compare_ct(baseline, compact):
    """Independently decode the two packages and compare every voxel in the touched chunks."""
    whole_meta, small_meta = [json.loads((bundle / "cutout.json").read_text(encoding="utf-8"))
                              for bundle in (baseline, compact)]
    for key in ("source_mesh", "source_volume", "requested_row_col_height_width", "halo_cells", "ct_margin_voxels", "mesh"):
        if whole_meta[key] != small_meta[key]:
            raise ValueError(f"baseline and compact input differ for {key}")
    whole_box, small_box = whole_meta["volume"], small_meta["volume"]
    for key in ("chunk_start_zyx", "chunk_stop_zyx", "source_shape_zyx", "chunk_shape_zyx", "absent_at_source"):
        if whole_box[key] != small_box[key]:
            raise ValueError(f"the packages cover different CT chunks ({key})")
    if "source_byte_ranges" in whole_box or not (whole_box["chunk_sha256"].keys()
            == small_box.get("source_byte_ranges", {}).keys() == small_box["chunk_sha256"].keys()):
        raise ValueError("the baseline must contain the unmodified source chunks for this compact bundle")
    whole_dir, small_dir = [bundle / "volume.zarr" for bundle in (baseline, compact)]
    if sha256((whole_dir / "0/.zarray").read_bytes()) != small_box["source_array_sha256"]:
        raise ValueError("source array metadata changed")
    for key, digest in whole_box["chunk_sha256"].items():
        data = (whole_dir / key).read_bytes()
        segment = small_box["source_byte_ranges"][key]
        if (sha256(data) != digest
                or sha256(data[segment["start_byte"]:segment["stop_byte"]]) != segment["sha256"]
                or sha256((small_dir / key).read_bytes()) != small_box["chunk_sha256"][key]):
            raise ValueError(f"invalid chunk or source range digest for {key}")
    whole, small = [zarr.open_array(folder / "0", mode="r") for folder in (whole_dir, small_dir)]
    if (whole.shape, whole.chunks, whole.dtype) != (small.shape, small.chunks, small.dtype):
        raise ValueError("the Zarr grids differ")
    retained = untouched = 0
    for key in itertools.product(*(range(a, b) for a, b in zip(whole_box["chunk_start_zyx"], whole_box["chunk_stop_zyx"]))):
        bounds = [(k * step, min((k + 1) * step, limit)) for k, step, limit in zip(key, whole.chunks, whole.shape)]
        chunk = tuple(slice(a, b) for a, b in bounds)
        interior = tuple(slice(max(a, lo) - a, min(b, hi) - a)
                         for (a, b), lo, hi in zip(bounds, small_box["valid_start_zyx"], small_box["valid_stop_zyx"]))
        reference = whole[chunk]
        expected = np.full_like(reference, whole.fill_value)
        expected[interior] = reference[interior]
        np.testing.assert_array_equal(small[chunk], expected)
        kept = expected[interior].size
        retained += kept
        untouched += expected.size - kept
    size = [hi - lo for lo, hi in zip(small_box["valid_start_zyx"], small_box["valid_stop_zyx"])]
    if retained != math.prod(size):
        raise ValueError("incomplete CT comparison")
    return {"verified_voxels_in_box": retained, "verified_fill_voxels_outside_box_in_touched_chunks": untouched,
            "whole_manifest_sha256": sha256((baseline / "cutout.json").read_bytes()),
            "compact_manifest_sha256": sha256((compact / "cutout.json").read_bytes()),
            "whole_volume_http_bytes": whole_meta["volume_http_bytes"], "whole_volume_http_requests": whole_meta["volume_http_requests"],
            "compact_volume_http_bytes": small_meta["volume_http_bytes"], "compact_volume_http_requests": small_meta["volume_http_requests"],
            "whole_bundle_bytes": sum(p.stat().st_size for p in baseline.rglob("*") if p.is_file()),
            "compact_bundle_bytes": sum(p.stat().st_size for p in compact.rglob("*") if p.is_file())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "reference", "offline"])
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--renderer", type=Path, help="path to vc_render_tifxyz")
    parser.add_argument("--compact-ct", action="store_true", help="prepare a compact CT export")
    parser.add_argument("--baseline-workdir", type=Path,
                        help="during compact offline verification, also compare voxels with a whole-chunk export")
    cases = json.loads(Path(__file__).with_name("examples.json").read_text(encoding="utf-8"))
    parser.add_argument("--case", choices=list(cases), help="default: both scrolls")
    args = parser.parse_args()
    if args.stage != "prepare" and (not args.renderer or not args.renderer.is_file()):
        parser.error("reference and offline require --renderer pointing to vc_render_tifxyz")
    if args.compact_ct and args.stage != "prepare":
        parser.error("--compact-ct applies to prepare")
    if args.baseline_workdir and args.stage != "offline":
        parser.error("--baseline-workdir applies to offline")
    for slug in ([args.case] if args.case else cases):
        case = cases[slug]
        work = args.workdir.resolve() / slug
        work.mkdir(parents=True, exist_ok=True)
        if args.stage == "prepare":
            prepare(case, work, args.compact_ct)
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
            if args.baseline_workdir:
                report["ct_comparison"] = compare_ct(args.baseline_workdir.resolve() / slug / "bundle", work / "bundle")
            dump(work / "report.json", report)
            print(f"Verified {slug}. Saved {work / 'report.json'}")


if __name__ == "__main__":
    main()
