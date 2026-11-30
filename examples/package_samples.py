"""Package the three verified sharded exports and their native reference renders."""

import argparse
import base64
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_STORED, ZipFile, ZipInfo

import imagecodecs
import tifffile


HERE = Path(__file__).resolve().parent
DATA_CREDIT = """Vesuvius Challenge - CT Scans of Herculaneum Papyri

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà,
Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson,
Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader,
C. Seth Parker and W. Brent Seales.

The Vesuvius Challenge released the original CT and surface geometry.
This sample retains a small window of that geometry and the CT around it.
The included TIFFs and browser images are renders of the same tissue.
The scan, derived sample and images are available under CC BY-NC 4.0.
https://creativecommons.org/licenses/by-nc/4.0/
https://scrollprize.org/data#how-to-cite
"""


def digest(data):
    return hashlib.sha256(data).hexdigest()


def render_command(name, settings):
    x, y, width, height = settings["crop_xywh"]
    flip = " --flip-normals" if settings.get("flip_normals") else ""
    return (f"vc_render_tifxyz -s surface.tifxyz -v volume.zarr -g 0 --scale 1"
            f" -n {settings['slices']} --slice-step {settings['step']}{flip} --cache-gb 1"
            f" --crop-x {x} --crop-y {y} --crop-width {width} --crop-height {height}"
            f" --tif-output rendered/{name}")


def sample_files(slug, case, record, work, renderer_commit):
    bundle = work / "bundle"
    cutout = (bundle / "cutout.json").read_bytes()
    manifest = json.loads(cutout)
    if digest(cutout) != record["sharded_ct"]["compact_manifest_sha256"]:
        raise ValueError(f"{slug} does not match the published compact manifest")
    names = ["cutout.json", "README.txt", "surface.tifxyz/meta.json",
             "surface.tifxyz/x.tif", "surface.tifxyz/y.tif", "surface.tifxyz/z.tif",
             "volume.zarr/.zattrs", "volume.zarr/.zgroup", "volume.zarr/0/.zarray",
             "volume.zarr/metadata.json"]
    files = {name: (bundle / name).read_bytes() for name in names}
    for key, checksum in manifest["volume"]["chunk_sha256"].items():
        name = "volume.zarr/" + key
        files[name] = (bundle / name).read_bytes()
        if digest(files[name]) != checksum:
            raise ValueError(f"{slug} CT chunk changed: {key}")

    instructions = [f"# Render {slug} offline", "",
                    "Open preview.html in a browser to inspect the original intensity at each pixel.",
                    "To resample the CT yourself, open a terminal inside this folder.",
                    "With the stock VC3D renderer on your PATH, run these commands.", "",
                    "```sh", "mkdir rendered"]
    reference_sums = []
    stacks = []
    for name, settings in case["renders"].items():
        result = record["renders"][name]
        frames = []
        instructions.append(render_command(name, settings))
        for filename, expected in sorted(result["tiff_sha256"].items()):
            path = work / "reference" / name / filename
            raw = path.read_bytes()
            if digest(raw) != expected:
                raise ValueError(f"{slug} reference changed: {name}/{filename}")
            files[f"reference/{name}/{filename}"] = raw
            reference_sums.append(f"{expected}  rendered/{name}/{filename}")
            plane = tifffile.imread(path)
            width, height = settings["crop_xywh"][2:]
            if plane.dtype.name != "uint8" or plane.shape != (height, width):
                raise ValueError(f"unexpected native sample format for {path}")
            frames.append(base64.b64encode(imagecodecs.png_encode(plane)).decode("ascii"))
        stacks.append({"name": name, "crop": settings["crop_xywh"], "step": settings["step"],
                       "flipped": settings.get("flip_normals", False),
                       "pitch": result["pixel_spacing_xy_um"], "filenames": sorted(result["tiff_sha256"]),
                       "frames": frames})
    instructions.extend(["```", "",
                         f"The reference TIFFs were produced by Linux x86_64 VC3D at `{renderer_commit}`.",
                         "On the same build, verify the rendered files with `sha256sum -c reference.sha256`.",
                         "Occasional one-level intensity differences were observed between Linux and Windows.",
                         "The reference folder contains the full-mesh native TIFFs for comparison.", "",
                         "cutout.json identifies the source and the retained CT box in voxel coordinates.",
                         "See DATA-LICENSE.txt for the data attribution and reuse terms.", ""])
    files["RENDER.md"] = "\n".join(instructions).encode()
    files["DATA-LICENSE.txt"] = (DATA_CREDIT + f"\nSurface\n{case['mesh']}\n\nCT\n{case['sharded_volume']}\n").encode()
    files["reference.sha256"] = ("\n".join(reference_sums) + "\n").encode()
    template = (HERE / "preview-template.html").read_text(encoding="utf-8")
    data = json.dumps({"scroll": slug, "stacks": stacks}, separators=(",", ":"))
    files["preview.html"] = template.replace("__SAMPLE_JSON__", data.replace("<", "\\u003c")).encode()
    return files


def write_archive(target, slug, files):
    # Fixed ZIP metadata and unmodified payloads make repackaging byte reproducible.
    with ZipFile(target, "x", compression=ZIP_STORED) as archive:
        for name, data in sorted(files.items()):
            item = ZipInfo(f"{slug}/{name}", date_time=(1980, 1, 1, 0, 0, 0))
            item.create_system = 3
            item.external_attr = 0o100644 << 16
            archive.writestr(item, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workdir", required=True, type=Path, help="completed sharded verification directory")
    parser.add_argument("--output", required=True, type=Path, help="new destination folder")
    args = parser.parse_args()
    if args.output.exists():
        parser.error("--output must point to a new folder")
    cases = json.loads((HERE.parent / "examples.json").read_text(encoding="utf-8"))
    results = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=args.output.parent) as temporary:
        staging = Path(temporary) / "samples"
        staging.mkdir()
        sums = []
        for slug, record in sorted(results["cases"].items()):
            files = sample_files(slug, cases[slug], record, args.workdir / slug, results["renderer_commit"])
            target = staging / f"{slug}.zip"
            write_archive(target, slug, files)
            sums.append(f"{digest(target.read_bytes())}  {target.name}")
        (staging / "SHA256SUMS").write_bytes(("\n".join(sums) + "\n").encode())
        staging.rename(args.output)


if __name__ == "__main__":
    main()
