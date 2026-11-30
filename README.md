# Vesuvius offline patch

Export a small window of a Herculaneum scroll surface and the raw CT around it. Give the folder to another researcher and they can open it with the stock `vc_render_tifxyz`, use the same crop coordinates, and try other sampling depths offline.

On two public scrolls, the exporter read 81,529 and 509,156 bytes of mesh data. The complete coordinate TIFFs were 915,306 and 13,217,856 bytes respectively. The full-mesh and local renders produced 21 byte-identical TIFFs, including their physical calibration.

![A CT slice from each scroll rendered from the full mesh and from the offline patch. The corresponding images match.](examples/comparison.png)

## Try a patch

Use Python 3.12 and install the dependencies in a virtual environment. The exporter uses CPU and ordinary HTTP. VC3D is needed only to render the result. [VC3D releases](https://github.com/ScrollPrize/villa/releases)

```sh
python -m pip install -r requirements.txt
python scroll_window.py --mesh https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260317000000-w035_2026031718/mesh/20260317000000-on-20250728140407-9.362um.tifxyz --volume https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr --window 142 128 7 7 --out patch
vc_render_tifxyz -s patch/surface.tifxyz -v patch/volume.zarr -g 0 --scale 1 -n 5 --slice-step 1 --cache-gb 1 --crop-x 2584 --crop-y 2863 --crop-width 88 --crop-height 90 --tif-output render
```

`--window` takes **row, column, height, width** on the stored mesh grid. The native renderer's `--crop-*` arguments are in pixels on the full output canvas. In the example above, adjacent mesh vertices are about 20 output pixels apart. The bundle keeps the parent's grid dimensions, pitch and global CT coordinates, so the original crop also works on the offline pair.

If you already have native crop coordinates, pass `--render-crop 2584 2863 88 90` in place of `--window 142 128 7 7`. The exporter converts the pixel rectangle to a grid window for a level-0, scale-one render with no affine transform. For this crop the tighter window copied 12 CT chunks and reproduced the five central TIFFs. The manifest records both rectangles.

To resample the same tissue at wider intervals and in the opposite direction, use the same local files.

```sh
vc_render_tifxyz -s patch/surface.tifxyz -v patch/volume.zarr -g 0 --scale 1 -n 9 --slice-step 2 --flip-normals --cache-gb 1 --crop-x 2600 --crop-y 2870 --crop-width 52 --crop-height 46 --tif-output flipped
```

## What the folder contains

| File | Contents |
| --- | --- |
| `surface.tifxyz/` | The original float32 coordinates in the requested rectangle and a two-cell halo. Other vertices use the missing-point sentinel. Repeated empty TIFF tiles compress cheaply. |
| `volume.zarr/` | A level-0 OME-Zarr v2 volume with the original chunk keys, encoded bytes, array shape and fill value. Acquisition metadata is copied when the source supplies it. |
| `cutout.json` | Source locations, requested and retained grid bounds, CT chunk bounds, SHA-256 for each copied chunk, chunks already absent at source and bytes transferred over HTTP. |

**The CT is complete only within the recorded chunk range.** The lower chunk indexes are inclusive and the upper indexes exclusive, in Z, Y, X order. Outside that range an ordinary Zarr reader returns the source fill value, which can look like empty tissue. Keep the manifest with the data. Use a larger `--margin` when you need deeper offsets or wider interpolation support. The default is 16 level-0 voxels around the bounding box of valid retained vertices. `--halo` controls the extra mesh cells used at patch boundaries. `--max-chunks` defaults to 128 and stops unexpectedly large downloads.

The input can be a local directory or an HTTP directory that serves range requests for TIFFs. Uncompressed strips are read in bounded spans of rows, including TIFFs with a single strip. Compressed strips and tiles are decoded selectively using tifffile and Zarr. An optional mask is converted to the native first-channel validity rule and keeps its original resolution. Other ancillary channels, texture predictions, and downsampled CT levels are omitted. The source-shaped TIFFs preserve alignment at fractional mesh pitch. A renderer that allocates arrays for the full grid can still require memory proportional to the parent mesh.

For interactive online rendering the project already provides `vc_reader`. Its sparse-volume extraction script also builds local Zarr volumes from supplied surfaces. This exporter serves the case where a colleague needs a reusable **offline surface and CT pair for one grid window**, including when the full geometry is remote. [vc_reader](https://github.com/ScrollPrize/villa/tree/f7756c7/vc_reader) and [sparse-volume extraction](https://github.com/ScrollPrize/villa/blob/f7756c7/vesuvius/src/vesuvius/scripts/extract_sparse_ome_zarr.py)

## Reproduce the measurements

| Scroll | Full XYZ TIFF bytes | Mesh bytes transferred | CT bytes transferred | Copied CT chunks | Matching samples |
| --- | ---: | ---: | ---: | ---: | ---: |
| PHerc. 139, 9.362 µm | 915,306 | 81,529 | 56,634,510 | 27 | 61,128 across two renders |
| PHerc. Paris. 4, 45.532 µm | 13,217,856 | 509,156 | 25,177,259 | 12 | 31,311 |

The mesh column counts response-body bytes for the exported patch, including metadata and any read-ahead. The full XYZ column sums the three original coordinate TIFF file sizes. The reference renderer streamed the CT in both cases. The comparison measures geometry transfer against downloading those complete TIFFs. The CT column reports the exporter's actual traffic separately.

The PHerc. Paris. 4 surface has a pitch of approximately 4.217 voxels per mesh cell. Each case uses its own original acquisition metadata, and all three comparisons check the pixel array, X and Y resolution, and resolution unit. The reports include the digest of every output TIFF. [Source URLs, grid windows, native crop settings and original mesh hashes](examples.json) and [recorded results](examples/results.json)

```sh
python -m unittest -v
python verify_examples.py prepare --workdir work
python verify_examples.py reference --workdir work --renderer /path/to/vc_render_tifxyz
python verify_examples.py offline --workdir work --renderer /path/to/vc_render_tifxyz
```

The first two stages use the network. Only the verification downloads the complete reference meshes. You can disconnect before the third command. It uses local file paths and sets HTTP proxies to an unreachable loopback port for the renderer. Each scroll gets a `report.json` in its working directory. Add `--case PHerc0139` or `--case PHercParis4` to run a single example. Use a fresh working directory for a new run.

The recorded runs used the Linux x86_64 VC3D release from 3 November 2026, commit `f7756c7`, Python 3.12.16 and the pinned dependencies. Both offline runs completed in a new Linux network namespace with no route to the internet. All six native render processes exited successfully. The Windows x64 release produced byte-identical online and local pairs on the same three cases, but its processes stayed open after writing the TIFFs on the test machine. Across the Linux and Windows builds, 285 of the 92,439 output samples differed by one grayscale level. Compare an offline stack with a reference produced on the same platform. [Renderer source at the tested revision](https://github.com/ScrollPrize/villa/blob/f7756c7/volume-cartographer/apps/src/vc_render_tifxyz.cpp)

## Credits and licenses

OpenAI Codex wrote and tested this implementation for GitHub contributor @apolmig. The code is distributed under the [MIT license](LICENSE).

The example scans and the derived comparison figure are under CC BY-NC 4.0. The figure shows reconstructed CT intensity, and the experiment evaluates rendering reproducibility. The data and the original geometry were released by the Vesuvius Challenge. [Data attribution](https://scrollprize.org/data#how-to-cite) and [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker and W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge.
