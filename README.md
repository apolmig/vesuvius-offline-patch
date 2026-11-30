# Vesuvius offline patch

Export a small window of a Herculaneum scroll surface and the raw CT around it. Give the folder to another researcher and they can open it with the stock `vc_render_tifxyz`, use the same crop coordinates, and try other sampling depths offline.

On three public scrolls, reading the Challenge's compressed acquisitions used 55.0% to 65.0% fewer CT download bytes than exporting the same voxel boxes from the raw acquisitions. The offline folders were 1.39 to 9.53 MB. With the network disconnected, stock VC3D reproduced all 28 full-mesh reference TIFFs byte for byte, including their physical calibration.

![A CT slice from each of three scrolls, rendered from the full mesh and raw CT, and from the offline patch made from compressed CT. Each pair matches.](examples/comparison.png)

## A requested junction in PHerc. Paris. 4

A researcher asked for a 256-voxel cube where two branches of papyrus might meet. The package contains the exact cube from the 2.400 µm acquisition, an original 16-bit crop from a second scan, and two machine-extracted tracks that share the requested junction voxel. An offline viewer lets a reviewer follow each track on the CT. The identity of the papyrus branches remains open. [Download the scans and viewer](https://github.com/apolmig/vesuvius-offline-patch/releases/tag/paris4-junction-v2), [coordinates and verification](examples/paris4_junction/README.md) and [original request](https://github.com/ScrollPrize/villa/issues/2310)

## Try a patch

Download one of the [three ready-to-open samples](https://github.com/apolmig/vesuvius-offline-patch/releases/tag/samples-v1). Extract the ZIP and open `preview.html` to step through the surface slices and read the CT intensity at any pixel. This works offline in a browser. The ZIP also contains the original reference TIFFs, the local CT and surface, and the commands in `RENDER.md` to resample them with stock VC3D. The smallest sample, PHerc. Paris. 4, is about 1.5 MB.

Use Python 3.12 and install the dependencies in a virtual environment. The exporter uses CPU and ordinary HTTP. VC3D is needed only to render the result. [VC3D releases](https://github.com/ScrollPrize/villa/releases)

```sh
python -m pip install -r requirements.txt
python scroll_window.py --mesh https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/segments/20260317000000-w035_2026031718/mesh/20260317000000-on-20250728140407-9.362um.tifxyz --volume https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr --window 142 128 7 7 --out patch
vc_render_tifxyz -s patch/surface.tifxyz -v patch/volume.zarr -g 0 --scale 1 -n 5 --slice-step 1 --cache-gb 1 --crop-x 2584 --crop-y 2863 --crop-width 88 --crop-height 90 --tif-output render
```

`--window` takes **row, column, height, width** on the stored mesh grid. The native renderer's `--crop-*` arguments are in pixels on the full output canvas. In the example above, adjacent mesh vertices are about 20 output pixels apart. The bundle keeps the parent's grid dimensions, pitch and global CT coordinates, so the original crop also works on the offline pair.

Add `--compact-ct` to keep the voxel box around the selected tissue and its margin in a local Blosc/Zstd Zarr v2 volume. The Challenge publishes many scans in two formats.

- For raw, unfiltered Zarr v2 CT, the exporter makes at most one range GET per intersecting chunk. It supports numeric arrays with an explicit fill value and C or Fortran storage order. The default mode copies complete encoded v2 chunks and also works with compressed v2 inputs.
- For the Challenge's sharded VC-Delta3D Zarr v3 acquisitions, give `--volume` the URL ending in `.vcd3d.zarr` and add `--compact-ct`. The exporter checks each needed shard index, fetches its selected compressed frames, and decodes them with the Challenge's codec. It preserves the source coordinates, inner chunk grid, measured voxel values and acquisition metadata in the local v2 folder. The three tested acquisitions use lossless quantization (`q1`). [Challenge codec and sharded format](https://github.com/ScrollPrize/vc-delta3d)

If you already have native crop coordinates, pass `--render-crop 2584 2863 88 90` in place of `--window 142 128 7 7`. The exporter converts the pixel rectangle to a grid window for a level-0, scale-one render with no affine transform. For this crop the tighter window copied 12 CT chunks and reproduced the five central TIFFs. The manifest records both rectangles.

To resample the same tissue at wider intervals and in the opposite direction, use the same local files.

```sh
vc_render_tifxyz -s patch/surface.tifxyz -v patch/volume.zarr -g 0 --scale 1 -n 9 --slice-step 2 --flip-normals --cache-gb 1 --crop-x 2600 --crop-y 2870 --crop-width 52 --crop-height 46 --tif-output flipped
```

## What the folder contains

| File | Contents |
| --- | --- |
| `surface.tifxyz/` | The original float32 coordinates in the requested rectangle and a two-cell halo. Other vertices use the missing-point sentinel. Repeated empty TIFF tiles compress cheaply. |
| `volume.zarr/` | A level-0 OME-Zarr v2 volume with original coordinates and fill value. Acquisition metadata is copied when the source supplies it. The default v2 mode also retains the original chunk bytes. |
| `cutout.json` | Source locations, retained region, SHA-256 for each output chunk, absent source chunks and HTTP payload sizes. Compact exports record each source range and its digest. Sharded exports also identify the original physical shard, its size, and the location and SHA-256 of its index. |

**Use the manifest to identify measured tissue.** For a default export, CT is complete between `chunk_start_zyx` and `chunk_stop_zyx`, in chunk units. For a compact export, CT is complete between `valid_start_zyx` and `valid_stop_zyx`, in voxels. Both ranges use inclusive lower and exclusive upper bounds. Outside the retained region an ordinary Zarr reader returns the source fill value, which can look like empty tissue. Increase `--margin` for deeper offsets or wider interpolation support. The default is 16 level-0 voxels around the bounding box of valid retained vertices. `--halo` controls the extra mesh cells used at patch boundaries. `--max-chunks` defaults to 128 and stops unexpectedly large downloads.

The input can be a local directory or an HTTP directory that serves range requests for TIFFs. Uncompressed strips are read in bounded spans of rows, including TIFFs with a single strip. Compressed strips and tiles are decoded selectively using tifffile and Zarr. An optional mask is converted to the native first-channel validity rule and keeps its original resolution. Other ancillary channels, texture predictions, and downsampled CT levels are omitted. The source-shaped TIFFs preserve alignment at fractional mesh pitch. A renderer that allocates arrays for the full grid can still require memory proportional to the parent mesh.

For interactive online rendering the project already provides `vc_reader`. Its sparse-volume extraction script also builds local Zarr volumes from supplied surfaces. This exporter serves the case where a colleague needs a reusable **offline surface and CT pair for one grid window**, including when the full geometry is remote. [vc_reader](https://github.com/ScrollPrize/villa/tree/f7756c7/vc_reader) and [sparse-volume extraction](https://github.com/ScrollPrize/villa/blob/f7756c7/vesuvius/src/vesuvius/scripts/extract_sparse_ome_zarr.py)

## Reproduce the measurements

| Scroll | Full XYZ TIFF bytes | Mesh bytes transferred | CT bytes transferred | Copied CT chunks | Matching samples |
| --- | ---: | ---: | ---: | ---: | ---: |
| PHerc. 139, 9.362 µm | 915,306 | 81,529 | 56,634,510 | 27 | 61,128 across two renders |
| PHerc. 211, 9.362 µm | 310,002 | 93,183 | 25,177,659 | 12 | 84,000 |
| PHerc. Paris. 4, 45.532 µm | 13,217,856 | 509,156 | 25,177,259 | 12 | 31,311 |

The mesh column counts transferred object bytes for the exported patch, including metadata and read-ahead. The full XYZ column sums the three original coordinate TIFF file sizes. The reference renderer streamed the raw CT in each case. The CT column reports the exporter's transfer for a default whole-chunk export.

All three modes used the same mesh window, halo and 16-voxel CT margin per scroll. Folder size sums the byte lengths of every file, including the manifest. CT requests include metadata reads and shard headers.

| Scroll | Raw, whole CT download | Raw, compact CT download | Sharded, compact CT download | CT requests, raw / sharded | Sharded offline folder | Original voxels checked |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PHerc. 139 | 56,634,510 B | 32,703,735 B | 13,238,647 B | 32 / 58 | 9,526,025 B | 11,038,500 |
| PHerc. 211 | 25,177,659 B | 13,849,243 B | 6,230,382 B | 17 / 32 | 7,857,779 B | 8,922,480 |
| PHerc. Paris. 4 | 25,177,259 B | 7,065,653 B | 2,475,032 B | 17 / 16 | 1,385,249 B | 1,620,381 |

Stock Zarr decoded all 21,581,361 retained voxels directly from the remote sharded acquisitions. They matched the offline exports and the corresponding voxels in the original raw acquisitions. A separate check verified the source fill value across all 33,206,735 voxels outside the boxes in the touched output chunks. Each export touched two physical shards. The PHerc. 211 pair totaled 827.25 MB, of which the exporter needed only the two indexes and 60 selected frames.

The PHerc. Paris. 4 surface has a pitch of approximately 4.217 voxels per mesh cell. Each comparison checks the pixel array, X and Y resolution, and resolution unit. The reports include the digest of every output TIFF. [Source URLs, grid windows, native crop settings and original mesh hashes](examples.json) and [recorded results](examples/results.json)

```sh
python -m unittest -v
python verify_examples.py prepare --workdir work
python verify_examples.py reference --workdir work --renderer /path/to/vc_render_tifxyz
python verify_examples.py offline --workdir work --renderer /path/to/vc_render_tifxyz
```

The first two stages use the network. Only the verification downloads the complete reference meshes. You can disconnect before the third command. It uses local file paths and sets HTTP proxies to an unreachable loopback port for the renderer. Each scroll gets a `report.json` in its working directory. Add `--case PHerc0211`, for example, to run one scroll. Use a fresh working directory for a new run.

These commands build from the sharded acquisition, check it independently with stock Zarr, and compare native TIFFs and voxel values against the raw acquisition. For a compact export from raw CT, use `--compact-ct` on the first command and omit the second command.

```sh
python verify_examples.py prepare --sharded-ct --workdir compact
python verify_examples.py check-sharded-source --workdir compact
python verify_examples.py reference --workdir compact --renderer /path/to/vc_render_tifxyz
python verify_examples.py offline --workdir compact --baseline-workdir work --renderer /path/to/vc_render_tifxyz
```

To rebuild the comparison figure from these native renders, install Matplotlib and run `python examples/plot_comparison.py compact examples/comparison.png`.

To reproduce the sample ZIPs and their SHA-256 file from the recorded sharded exports and full-mesh reference renders, run `python examples/package_samples.py --workdir compact --output samples`. Each ZIP includes the source attribution, reuse terms, reference file checksums and native render commands for that scroll.

The recorded native runs used the Linux x86_64 VC3D release from 3 November 2026, commit `f7756c7`, and Python 3.12.16. The sharded exports produced 28 byte-identical TIFFs across four renders, totaling 176,439 samples. All four offline runs completed in a Linux network namespace with no route to the internet. On the earlier two-scroll Windows check, the x64 release produced matching reference and offline pairs and stayed running after writing the TIFFs. Across Linux and Windows, 285 of those 92,439 samples differed by one grayscale level. Compare an offline stack with a reference produced on the same platform. [Renderer source at the tested revision](https://github.com/ScrollPrize/villa/blob/f7756c7/volume-cartographer/apps/src/vc_render_tifxyz.cpp)

## Credits and licenses

OpenAI Codex wrote and tested this implementation for GitHub contributor @apolmig. The code is distributed under the [MIT license](LICENSE).

The example scans and the derived comparison figure are under CC BY-NC 4.0. The figure shows reconstructed CT intensity, and the experiment evaluates rendering reproducibility. The data and the original geometry were released by the Vesuvius Challenge. [Data attribution](https://scrollprize.org/data#how-to-cite) and [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker and W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge.
