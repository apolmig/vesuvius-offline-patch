# PHerc. Paris. 4 junction

This package contains the exact CT box requested for the junction at reference XYZ `[23880, 15992, 40976]`, plus the corresponding part of the original 16-bit legacy scan. The published 1.129 µm scan ends about 6.16 mm before even the nearest corner of this box along its X axis. The identity of the two papyrus branches remains open. [Original data request](https://github.com/ScrollPrize/villa/issues/2310)

## Inspect the crops

Extract the ZIP, open `review.html` in a recent browser and choose both OME-TIFFs. The viewer verifies both files, then shows axial, coronal and sagittal views. Use the coordinate sliders or jump to either of the two branch samples. The legacy row can use the published affine or the locally fitted translation. Both TIFFs also open directly in an OME-aware image viewer. [Download the research package](https://github.com/apolmig/vesuvius-offline-patch/releases/tag/paris4-junction-v1)

![Three orthogonal slices through the junction in the 2.400 µm reference scan and the registered 7.910 µm legacy scan.](overview.png)

| Acquisition | Native crop | ZYX shape | Stored intensities |
| --- | --- | --- | --- |
| Reference `20260411134726`, 78 keV, 2.400 µm | XYZ lower `[23752, 15864, 40848]`, upper `[24008, 16120, 41104]` | 256 × 256 × 256 | 8-bit, as published |
| Legacy 1A `20230205180739`, 54 keV, 7.910 µm | XYZ lower `[2254, 1820, 3505]`, upper `[2391, 1957, 3611]` | 106 × 137 × 137 | 16-bit, read from 106 original TIFF planes |

Lower bounds are inclusive and upper bounds exclusive. Coordinates are zero-based voxel centers. The reference cube spans 0.6144 mm on each side. Add the listed lower XYZ coordinate to an image’s local XYZ index to recover its position in the parent scan. The three requested locations in the reference cube are `[128,128,128]` for the junction, `[120,128,128]` for A and `[128,128,136]` for B. The cubical reference crop involves no spatial interpolation. The legacy TIFF likewise stays on its original sampling grid. [Reference acquisition](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/volumes/20260411134726-2.400um-0.2m-78keV-masked.zarr/metadata.json) and [legacy scan](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumes/20230205180739/meta.json)

## Coverage and alignment

Applying the inverse of the published 1.129 µm-to-reference affine to all eight extreme voxel centers places the box at X 37,811.85 through 38,360.67 in the fine export. Its last valid X index is 32,353. The other published 2.400 µm acquisition at 137 keV also misses the box. Its mapped X range starts at 14,382 in a volume 8,431 voxels wide, and the entire box has negative Z. These results apply to those two released volumes. The reference source is a masked, windowed 8-bit reconstruction. The original grayscale values of the 7.910 µm comparison scan are available in the separate 16-bit TIFF. [Fine scan transform](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/volumes/20260608103018-1.129um-0.2m-78keV-masked.zarr/transform.json), [137 keV transform](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/volumes/20260323153942-2.400um-0.2m-137keV-masked.zarr/transform.json) and [Vesuvius export procedure](https://github.com/ScrollPrize/open-data)

The catalog affine maps the junction to legacy XYZ `[2321.798, 1888.032, 3557.658]`. Its RMS residual on its 24 fitting landmarks is 2.45 legacy voxels. For a local check we fitted a translation of `[+0.056, −1.563, +0.618]` legacy voxels on 13,500 CT samples from four octants of the box. On 13,500 different samples from the other four octants, normalized correlation rose from 0.608 to 0.764. All four improved individually. Their independently fitted correlation peaks lay 0.61 to 4.46 µm from the fitted translation. These are local image-alignment measurements. Identifying a continuous surface between A and B still requires a trace. [Published reference-to-legacy transform](https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHercParis4/volumes/20260411134726-2.400um-0.2m-78keV-masked.zarr/transform.json)

`manifest.json` records the crop bounds, affines, exact point locations, source identifiers and pixel hashes. `source-metadata/` includes the checked byte ranges, original export window and mask details. `local-registration.json` gives the fit settings and individual held-out results. `verification.json` records an independent comparison of all 16,777,216 reference voxels against the sharded acquisition and 19 direct byte-level checks of the original 16-bit legacy TIFFs.

## Where the five remaining legacy paths fall

An earlier check covered 278 of the 283 directories in the legacy path archive. We examined the five it set aside. We enclosed the requested cube under both the catalog transform and the local correction, rounded the bounds outwards and added ten 7.910 µm voxels on each side. The expanded XYZ boxes are `[2256,1820,3507]` through `[2388,1954,3608]` in 1A and `[2511,1894,10314]` through `[2643,2028,10416]` in 1B. [Earlier 278-directory check](https://github.com/ScrollPrize/villa/issues/2310#issuecomment-7178572976) and [original path archive](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/paths/)

| Source | Geometry checked | Result |
| --- | --- | --- |
| 1A, `20230813_real_1` | All 22,970 original OBJ triangles. The accompanying WebKnossos file identifies the 1A frame. | Every triangle is at least 804 voxels from the expanded box along a separating axis. |
| 1A, `20231231235900_GP` | All 13,107,222 original Grand Prize mesh triangles | Every triangle is at least 303.05 voxels (2.39 mm or more) from the expanded box along a separating axis. |
| 1B, `20240101215220`, `20240107134630`, `20240109095720` | All 10,145,816 vertices of the three ordered grids | The grids end at Z 6807, 6800 and 7200. The nearest one ends 3,114 voxels below the expanded box. |

For 1B we used the published community rigid transform to 1A. We checked it at this junction using 9,261 original 16-bit samples from the overlapping halves. Correlation was 0.861 with the transform as published. Shifting by ten 1A voxels along each axis in turn gave correlations from −0.057 to 0.512. The five paths therefore supply no archived surface through the requested box under the tested registrations. Branch identity remains unresolved. `legacy-overlap.json` and `legacy-path-audit.json` contain the transforms, source hashes, bounds and counts. [Community registration and author’s measurements](https://github.com/ScrollPrize/villa/issues/2312#issuecomment-7217192829)

## Reproduce

From the root of the [source repository](https://github.com/apolmig/vesuvius-offline-patch), use Python 3.12 in a virtual environment. Collection, independent verification and the two legacy checks fetch public sources. The path check caches about 1.3 GB of original meshes and point grids. Alignment, packaging and viewing run offline.

```sh
python -m pip install -r examples/paris4_junction/requirements.txt
python examples/paris4_junction/collect.py junction-output
python examples/paris4_junction/verify.py junction-output
python examples/paris4_junction/align.py junction-output
python examples/paris4_junction/check_legacy_overlap.py junction-output
python examples/paris4_junction/audit_paths.py junction-output junction-path-cache
python examples/paris4_junction/build.py junction-output Paris4-junction-CT.zip
```

## Data and credit

The Vesuvius Challenge released the scans. This package crops the published reconstructions, packages them as OME-TIFF and adds a cross-scan alignment estimate and a visual review. The scans and derived views carry the original CC BY-NC 4.0 license. OpenAI Codex prepared and tested the package for @apolmig. The accompanying code is MIT-licensed. [Data attribution](https://scrollprize.org/data#how-to-cite), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) and [code license](https://github.com/apolmig/vesuvius-offline-patch/blob/main/LICENSE)

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker and W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge.
