"""Offline regression tests using small, generated mesh and CT inputs."""

import hashlib
import itertools
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import requests
import tifffile
import zarr

from scroll_window import RangeFile, Store, dump, grid_window_for_crop, pack, read_window


class PatchTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.mesh = self.root / "source.tifxyz"
        self.scan = self.root / "source.zarr"
        self.out = self.root / "result"
        self.mesh.mkdir()
        (self.scan / "0").mkdir(parents=True)
        dump(self.mesh / "meta.json", {"uuid": "fixture", "scale": [0.3, 0.3], "type": "seg"})
        row, col = np.indices((35, 47), dtype=np.float32)
        self.planes = (col + 2.25, row + 1.5, 8 + row / 8)
        for name, plane in zip("xyz", self.planes):
            tifffile.imwrite(self.mesh / f"{name}.tif", plane, byteorder=">", rowsperstrip=3)
        dump(self.scan / ".zgroup", {"zarr_format": 2})
        dump(self.scan / ".zattrs", {"multiscales": [{
            "version": "0.4", "axes": [{"name": name, "type": "space"} for name in "zyx"],
            "datasets": [{"path": "0"}, {"path": "1"}],
        }]})
        dump(self.scan / "0" / ".zarray", {"zarr_format": 2, "shape": [48, 48, 64],
             "chunks": [8, 8, 8], "dtype": "|u1", "fill_value": 11, "order": "C",
             "compressor": None, "filters": None, "dimension_separator": "."})
        (self.scan / "metadata.json").write_bytes(b'{"voxel_size_um": 9.362}\n')
        self.missing = "0/1.1.1"
        for z, y, x in itertools.product(range(2), range(5), range(7)):
            key = f"0/{z}.{y}.{x}"
            if key != self.missing:
                (self.scan / key).write_bytes(bytes([50 + z + y + x]) * 8**3)

    def test_big_endian_strips_keep_geometry_and_sparse_source_fill(self):
        result = pack(self.mesh, self.scan, (8, 9, 5, 6), self.out, halo=2, margin=1)
        retained = np.s_[6:15, 7:17]
        for name, original in zip("xyz", self.planes):
            expected = np.full_like(original, -1)
            expected[retained] = original[retained]
            actual = tifffile.imread(self.out / "surface.tifxyz" / f"{name}.tif")
            np.testing.assert_array_equal(actual, expected)
        ct = result["volume"]
        self.assertIn(self.missing, ct["absent_at_source"])
        self.assertEqual(result["mesh_http_bytes"], 0)
        for key, digest in ct["chunk_sha256"].items():
            self.assertEqual((self.out / "volume.zarr" / key).read_bytes(), (self.scan / key).read_bytes())
            self.assertEqual(digest, hashlib.sha256((self.scan / key).read_bytes()).hexdigest())
        output = zarr.open_array(self.out / "volume.zarr" / "0", mode="r")
        source = zarr.open_array(self.scan / "0", mode="r")
        starts, stops = ct["chunk_start_zyx"], ct["chunk_stop_zyx"]
        region = tuple(slice(lo * 8, hi * 8) for lo, hi in zip(starts, stops))
        np.testing.assert_array_equal(output[region], source[region])
        self.assertEqual(output[9, 9, 9], 11)
        self.assertEqual(output[8, 32, 46], 11)
        self.assertNotEqual(source[8, 32, 46], 11)
        self.assertEqual((self.out / "volume.zarr/metadata.json").read_bytes(),
                         (self.scan / "metadata.json").read_bytes())
        attrs = json.loads((self.out / "volume.zarr/.zattrs").read_text())
        self.assertEqual(attrs["multiscales"][0]["datasets"], [{"path": "0"}])

    def test_tiled_deflate_and_oversampled_color_mask(self):
        for name, plane in zip("xyz", self.planes):
            tifffile.imwrite(self.mesh / f"{name}.tif", plane, tile=(16, 16), compression="deflate")
        mask = np.zeros((70, 141, 3), np.uint16)
        mask[..., 0] = 300
        mask[24, 37, 0] = 254
        mask[..., 1:] = 255
        for planar in ("contig", "separate"):
            with self.subTest(planar=planar):
                data = mask if planar == "contig" else np.moveaxis(mask, 2, 0)
                tifffile.imwrite(self.mesh / "mask.tif", data, compression="deflate",
                                 tile=(16, 16), photometric="rgb", planarconfig=planar)
                dest = self.root / planar
                result = pack(self.mesh, self.scan, (11, 11, 3, 3), dest, halo=1, margin=0)
                self.assertEqual(result["mesh"]["retained_yxyx"], [10, 10, 15, 15])
                out_mask = tifffile.imread(dest / "surface.tifxyz/mask.tif")
                expected = np.zeros(mask.shape[:2], np.uint8)
                expected[20:30, 30:45] = 255
                expected[24, 37] = 0
                np.testing.assert_array_equal(out_mask, expected)
                np.testing.assert_array_equal(tifffile.imread(dest / "surface.tifxyz/x.tif")[10:15, 10:15],
                                              self.planes[0][10:15, 10:15])
        with self.assertRaisesRegex(ValueError, "no valid surface"):
            pack(self.mesh, self.scan, (12, 12, 1, 1), self.out, halo=0)
        self.assertFalse(self.out.exists())

    def test_failures_preserve_existing_output_and_discard_partial_exports(self):
        self.out.mkdir()
        marker = self.out / "keep"
        marker.write_text("mine")
        with self.assertRaises(FileExistsError):
            pack(self.mesh, self.scan, (0, 0, 3, 3), self.out)
        self.assertEqual(marker.read_text(), "mine")
        for window, options, message in (
            ((34, 0, 2, 2), {}, "outside"),
            ((6, 7, 4, 4), {"max_chunks": 1}, "chunk"),
        ):
            with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                pack(self.mesh, self.scan, window, self.root / "incomplete", **options)
            self.assertFalse((self.root / "incomplete").exists())
        for value in (-1, 0, np.nan):
            with self.subTest(z=value):
                z = self.planes[2].copy()
                z[10, 10] = value
                tifffile.imwrite(self.mesh / "z.tif", z)
                with self.assertRaisesRegex(ValueError, "no valid surface"):
                    pack(self.mesh, self.scan, (10, 10, 1, 1), self.root / "invalid", halo=0)
                self.assertFalse((self.root / "invalid").exists())

    def test_range_reader_checks_server_and_selects_compressed_tiles(self):
        plane = np.random.default_rng(34).random((512, 512), dtype=np.float32)
        image = self.mesh / "range.tif"
        tifffile.imwrite(image, plane, compression="deflate", tile=(32, 32))
        payload = image.read_bytes()
        store = Store("https://example.invalid/mesh")
        self.addCleanup(store.http.close)

        def serve(url, headers, **kwargs):
            self.assertEqual(headers["If-Match"], '"version"')
            first, last = (int(n) for n in headers["Range"].removeprefix("bytes=").split("-"))
            response = requests.Response()
            response.status_code = 206
            response.headers["Content-Range"] = f"bytes {first}-{last}/{len(payload)}"
            response._content = payload[first:last + 1]
            response._content_consumed = True
            return response

        store.http.get = Mock(side_effect=serve)
        with RangeFile(store, image.name, len(payload), '"version"') as file, tifffile.TiffFile(file) as tf:
            result = read_window(file, tf.pages[0], (115, 229, 124, 239), tf.byteorder)
        np.testing.assert_array_equal(result, plane[115:124, 229:239])
        self.assertLess(store.bytes_read, len(payload) // 4)

        ignored = requests.Response()
        ignored.status_code = 200
        ignored._content_consumed = True
        store.http.get = Mock(return_value=ignored)
        with RangeFile(store, image.name, len(payload), None) as file:
            with self.assertRaisesRegex(ValueError, "requested byte range"):
                file.read(8)

    def test_native_crop_handles_fractional_pitch_xy_order_and_edges(self):
        shape = (35, 47)
        scale = [0.25, 0.5]
        self.assertEqual(grid_window_for_crop((12, 8, 5, 6), shape, scale), (4, 3, 4, 3))
        self.assertEqual(grid_window_for_crop((187, 69, 1, 1), shape, scale), (34, 46, 1, 1))
        with self.assertRaisesRegex(ValueError, "outside"):
            grid_window_for_crop((184, 0, 5, 5), shape, scale)
        dump(self.mesh / "meta.json", {"scale": scale})
        crop = (12, 8, 5, 6)
        native = pack(self.mesh, self.scan, None, self.out, render_crop=crop)
        other = self.root / "by-grid"
        stored = pack(self.mesh, self.scan, (4, 3, 4, 3), other)
        self.assertEqual(native["requested_render_crop_xywh"], list(crop))
        self.assertEqual(native["requested_row_col_height_width"], [4, 3, 4, 3])
        self.assertEqual(native["mesh"], stored["mesh"])
        self.assertEqual(native["volume"], stored["volume"])
        for filename in ("x.tif", "y.tif", "z.tif", "meta.json"):
            self.assertEqual((self.out / "surface.tifxyz" / filename).read_bytes(),
                             (other / "surface.tifxyz" / filename).read_bytes())


if __name__ == "__main__":
    unittest.main()
