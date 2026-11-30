"""Export a patch of a Vesuvius tifxyz surface and its source CT for offline use."""

import argparse
import hashlib
import itertools
import json
import math
import tempfile
import uuid
import zlib
from pathlib import Path

import numpy as np
import requests
import tifffile
from fsspec.spec import AbstractBufferedFile
from numcodecs import Blosc


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


class Store:
    """A local directory or an HTTP directory served with byte-range support."""

    def __init__(self, location):
        self.location = str(location).rstrip("/")
        self.remote = self.location.startswith(("https://", "http://"))
        self.http = requests.Session()
        self.http.headers["Accept-Encoding"] = "identity"
        self.bytes_read = 0
        self.requests = 0

    def read(self, name, *, optional=False):
        if self.remote:
            self.requests += 1
            response = self.http.get(f"{self.location}/{name}", timeout=(15, 60))
            if optional and response.status_code == 404:
                return None
            response.raise_for_status()
            data = response.content
        else:
            path = Path(self.location, name)
            if optional and not path.exists():
                return None
            data = path.read_bytes()
        self.bytes_read += len(data)
        return data

    def read_range(self, name, start, stop, size, *, etag=None, optional=False):
        """Read [start, stop) from an object of known size."""
        if self.remote:
            headers = {"Range": f"bytes={start}-{stop - 1}"}
            if etag:
                headers["If-Match"] = etag
            self.requests += 1
            with self.http.get(f"{self.location}/{name}", headers=headers, stream=True, timeout=(15, 60)) as response:
                if optional and response.status_code == 404:
                    return None
                response.raise_for_status()
                expected = f"bytes {start}-{stop - 1}/{size}"
                if response.status_code != 206 or response.headers.get("Content-Range") != expected:
                    raise ValueError(f"{name} did not return the requested byte range")
                data = response.content
        else:
            try:
                file = Path(self.location, name).open("rb")
            except FileNotFoundError:
                if optional:
                    return None
                raise
            with file:
                if file.seek(0, 2) != size:
                    raise ValueError(f"unexpected source size for {name}")
                file.seek(start)
                data = file.read(stop - start)
        if len(data) != stop - start:
            raise ValueError(f"short byte range from {name}")
        self.bytes_read += len(data)
        return data

    def object_info(self, name, *, optional=False):
        if not self.remote:
            path = Path(self.location, name)
            if optional and not path.exists():
                return None
            return path.stat().st_size, None
        self.requests += 1
        with self.http.head(f"{self.location}/{name}", allow_redirects=True, timeout=20) as response:
            if optional and response.status_code == 404:
                return None
            response.raise_for_status()
            return int(response.headers["Content-Length"]), response.headers.get("ETag")

    def open_tiff(self, name, *, optional=False):
        info = self.object_info(name, optional=optional)
        if info is None:
            return None
        if self.remote:
            return RangeFile(self, name, *info)
        return Path(self.location, name).open("rb")


class RangeFile(AbstractBufferedFile):
    """Let tifffile seek through a remote TIFF without transferring the whole file."""

    def __init__(self, store, name, size, etag):
        self.store = store
        self.etag = etag
        self.name = name
        super().__init__(None, f"{store.location}/{name}", size=size, block_size=8192, cache_type="readahead")

    def _fetch_range(self, start, end):
        return self.store.read_range(self.name, start, end, self.size, etag=self.etag)


def clipped_window(row, col, height, width, shape, halo):
    rows, cols = shape
    if min(row, col, halo) < 0 or min(height, width) < 1 or row + height > rows or col + width > cols:
        raise ValueError(f"requested window is outside the {rows} by {cols} stored grid")
    return max(0, row - halo), max(0, col - halo), min(rows, row + height + halo), min(cols, col + width + halo)


def grid_window_for_crop(crop, shape, scale):
    """Enclose a level-0, scale-one VC3D crop in the original stored vertex grid."""
    x, y, width, height = crop
    bounds = []
    for start, size, count, pitch in zip((x, y), (width, height), reversed(shape), scale):
        pitch = float(np.float32(pitch))  # QuadSurface stores its scale as float32.
        canvas = max(1, math.floor(count / pitch + 0.5))
        if start < 0 or size <= 0 or start + size > canvas:
            raise ValueError("render crop is outside the scale-one parent canvas")
        origin = (count - (canvas - 1) * pitch) / 2
        lo = max(0, math.floor(origin + start * pitch))
        hi = min(count, math.ceil(origin + (start + size - 1) * pitch) + 1)
        if lo >= hi:
            raise ValueError("render crop has no intersection with the stored grid")
        bounds.append((lo, hi))
    (left, right), (top, bottom) = bounds
    return top, left, bottom - top, right - left


def raw_window(file, page, box, byteorder):
    """Read row spans, including when a multi-gigabyte TIFF contains just one strip."""
    top, left, bottom, right = box
    dtype = page.dtype.newbyteorder(byteorder)
    width = page.imagewidth
    strip_rows = page.rowsperstrip
    itemsize = dtype.itemsize
    rows_per_read = max(1, (256 * 1024) // (width * itemsize))
    result = np.empty((bottom - top, right - left), dtype=dtype)
    row = top
    while row < bottom:
        strip = row // strip_rows
        end = min(bottom, (strip + 1) * strip_rows, row + rows_per_read)
        offset = ((row % strip_rows) * width + left) * itemsize
        count = ((end - row - 1) * width + right - left) * itemsize
        if offset + count > page.databytecounts[strip]:
            raise ValueError("requested pixels are outside the TIFF strip")
        file.seek(page.dataoffsets[strip] + offset)
        data = file.read(count)
        result[row - top:end - top] = np.ndarray(
            (end - row, right - left), dtype=dtype, buffer=data,
            strides=(width * itemsize, itemsize),
        )
        row = end
    return result


def read_window(file, page, box, byteorder):
    top, left, bottom, right = box
    if (len(page.shape) == 2 and not page.is_tiled and page.compression == 1
            and page.predictor == 1 and page.bitspersample == page.dtype.itemsize * 8):
        return raw_window(file, page, box, byteorder)
    file.seek(0)
    selection = (slice(top, bottom), slice(left, right))
    if page.samplesperpixel > 1:
        selection = (0, *selection) if page.planarconfig == 2 else (*selection, 0)
    return tifffile.imread(file, selection=selection, maxworkers=1)


def padded_tiff(path, patch, shape, box, fill):
    """Keep the parent grid so the native renderer keeps its exact pixel origin."""
    top, left, bottom, right = box
    side = 128
    dtype = patch.dtype.newbyteorder("<")
    empty = np.full((side, side), fill, dtype=dtype)
    blank = zlib.compress(empty.tobytes(), level=6)

    def tiles():
        for y in range(0, shape[0], side):
            for x in range(0, shape[1], side):
                y0, y1 = max(y, top), min(y + side, bottom)
                x0, x1 = max(x, left), min(x + side, right)
                if x0 >= x1 or y0 >= y1:
                    yield blank
                    continue
                tile = empty.copy()
                tile[y0-y:y1-y, x0-x:x1-x] = patch[y0-top:y1-top, x0-left:x1-left]
                yield zlib.compress(tile.tobytes(), level=6)

    tifffile.imwrite(path, data=tiles(), shape=shape, dtype=dtype, byteorder="<",
                     tile=(side, side), compression="deflate", photometric="minisblack", metadata=None)


def copy_mesh(source, dest, window, halo, render_crop):
    metadata_bytes = source.read("meta.json")
    meta = json.loads(metadata_bytes)
    scale = np.asarray(meta["scale"], dtype=np.float32)
    if scale.shape != (2,) or not np.all(np.isfinite(scale) & (scale > 0)):
        raise ValueError("mesh scale must contain two positive finite values")
    coords = []
    file_sizes = {}
    surface_id = hashlib.sha256(metadata_bytes)
    shape = box = None
    mask_valid = None
    for name in ("x.tif", "y.tif", "z.tif", "mask.tif"):
        is_mask = name == "mask.tif"
        file = source.open_tiff(name, optional=is_mask)
        if file is None:
            continue
        with file, tifffile.TiffFile(file) as tf:
            page = tf.pages[0]
            image_shape = (page.imagelength, page.imagewidth)
            if shape is None:
                shape = image_shape
                if render_crop is not None:
                    window = grid_window_for_crop(render_crop, shape, scale)
                box = clipped_window(*window, shape, halo)
            orientation = page.tags.get("Orientation")
            if len(tf.pages) != 1 or (orientation is not None and int(orientation.value) != 1):
                raise ValueError(f"{name} must contain one top-left-oriented TIFF page")
            factor_y = factor_x = 1
            if is_mask:
                factor_y, factor_x = (size // parent for size, parent in zip(image_shape, shape))
                if min(factor_y, factor_x) < 1 or image_shape != (shape[0] * factor_y, shape[1] * factor_x):
                    raise ValueError("each mask dimension must be an integer multiple of its coordinate dimension")
                if page.dtype.kind not in "uif" or page.bitspersample not in (8, 16, 32, 64):
                    raise ValueError("mask validity requires byte-aligned numeric samples")
            elif image_shape != shape or len(page.shape) != 2 or page.dtype.kind != "f" or page.dtype.itemsize != 4:
                raise ValueError(f"{name} must be a float32 plane matching the parent grid")
            plane_box = tuple(v * factor for v, factor in zip(box, (factor_y, factor_x, factor_y, factor_x)))
            patch = read_window(file, page, plane_box, tf.byteorder)
            if is_mask:
                keep = patch >= 255
                rows, cols = box[2] - box[0], box[3] - box[1]
                mask_valid = keep.reshape(rows, factor_y, cols, factor_x).all(axis=(1, 3))
                patch = keep.astype("uint8") * 255
            surface_id.update(name.encode())
            surface_id.update(patch.astype(patch.dtype.newbyteorder("<"), copy=False).tobytes())
            padded_tiff(dest / name, patch, image_shape, plane_box, 0 if is_mask else -1)
            file_sizes[name] = tf.filehandle.size
            if not is_mask:
                coords.append(patch)
    points = np.stack(coords, axis=-1)
    valid = np.isfinite(points).all(axis=-1) & (points != -1).all(axis=-1) & (points[..., 2] > 0)
    if mask_valid is not None:
        valid &= mask_valid
    row, col, height, width = window
    core_row, core_col = row - box[0], col - box[1]
    if not valid[core_row:core_row + height, core_col:core_col + width].any():
        raise ValueError("the selected patch has no valid surface coordinates")
    all_xyz = points[valid]
    bbox = [all_xyz.min(axis=0).tolist(), all_xyz.max(axis=0).tolist()]
    surface_id.update(json.dumps([shape, box]).encode())
    new_meta = {"uuid": str(uuid.uuid5(uuid.NAMESPACE_URL, surface_id.hexdigest())), "type": meta.get("type", "seg"),
                "format": "tifxyz", "scale": meta["scale"], "bbox": bbox}
    dump(dest / "meta.json", new_meta)
    return {"parent_shape_yx": list(shape), "window_row_col_height_width": list(window),
            "retained_yxyx": list(box), "bbox_xyz": bbox,
            "source_uuid": meta.get("uuid"), "scale": meta["scale"], "source_file_bytes": file_sizes,
            "source_meta_sha256": hashlib.sha256(metadata_bytes).hexdigest()}


def compact_chunk(source, name, key, array, lower, upper, codec):
    """Make one range read, then retain just the intersecting voxel box."""
    chunks = np.asarray(array["chunks"])
    order = array["order"]
    tile = np.full(array["chunks"], array["fill_value"], dtype=array["dtype"], order=order)
    origin = chunks * key
    lo = np.maximum(lower - origin, 0)
    hi = np.minimum(upper - origin, chunks)
    start = int(np.dot(lo, tile.strides))
    stop = int(np.dot(hi - 1, tile.strides)) + tile.itemsize
    data = source.read_range(name, start, stop, tile.nbytes, optional=True)
    if data is None:
        return None, None
    retained = tuple(slice(a, b) for a, b in zip(lo, hi))
    tile[retained] = np.ndarray(tuple(hi - lo), dtype=tile.dtype, buffer=data, strides=tile.strides)
    fingerprint = {"start_byte": start, "stop_byte": stop, "sha256": hashlib.sha256(data).hexdigest()}
    return codec.encode(tile.ravel(order=order)), fingerprint


def v2_chunks(source, keys, array, lower, upper, codec):
    sep = array.get("dimension_separator", ".")
    for key in keys:
        name = "0/" + sep.join(map(str, key))
        if codec is None:
            yield key, source.read(name, optional=True), None
        else:
            data, fingerprint = compact_chunk(source, name, key, array, lower, upper, codec)
            yield key, data, fingerprint


def copy_volume(source, dest, bbox, margin, max_chunks, compact_ct=False):
    group_bytes = source.read(".zgroup", optional=True)
    sharded = None
    if group_bytes is not None:
        group = json.loads(group_bytes)
        attrs = json.loads(source.read(".zattrs"))
        encoded = source.read("0/.zarray")
        array = json.loads(encoded)
    else:
        from sharded_ct import ShardedCT

        if not compact_ct:
            raise ValueError("use --compact-ct for a sharded VC-Delta3D OME-Zarr v3 source")
        group_bytes = source.read("zarr.json")
        parent = json.loads(group_bytes)
        if (parent.get("node_type") != "group" or parent.get("zarr_format") != 3
                or parent.get("attributes", {}).get("ome", {}).get("version") != "0.5"):
            raise ValueError("expected an OME 0.5 group in Zarr v3")
        encoded = source.read("0/zarr.json")
        sharded = ShardedCT(source, json.loads(encoded))
        array = sharded.array
        group = {"zarr_format": 2}
        attrs = {"multiscales": [dict(parent["attributes"]["ome"]["multiscales"][0], version="0.4")]}
    if group.get("zarr_format") != 2 or array.get("zarr_format") != 2 or len(array["shape"]) != 3:
        raise ValueError("expected a three-dimensional OME-Zarr v2 volume at group 0")
    axes = attrs["multiscales"][0].get("axes", [])
    if [a.get("name") if isinstance(a, dict) else a for a in axes] != ["z", "y", "x"]:
        raise ValueError("volume axes must be z, y, x")
    shape, chunks = np.array(array["shape"]), np.array(array["chunks"])
    if (shape.shape != (3,) or chunks.shape != (3,) or shape.dtype.kind not in "iu"
            or chunks.dtype.kind not in "iu" or np.any(shape <= 0) or np.any(chunks <= 0)):
        raise ValueError("expected three positive integer dimensions for CT shape and chunks")
    codec = None
    if compact_ct:
        if (array["compressor"] is not None or array["filters"] or array["fill_value"] is None
                or np.dtype(array["dtype"]).kind not in "iuf" or array["order"] not in ("C", "F")):
            raise ValueError("--compact-ct requires uncompressed, unfiltered numeric chunks with a defined fill value")
        codec = Blosc(cname="zstd", clevel=3, shuffle=Blosc.NOSHUFFLE)
    lower = np.maximum(0, np.floor(bbox[0][::-1]).astype(int) - margin)
    upper = np.minimum(shape, np.ceil(bbox[1][::-1]).astype(int) + margin + 1)
    if np.any(upper <= lower):
        raise ValueError("the surface is outside this volume")
    start = (lower // chunks).tolist()
    stop = ((upper + chunks - 1) // chunks).tolist()
    total = math.prod(b - a for a, b in zip(start, stop))
    if total > max_chunks:
        raise ValueError(f"patch needs {total} CT chunks, above --max-chunks {max_chunks}")
    sep = array.get("dimension_separator", ".")
    if sep not in (".", "/"):
        raise ValueError("unsupported Zarr dimension separator")
    levels = attrs["multiscales"][0]["datasets"]
    selected = [level for level in levels if level["path"] == "0"]
    if len(selected) != 1:
        raise ValueError("volume multiscales must declare group 0")
    attrs["multiscales"] = [dict(attrs["multiscales"][0], datasets=selected)]
    dump(dest / ".zgroup", group)
    dump(dest / ".zattrs", attrs)
    acquisition = source.read("metadata.json", optional=True)
    if acquisition is not None:
        (dest / "metadata.json").write_bytes(acquisition)
    (dest / "0").mkdir()
    output_metadata = dest / "0" / ".zarray"
    if compact_ct:
        dump(output_metadata, dict(array, compressor=codec.get_config()))
    else:
        output_metadata.write_bytes(encoded)
    if sharded is None:
        level_attrs = source.read("0/.zattrs", optional=True)
        if level_attrs is not None:
            (dest / "0" / ".zattrs").write_bytes(level_attrs)
    else:
        level_attrs = json.loads(encoded).get("attributes", {})
        if level_attrs:
            dump(dest / "0" / ".zattrs", level_attrs)
    present = {}
    absent = []
    source_ranges = {}
    keys = itertools.product(*(range(a, b) for a, b in zip(start, stop)))
    records = (v2_chunks(source, keys, array, lower, upper, codec) if sharded is None else
               sharded.compact_chunks(keys, lower, upper, codec))
    for key, data, fingerprint in records:
        name = "0/" + sep.join(map(str, key))
        if fingerprint is not None:
            source_ranges[name] = fingerprint
        if data is None:
            absent.append(name)
            continue
        path = dest / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
        present[name] = hashlib.sha256(data).hexdigest()
    manifest = {"chunk_start_zyx": start, "chunk_stop_zyx": stop, "source_shape_zyx": shape.tolist(),
                "chunk_shape_zyx": chunks.tolist(), "source_fill_value": array["fill_value"],
                "chunk_sha256": present, "absent_at_source": absent}
    if compact_ct:
        manifest.update(valid_start_zyx=lower.tolist(), valid_stop_zyx=upper.tolist(),
                        source_byte_ranges=source_ranges, source_array_sha256=hashlib.sha256(encoded).hexdigest())
    if sharded is not None:
        manifest.update(source_zarr_format=3, source_group_sha256=hashlib.sha256(group_bytes).hexdigest(),
                        source_shard_indexes=sharded.index_records)
    return manifest


def pack(mesh, volume, window, output, halo=2, margin=16, max_chunks=128, *, render_crop=None, compact_ct=False):
    output = Path(output)
    if output.exists():
        raise FileExistsError(output)
    if (window is None) == (render_crop is None):
        raise ValueError("choose one stored grid window or one native render crop")
    if margin < 0 or max_chunks < 1:
        raise ValueError("use a nonnegative CT margin and a positive chunk limit")
    output.parent.mkdir(parents=True, exist_ok=True)
    mesh_source, ct_source = Store(mesh), Store(volume)
    try:
        with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
            folder = Path(tmp, "bundle")
            surface, scan = folder / "surface.tifxyz", folder / "volume.zarr"
            surface.mkdir(parents=True)
            scan.mkdir()
            geometry = copy_mesh(mesh_source, surface, window, halo, render_crop)
            storage = copy_volume(ct_source, scan, geometry["bbox_xyz"], margin, max_chunks, compact_ct)
            manifest = {"source_mesh": mesh_source.location, "source_volume": ct_source.location,
                        "requested_row_col_height_width": geometry.pop("window_row_col_height_width"), "halo_cells": halo,
                        "ct_margin_voxels": margin, "mesh": geometry, "volume": storage,
                        "mesh_http_bytes": mesh_source.bytes_read if mesh_source.remote else 0,
                        "mesh_http_requests": mesh_source.requests,
                        "volume_http_bytes": ct_source.bytes_read if ct_source.remote else 0,
                        "volume_http_requests": ct_source.requests}
            if render_crop is not None:
                manifest["requested_render_crop_xywh"] = list(render_crop)
            dump(folder / "cutout.json", manifest)
            coverage = ("The CT is complete from valid_start_zyx (inclusive) to valid_stop_zyx (exclusive).\n"
                        "Zarr readers return the source fill value outside that region.\n" if compact_ct else
                        "The CT is complete only inside the range of\n"
                        "chunks recorded in cutout.json. Readers return the source fill value elsewhere.\n")
            (folder / "README.txt").write_text(
                "This package holds part of a scroll. The files use the original mesh and CT coordinates.\n"
                "The unretained mesh vertices are missing. " + coverage +
                "Keep cutout.json with the files. It records the source, retained region, and chunk hashes.\n"
                "The source data keep their original license. Vesuvius Challenge credits and scan-specific\n"
                "citation instructions are at https://scrollprize.org/data#how-to-cite.\n",
                encoding="utf-8",
            )
            folder.rename(output)
    finally:
        mesh_source.http.close()
        ct_source.http.close()
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", required=True, help="local or HTTP tifxyz directory")
    parser.add_argument("--volume", required=True, help="matching local or HTTP OME-Zarr v2 group")
    region = parser.add_mutually_exclusive_group(required=True)
    region.add_argument("--window", nargs=4, type=int, metavar=("ROW", "COL", "HEIGHT", "WIDTH"),
                        help="window in the parent stored mesh grid")
    region.add_argument("--render-crop", nargs=4, type=int, metavar=("X", "Y", "WIDTH", "HEIGHT"),
                        help="native output crop at level 0 and scale 1 with no affine transform")
    parser.add_argument("--out", type=Path, required=True, help="new directory for the offline pair")
    parser.add_argument("--halo", type=int, default=2, help="mesh cells around the requested window")
    parser.add_argument("--margin", type=int, default=16, help="level-0 CT voxels around the retained geometry")
    parser.add_argument("--max-chunks", type=int, default=128, help="limit on the number of source CT chunks")
    parser.add_argument("--compact-ct", action="store_true",
                        help="range-read raw v2 or sharded VC-Delta3D v3 CT and keep the voxel box plus its margin")
    args = parser.parse_args()
    result = pack(args.mesh, args.volume, args.window, args.out, args.halo, args.margin, args.max_chunks,
                  render_crop=args.render_crop, compact_ct=args.compact_ct)
    ct = result["volume"]
    print(f"{args.out}: wrote {len(ct['chunk_sha256'])} CT chunks, {len(ct['absent_at_source'])} source fill chunks")
    print(f"Mesh HTTP payload: {result['mesh_http_bytes']:,} bytes. CT HTTP payload: {result['volume_http_bytes']:,} bytes.")


if __name__ == "__main__":
    main()
