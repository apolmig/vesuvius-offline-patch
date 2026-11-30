"""Read selected VC-Delta3D chunks from an indexed OME-Zarr v3 shard."""

import hashlib
import math
from collections import defaultdict

import numpy as np
from numcodecs import CRC32C
from vc_delta3d.numcodecs import Delta3D


class ShardedCT:
    def __init__(self, source, meta):
        self.source = source
        self.index_records = {}
        if (meta.get("zarr_format") != 3 or meta.get("node_type") != "array"
                or meta.get("storage_transformers") or meta["chunk_grid"]["name"] != "regular"
                or meta["chunk_key_encoding"]["name"] != "default"):
            raise ValueError("expected a regular Zarr v3 array with default chunk keys")
        self.separator = meta["chunk_key_encoding"].get("configuration", {}).get("separator", "/")
        if self.separator not in ("/", "."):
            raise ValueError("unsupported v3 chunk key separator")
        codecs = meta["codecs"]
        if [c["name"] for c in codecs] != ["sharding_indexed"]:
            raise ValueError("expected the sharding_indexed codec")
        config = codecs[0]["configuration"]
        inner, index = config["codecs"], config["index_codecs"]
        if ([c["name"] for c in inner] != ["bytes", "vc-delta3d"]
                or inner[0].get("configuration", {}).get("endian", "little") != "little"
                or [c["name"] for c in index] != ["bytes", "crc32c"]
                or index[0].get("configuration", {}).get("endian", "little") != "little"):
            raise ValueError("expected VC-Delta3D data and a little-endian CRC32C shard index")
        self.index_location = config.get("index_location", "end")
        if self.index_location not in ("start", "end"):
            raise ValueError("unsupported shard index location")
        self.decoder = Delta3D(**inner[1].get("configuration", {}))
        if meta["data_type"] not in ("uint8", "int8", "uint16", "int16") or meta["fill_value"] is None:
            raise ValueError("expected integer CT with a defined fill value")
        self.dtype = np.dtype(meta["data_type"]).newbyteorder("<")
        self.chunks = tuple(config["chunk_shape"])
        shards = tuple(meta["chunk_grid"]["configuration"]["chunk_shape"])
        if (len(shards) != 3 or len(self.chunks) != 3
                or any(type(n) is not int or n <= 0 for n in (*shards, *self.chunks))
                or any(s % c for s, c in zip(shards, self.chunks))):
            raise ValueError("each three-dimensional shard must contain a whole grid of inner chunks")
        self.grid = tuple(s // c for s, c in zip(shards, self.chunks))
        self.index_bytes = math.prod(self.grid) * 16 + 4
        self.array = {"zarr_format": 2, "shape": meta["shape"], "chunks": list(self.chunks),
                      "dtype": self.dtype.str, "fill_value": meta["fill_value"], "order": "C",
                      "compressor": None, "filters": None, "dimension_separator": "/"}

    def compact_chunks(self, keys, lower, upper, output_codec):
        by_shard = defaultdict(list)
        for key in keys:
            shard = tuple(k // count for k, count in zip(key, self.grid))
            by_shard[shard].append(key)
        for shard, requested in by_shard.items():
            name = "0/" + self.separator.join(("c", *map(str, shard)))
            info = self.source.object_info(name, optional=True)
            if info is None:
                self.index_records[name] = None
                for key in requested:
                    yield key, None, None
                continue
            size, etag = info
            if size < self.index_bytes:
                raise ValueError(f"incomplete shard index in {name}")
            start = size - self.index_bytes if self.index_location == "end" else 0
            encoded = self.source.read_range(name, start, start + self.index_bytes, size, etag=etag)
            index = np.frombuffer(CRC32C().decode(encoded), dtype="<u8").reshape(*self.grid, 2)
            self.index_records[name] = {"object_bytes": size, "start_byte": start,
                                        "stop_byte": start + len(encoded), "sha256": hashlib.sha256(encoded).hexdigest()}
            data_lo, data_hi = (0, start) if self.index_location == "end" else (self.index_bytes, size)
            extents = []
            for key in requested:
                local = tuple(k % n for k, n in zip(key, self.grid))
                offset, length = map(int, index[local])
                if offset == length == 2**64 - 1:
                    yield key, None, None
                elif length <= 0 or offset < data_lo or offset + length > data_hi:
                    raise ValueError(f"invalid inner chunk range in {name} at {local}")
                else:
                    extents.append((offset, offset + length, key))
            # Fetch adjoining selected frames together. No gap or unselected frame is transferred.
            for batch in adjacent_ranges(extents):
                first, last = batch[0][0], batch[-1][1]
                payload = self.source.read_range(name, first, last, size, etag=etag)
                for lo, hi, key in batch:
                    frame = payload[lo - first:hi - first]
                    decoded = np.empty(self.chunks, dtype=self.dtype)
                    self.decoder.decode(frame, out=decoded)
                    origin = np.asarray(key) * self.chunks
                    region = tuple(slice(a, b) for a, b in zip(np.maximum(lower - origin, 0),
                                                               np.minimum(upper - origin, self.chunks)))
                    kept = np.full_like(decoded, self.array["fill_value"])
                    kept[region] = decoded[region]
                    recorded = {"source_key": name, "start_byte": lo, "stop_byte": hi,
                                "sha256": hashlib.sha256(frame).hexdigest()}
                    yield key, output_codec.encode(kept), recorded


def adjacent_ranges(extents):
    """Group adjoining frames into reads of about 8 MiB or less."""
    batch = []
    for record in sorted(extents):
        start, stop, _ = record
        if batch and batch[-1][1] > start:
            raise ValueError("overlapping compressed chunk frames in shard index")
        if batch and (batch[-1][1] != start or stop - batch[0][0] > 8 * 1024**2):
            yield batch
            batch = []
        batch.append(record)
    if batch:
        yield batch
