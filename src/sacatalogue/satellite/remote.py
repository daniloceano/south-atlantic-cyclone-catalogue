"""HTTP range reads of single HDF5 chunks: only the bytes needed, nothing on disk.

The archives serve netCDF-4 (HDF5) files over HTTPS with byte ranges. The chunk index
of a variable is read through ``h5py`` on an ``fsspec`` HTTP file with a small block
cache; the chunks themselves are fetched with plain ``Range`` requests (adjacent ranges
merged), decompressed here and placed in a full array. Every request retries with
exponential back-off. Byte counts are kept for the measurements.
"""

from __future__ import annotations

import re
import time
import zlib
from concurrent.futures import ThreadPoolExecutor

import numpy as np

GOES_BUCKET = "https://noaa-goes16.s3.amazonaws.com"
GRIDSAT_URLS = {
    "aws": "https://noaa-cdr-gridsat-b1-pds.s3.amazonaws.com/data/{y:04d}/GRIDSAT-B1.{y:04d}.{m:02d}.{d:02d}.{h:02d}.v02r01.nc",
    "ncei": "https://www.ncei.noaa.gov/data/geostationary-ir-channel-brightness-temperature-gridsat-b1/access/{y:04d}/GRIDSAT-B1.{y:04d}.{m:02d}.{d:02d}.{h:02d}.v02r01.nc",
}
H5_FILTER_DEFLATE = 1
H5_FILTER_SHUFFLE = 2


class NotFound(Exception):
    pass


class Fetcher:
    """Range requests with retries and byte counting (one per worker process)."""

    def __init__(self, conns: int = 1, retries: int = 6, timeout: float = 120.0):
        import requests
        self.session = requests.Session()
        adapter = requests.adapters.HTTPAdapter(pool_connections=4, pool_maxsize=max(conns, 2))
        self.session.mount("https://", adapter)
        self.conns = conns
        self.retries = retries
        self.timeout = timeout
        self.bytes = 0
        self.requests = 0

    def _get(self, url: str, headers: dict | None = None) -> bytes:
        delay = 2.0
        for attempt in range(self.retries):
            try:
                r = self.session.get(url, headers=headers or {}, timeout=self.timeout)
                self.requests += 1
                if r.status_code == 404:
                    raise NotFound(url)
                if r.status_code in (200, 206):
                    self.bytes += len(r.content)
                    return r.content
                err = f"HTTP {r.status_code}"
            except NotFound:
                raise
            except Exception as exc:  # network errors: retry
                err = f"{type(exc).__name__}: {exc}"
            if attempt == self.retries - 1:
                raise RuntimeError(f"{url}: {err}")
            time.sleep(delay)
            delay = min(delay * 2, 120.0)
        raise RuntimeError(url)

    def text(self, url: str) -> str:
        return self._get(url).decode()

    def ranges(self, url: str, spans: list[tuple[int, int]]) -> list[bytes]:
        """Bytes of each (offset, size) span; adjacent spans fetched together."""
        merged = coalesce(spans)
        def one(m):
            start, end, _ = m
            return self._get(url, {"Range": f"bytes={start}-{end - 1}"})
        if self.conns > 1 and len(merged) > 1:
            with ThreadPoolExecutor(self.conns) as ex:
                blobs = list(ex.map(one, merged))
        else:
            blobs = [one(m) for m in merged]
        out = [None] * len(spans)
        for (start, _end, members), blob in zip(merged, blobs):
            for i in members:
                off, size = spans[i]
                out[i] = blob[off - start: off - start + size]
        return out


def coalesce(spans: list[tuple[int, int]], gap: int = 0, max_size: int = 64 << 20):
    """Merge (offset, size) spans that touch (or are ``gap`` bytes apart).

    Returns ``[(start, end, [indices of the spans inside]), ...]``.
    """
    order = sorted(range(len(spans)), key=lambda i: spans[i][0])
    merged: list[list] = []
    for i in order:
        off, size = spans[i]
        if merged and off <= merged[-1][1] + gap and off + size - merged[-1][0] <= max_size:
            merged[-1][1] = max(merged[-1][1], off + size)
            merged[-1][2].append(i)
        else:
            merged.append([off, off + size, [i]])
    return [(a, b, m) for a, b, m in merged]


def decode_chunk(blob: bytes, shape: tuple, dtype, filters: list[int]) -> np.ndarray:
    """Undo the HDF5 filter pipeline (deflate, shuffle) of one chunk."""
    raw = blob
    for f in reversed(filters):
        if f == H5_FILTER_DEFLATE:
            raw = zlib.decompress(raw)
        elif f == H5_FILTER_SHUFFLE:
            item = np.dtype(dtype).itemsize
            raw = np.frombuffer(raw, np.uint8).reshape(item, -1).T.tobytes()
        else:
            raise ValueError(f"unsupported HDF5 filter {f}")
    return np.frombuffer(raw, dtype=dtype).reshape(shape)


class RemoteH5:
    """Chunk index and attributes of variables in a remote netCDF-4 file."""

    def __init__(self, url: str, block_size: int = 1 << 16):
        import fsspec
        import h5py
        fs = fsspec.filesystem("https")
        try:
            self._f = fs.open(url, block_size=block_size, cache_type="blockcache")
        except FileNotFoundError as exc:
            raise NotFound(url) from exc
        self.h5 = h5py.File(self._f, "r")
        self.url = url

    @property
    def index_bytes(self) -> int:
        return int(getattr(self._f.cache, "total_requested_bytes", 0))

    def variable(self, name: str) -> dict:
        d = self.h5[name]
        plist = d.id.get_create_plist()
        filters = [plist.get_filter(i)[0] for i in range(plist.get_nfilters())]
        chunks = {}
        d.id.chunk_iter(lambda c: chunks.__setitem__(tuple(c.chunk_offset), (c.byte_offset, c.size)))
        attrs = {k: d.attrs[k] for k in d.attrs if k in ("scale_factor", "add_offset", "_FillValue")}
        return {"name": name, "shape": d.shape, "chunk_shape": d.chunks, "dtype": d.dtype.newbyteorder("<") if d.dtype.byteorder == ">" else d.dtype,
                "filters": filters, "chunks": chunks,
                "scale": float(np.ravel(attrs.get("scale_factor", [1.0]))[0]),
                "offset": float(np.ravel(attrs.get("add_offset", [0.0]))[0]),
                "fill": np.ravel(attrs["_FillValue"])[0] if "_FillValue" in attrs else None}

    def close(self):
        try:
            self.h5.close()
        finally:
            self._f.close()


def read_chunks(fetcher: Fetcher, url: str, var: dict, wanted=None) -> np.ndarray:
    """Full-size float32 array (scaled, fill → NaN) with only the ``wanted`` chunks read.

    ``wanted``: iterable of chunk offsets (tuples, as in ``var['chunks']``); None = all.
    Unread areas are NaN.
    """
    keys = list(var["chunks"]) if wanted is None else [k for k in wanted if k in var["chunks"]]
    out = np.full(var["shape"], np.nan, dtype="float32")
    if not keys:
        return out
    blobs = fetcher.ranges(url, [var["chunks"][k] for k in keys])
    cs = var["chunk_shape"]
    for k, blob in zip(keys, blobs):
        a = decode_chunk(blob, cs, var["dtype"], var["filters"])
        sl = tuple(slice(o, min(o + c, n)) for o, c, n in zip(k, cs, var["shape"]))
        a = a[tuple(slice(0, s.stop - s.start) for s in sl)]
        v = a.astype("float32") * var["scale"] + var["offset"]
        if var["fill"] is not None:
            v[a == var["fill"]] = np.nan
        out[sl] = v
    return out


def goes_scan_key(fetcher: Fetcher, product: str, when) -> str | None:
    """Key of the GOES-16 full-disk scan starting at the nominal hour ``when``.

    The scan whose start minute is 00 (``_sYYYYDDDHH00``); None if there is none.
    """
    doy = when.dayofyear
    prefix = f"{product}/{when.year:04d}/{doy:03d}/{when.hour:02d}/"
    xml = fetcher.text(f"{GOES_BUCKET}/?list-type=2&prefix={prefix}")
    keys = re.findall(r"<Key>([^<]+)</Key>", xml)
    tag = f"_s{when.year:04d}{doy:03d}{when.hour:02d}00"
    hits = sorted(k for k in keys if tag in k)
    return hits[0] if hits else None
