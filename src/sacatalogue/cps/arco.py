"""Geopotential height around a cyclone from the public ARCO-ERA5 copy (0.25 deg, hourly).

Store ``ar/full_37-1h-0p25deg-chunk-1.zarr-v3`` on Google Cloud, read over HTTPS: no key.
One chunk is one global hour on 37 levels (about 80 MB), so reading a box costs as much
as reading the globe; boxes are kept in a cache folder.
"""

from __future__ import annotations

import time
from datetime import datetime
from pathlib import Path

import numpy as np

from .parameters import G, LEVELS

URL = ("https://storage.googleapis.com/gcp-public-data-arco-era5/ar/"
       "full_37-1h-0p25deg-chunk-1.zarr-v3/geopotential/{i}.0.0.0")
T0 = datetime(1900, 1, 1)
# The 37 ERA5 levels, in the order of the store (checked against its `level` array).
ALL_LEVELS = (1, 2, 3, 5, 7, 10, 20, 30, 50, 70, 100, 125, 150, 175, 200, 225, 250, 300, 350, 400,
              450, 500, 550, 600, 650, 700, 750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000)
HALF_LAT, HALF_LON = 8.0, 30.0  # half sizes of the box, degrees


def read_global(t: datetime, retries: int = 5) -> np.ndarray:
    """Geopotential height (m) on LEVELS: [level, latitude 90 to -90, longitude 0 to 359.75]."""
    import requests
    from numcodecs import Blosc

    h = (t - T0).total_seconds() / 3600
    if h % 1:
        raise ValueError(f"{t} is not a whole hour")
    for k in range(retries):
        try:
            r = requests.get(URL.format(i=int(h)), timeout=300)
            r.raise_for_status()
            break
        except requests.RequestException:
            if k == retries - 1:
                raise
            time.sleep(2 ** k)
    x = np.frombuffer(Blosc().decode(r.content), "<f4").reshape(37, 721, 1440)
    return x[[ALL_LEVELS.index(p) for p in LEVELS]] / G


def crop(z: np.ndarray, lat0: float, lon0: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lat = 90 - np.arange(721) * 0.25
    rows = np.where(np.abs(lat - lat0) <= HALF_LAT)[0]
    first = int(np.ceil((lon0 - HALF_LON) / 0.25))
    cols = np.arange(first, first + int(2 * HALF_LON / 0.25) + 1)
    return z[:, rows][:, :, cols % 1440], lat[rows], cols * 0.25


def box(t: datetime, lat0: float, lon0: float, cache: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Box around a position, from the cache or from the store."""
    f = cache / f"z_{t:%Y%m%d%H}_{lat0:.2f}_{lon0:.2f}.npz"
    if not f.exists():
        z, lat, lon = crop(read_global(t), lat0, lon0)
        cache.mkdir(parents=True, exist_ok=True)
        tmp = f.with_suffix(".tmp.npz")
        np.savez(tmp, z=z.astype("f4"), lat=lat, lon=lon)
        tmp.rename(f)
    d = np.load(f)
    return d["z"], d["lat"], d["lon"]


# --- Only the latitudes in use ---------------------------------------------------------
#
# A chunk is one Blosc buffer made of independent blocks (512 KB of values, 91 rows of one
# level). The offsets of the blocks are at the start of the buffer, so the blocks that hold
# some levels and rows can be asked for by byte range and decoded one by one.

NLAT, NLON = 721, 1440
VALUES = len(ALL_LEVELS) * NLAT * NLON


def half_width(lat0: float, radius_km: float) -> float:
    """Degrees of longitude that hold the circle on both sides (180 = the whole parallel)."""
    edge = abs(lat0) + np.degrees(radius_km / 6371.0) + 0.3
    if edge >= 89:
        return 180.0
    return min(180.0, radius_km / (111.0 * np.cos(np.radians(edge))) + 0.5)


def _get(session, url: str, first: int, last: int, retries: int = 6) -> bytes:
    import requests

    for k in range(retries):
        try:
            r = session.get(url, headers={"Range": f"bytes={first}-{last}"}, timeout=120)
            r.raise_for_status()
            if r.status_code != 206 or len(r.content) != last - first + 1:
                raise requests.RequestException(f"range answer {r.status_code}, {len(r.content)} bytes")
            return r.content
        except requests.RequestException:
            if k == retries - 1:
                raise
            time.sleep(2 ** k)
    raise AssertionError


def _merge(blocks: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Byte ranges [first, end) that hold the blocks, joining the ones that touch."""
    out: list[tuple[int, int]] = []
    for a, b in sorted(blocks):
        if out and out[-1][1] == a:
            out[-1] = (out[-1][0], b)
        else:
            out.append((a, b))
    return out


def read_rows(t: datetime, south: float, north: float, session, conns: int = 4) -> tuple[np.ndarray, np.ndarray, int]:
    """Height (m) on LEVELS for the rows from `north` to `south`: z, latitudes, bytes read."""
    from concurrent.futures import ThreadPoolExecutor

    from numcodecs import Blosc

    h = (t - T0).total_seconds() / 3600
    if h % 1:
        raise ValueError(f"{t} is not a whole hour")
    url = URL.format(i=int(h))
    r0, r1 = max(int(np.floor((90 - north) / 0.25)), 0), min(int(np.ceil((90 - south) / 0.25)), NLAT - 1)
    head = _get(session, url, 0, 16383)
    nbytes, size, cbytes = (int(x) for x in np.frombuffer(head[4:16], "<u4"))
    n = -(-nbytes // size)
    if nbytes != VALUES * 4 or head[3] != 4 or 16 + 4 * n > len(head) or head[2] & 2:
        raise ValueError(f"{url}: unexpected Blosc layout")
    starts = np.frombuffer(head[16:16 + 4 * n], "<i4").astype(int)
    # Several compression threads may write the blocks in any order: a block ends where the
    # next one in the file starts, which is not always the next one in the data.
    edges = np.append(np.sort(starts), cbytes)
    if edges[0] < 16 + 4 * n or np.any(np.diff(edges) <= 0):
        raise ValueError(f"{url}: unexpected Blosc layout")
    ends = edges[np.searchsorted(edges, starts) + 1]
    spans = []  # (first value, last value) of each level
    for p in LEVELS:
        base = ALL_LEVELS.index(p) * NLAT
        spans.append(((base + r0) * NLON, (base + r1 + 1) * NLON))
    per = size // 4
    groups = [(a // per, (b - 1) // per) for a, b in spans]
    with ThreadPoolExecutor(conns) as ex:
        ranges = _merge([(int(starts[g]), int(ends[g])) for g in sorted({g for a, b in groups for g in range(a, b + 1)})])
        bodies = dict(zip(ranges, ex.map(lambda x: _get(session, url, x[0], x[1] - 1), ranges)))

    def block_of(g: int) -> bytes:
        first, last = next(x for x in ranges if x[0] <= starts[g] < x[1])
        return bodies[first, last][starts[g] - first:ends[g] - first]

    out = np.empty((len(LEVELS), r1 - r0 + 1, NLON), "f4")
    codec = Blosc()
    for k, ((a, b), (g0, g1)) in enumerate(zip(spans, groups)):
        parts = []
        for g in range(g0, g1 + 1):
            block = block_of(g)
            raw = min(size, nbytes - g * size)
            # A buffer with this block only: same flags, one offset (20).
            one = head[:4] + np.array([raw, size if raw == size else raw, 20 + len(block), 20], "<u4").tobytes() + block
            parts.append(np.frombuffer(codec.decode(one), "<f4"))
        v = np.concatenate(parts)
        out[k] = v[a - g0 * per:b - g0 * per].reshape(-1, NLON)
    return out / G, 90 - np.arange(r0, r1 + 1) * 0.25, len(head) + sum(map(len, bodies.values()))


def cut(z: np.ndarray, lat: np.ndarray, lat0: float, lon0: float, radius_km: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Box that holds the circle, from the rows given by `read_rows`."""
    reach = np.degrees(radius_km / 6371.0) + 0.5
    rows = np.where(np.abs(lat - lat0) <= reach)[0]
    half = half_width(lat0, radius_km)
    if half >= 180:
        cols = np.arange(NLON)
    else:
        cols = np.arange(int(np.floor((lon0 - half) / 0.25)), int(np.ceil((lon0 + half) / 0.25)) + 1)
    return z[:, rows][:, :, cols % NLON], lat[rows], cols * 0.25
