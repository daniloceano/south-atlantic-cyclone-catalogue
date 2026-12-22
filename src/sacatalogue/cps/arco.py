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
