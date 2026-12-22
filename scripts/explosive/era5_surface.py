"""Single-level fields of the public ARCO-ERA5 copy (0.25 deg, hourly), over HTTPS, without a key."""
from datetime import datetime

import numpy as np
import pandas as pd
import requests
from numcodecs import Blosc

URL = ("https://storage.googleapis.com/gcp-public-data-arco-era5/ar/"
       "full_37-1h-0p25deg-chunk-1.zarr-v3/{name}/{i}.0.0")
SESSION = requests.Session()
SESSION.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=32, max_retries=5))
LAT = np.radians(90 - np.arange(721) * 0.25)[:, None]
LON = np.radians(np.arange(1440) * 0.25)[None]


def read_field(name: str, t) -> np.ndarray:
    """Field [latitude 90 to -90, longitude 0 to 359.75], in the units of the store."""
    i = int((pd.Timestamp(t) - datetime(1900, 1, 1)) / pd.Timedelta("1h"))
    r = SESSION.get(URL.format(name=name, i=i), timeout=120)
    r.raise_for_status()
    return np.frombuffer(Blosc().decode(r.content), "<f4").reshape(721, 1440)


def angular_distance(lat: float, lon: float, first: int = 0, last: int = 721) -> np.ndarray:
    """Great-circle distance (degrees) from a position to the grid rows first..last-1."""
    y = np.radians(lat)
    c = np.sin(LAT[first:last]) * np.sin(y) + np.cos(LAT[first:last]) * np.cos(y) * np.cos(LON - np.radians(lon))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))
