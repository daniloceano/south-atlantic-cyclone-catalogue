"""Read the public ARCO-ERA5 copy over HTTPS (front CM-11). No key, no account.

Store: ``gs://gcp-public-data-arco-era5/ar/1959-2022-6h-512x256_equiangular_conservative.zarr``
(Zarr v2, consolidated metadata), read at
``https://storage.googleapis.com/gcp-public-data-arco-era5/ar/…``. 6-hourly ERA5 from
1959-01-01 00 UTC, time index ``i`` = ``6 i`` hours after it; chunks of 8 times and the
whole globe (13 levels for pressure-level variables); Blosc/LZ4 float32; dimensions
``(time, [level,] longitude, latitude)`` with latitude ascending.

Every chunk is global, so reading a region costs as much as reading the globe; one
"group" (8 times) of the 6 variables used here is ≈ 134 MB (measured 2026-12-21).
"""

from __future__ import annotations

import json
import time
from datetime import datetime, timedelta

import numpy as np
import requests

BASE = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/"
STORE = "1959-2022-6h-512x256_equiangular_conservative.zarr"
T0 = datetime(1959, 1, 1)
STEP_H = 6
CHUNK_T = 8

_session = None


def session() -> requests.Session:
    global _session
    if _session is None:
        _session = requests.Session()
        _session.headers["User-Agent"] = "sacatalogue-era5"
    return _session


def url(key: str) -> str:
    return f"{BASE}{STORE}/{key}"


def get(key: str, retries: int = 6, timeout: float = 180.0) -> bytes:
    """GET one object, retrying network errors with backoff (1, 2, 4 … s)."""
    for k in range(retries):
        try:
            r = session().get(url(key), timeout=timeout)
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if k == retries - 1:
                raise
            time.sleep(2 ** k)
    raise RuntimeError("unreachable")


def metadata() -> dict:
    return json.loads(get(".zmetadata"))["metadata"]


def blosc_decode(raw: bytes) -> bytes:
    from numcodecs import Blosc  # imported here so the library imports without it
    return Blosc().decode(raw)


def read_coord(meta: dict, name: str) -> np.ndarray:
    za = meta[f"{name}/.zarray"]
    return np.frombuffer(blosc_decode(get(f"{name}/0")), dtype=za["dtype"]).reshape(za["chunks"])


def time_index(t: datetime) -> int:
    h = (t - T0).total_seconds() / 3600
    if h % STEP_H:
        raise ValueError(f"{t} is not a 6-hourly time")
    return int(h // STEP_H)


def index_time(i: int) -> datetime:
    return T0 + timedelta(hours=STEP_H * int(i))


def read_group(meta: dict, var: str, group: int) -> tuple[np.ndarray, int]:
    """Float32 array of one chunk (8 times) and the bytes read."""
    za = meta[f"{var}/.zarray"]
    nd = len(za["shape"])
    key = f"{var}/{group}" + ".0" * (nd - 1)
    raw = get(key)
    arr = np.frombuffer(blosc_decode(raw), dtype=za["dtype"]).reshape(za["chunks"])
    return arr, len(raw)


def check_layout(meta: dict, var: str) -> None:
    """Fail closed if the store's layout is not the one this code was written for."""
    za = meta[f"{var}/.zarray"]
    dims = meta[f"{var}/.zattrs"]["_ARRAY_DIMENSIONS"]
    if dims[0] != "time" or dims[-2:] != ["longitude", "latitude"]:
        raise SystemExit(f"{var}: unexpected dimensions {dims}")
    if za["chunks"][0] != CHUNK_T or za["chunks"][-2:] != [512, 256]:
        raise SystemExit(f"{var}: unexpected chunks {za['chunks']}")
    comp = (za.get("compressor") or {}).get("id")
    if comp != "blosc" or za.get("filters"):
        raise SystemExit(f"{var}: unexpected codec {comp} / filters {za.get('filters')}")
