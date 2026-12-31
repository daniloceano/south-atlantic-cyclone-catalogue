"""Wind, wave and sea surface temperature stores for the site (front CM-14).

Three stores, each with one grid and its own ``meta.json``, in the file format of the
CM-11 store (``i16-delta-gzip/1``, ``sacatalogue.era5.encoding``), over 20° N – 75° S,
100° W – 40° E:

- ``wind025``: 10 m wind speed, 0.25°, every 6 h;
- ``waves``: significant height, peak period, mean direction and energy period (CM-18) of
  combined wind waves and swell, 0.5°, every 6 h, and once the depth of the wave model. The public copy holds waves on 0.25°, but its odd rows and
  columns are linear interpolations of the even ones (checked by ``interpolated_share``),
  so the 0.5° points are kept as they are and nothing is lost;
- ``sst``: sea surface temperature, 0.25°, once a day (12 UTC).

Source: public ARCO-ERA5 over HTTPS (no key). Wind speed and SST come from the 6-hourly
0.25° store, waves from the hourly 0.25° store (the first has no waves, the second no wind
speed). A chunk is one global field in one Blosc buffer made of independent blocks of 91
rows, so only the blocks that hold the domain are requested (about 60 % of the bytes).
"""

from __future__ import annotations

import gzip
import threading
import time
from datetime import datetime, timedelta

import numpy as np

from .encoding import NODATA, QMAX, delta_rows, same_header, undelta_rows

BUCKET = "gcp-public-data-arco-era5/ar"
SOURCES = {  # store -> first time and hours between times
    "6h": {"name": "1959-2022-6h-1440x721.zarr", "t0": datetime(1959, 1, 1), "hours": 6},
    "1h": {"name": "full_37-1h-0p25deg-chunk-1.zarr-v3", "t0": datetime(1900, 1, 1), "hours": 1},
}
NLAT, NLON = 721, 1440
ROW0, ROW1 = 280, 660        # 20 N … 75 S on the 0.25 deg grid, both included
COL0, COL1 = -400, 160       # 100 W … 40 E, both included
KELVIN = 273.15

STORES: dict[str, dict] = {
    "wind025": {
        "source": "6h", "stride": 1, "step_hours": 6, "hour": 0,
        "fields": {"ws10": {"var": "10m_wind_speed", "units": "m s-1", "add": 0.0, "offset": 0.0,
                            "step": 0.1, "label": "10 m wind speed", "range": (0, 80)}}},
    "waves": {
        "source": "1h", "stride": 2, "step_hours": 6, "hour": 0,
        "fields": {
            "hs": {"var": "significant_height_of_combined_wind_waves_and_swell", "units": "m", "add": 0.0,
                   "offset": 0.0, "step": 0.05, "range": (0, 25),
                   "label": "Significant height of combined wind waves and swell"},
            "tp": {"var": "peak_wave_period", "units": "s", "add": 0.0, "offset": 0.0, "step": 0.1,
                   "label": "Peak wave period", "range": (0, 40)},
            "mwd": {"var": "mean_wave_direction", "units": "degrees (coming from)", "add": 0.0, "offset": 0.0,
                    "step": 2.0, "label": "Mean wave direction", "range": (0, 360)},
            # ERA5's mean wave period is m(-1)/m(0) of the spectrum: the energy period (docs/ocean-fields.md).
            "te": {"var": "mean_wave_period", "units": "s", "add": 0.0, "offset": 0.0, "step": 0.1,
                   "label": "Energy period (mean wave period)", "range": (0, 40)}},
        # One file for all times: {store}/static/{field}.i16.gz.
        "static": {
            "depth": {"var": "model_bathymetry", "units": "m", "add": 0.0, "offset": 0.0, "step": 1.0,
                      "label": "Depth of the wave model (999 = 999 m or more)", "range": (0, 999)}}},
    "sst": {
        "source": "6h", "stride": 1, "step_hours": 24, "hour": 12,
        "fields": {"sst": {"var": "sea_surface_temperature", "units": "degC", "add": -KELVIN, "offset": 0.0,
                           "step": 0.05, "label": "Sea surface temperature", "range": (-5, 45)}}},
}


class RateLimit:
    """Keeps the mean download rate, over all threads, at or below ``mb_s`` (0 = no limit)."""

    def __init__(self, mb_s: float):
        self.rate = mb_s * 1e6
        self.free_at = time.monotonic()
        self.lock = threading.Lock()

    def wait(self, nbytes: int) -> None:
        if self.rate <= 0:
            return
        with self.lock:
            now = time.monotonic()
            self.free_at = max(self.free_at, now) + nbytes / self.rate
            pause = self.free_at - now
        time.sleep(pause)


def rows_cols(store: str) -> tuple[np.ndarray, np.ndarray]:
    """Rows and columns (0–1439) of the 0.25° global grid that the store keeps."""
    k = STORES[store]["stride"]
    return np.arange(ROW0, ROW1 + 1, k), np.arange(COL0, COL1 + 1, k) % NLON


def grid_meta(store: str) -> dict:
    k = STORES[store]["stride"]
    rows, cols = rows_cols(store)
    return {"rows": len(rows), "cols": len(cols), "lat_first": 90 - 0.25 * ROW0, "lat_last": 90 - 0.25 * ROW1,
            "dlat": -0.25 * k, "lon_first": 0.25 * COL0, "dlon": 0.25 * k,
            "note": "grid points; row 0 north; column j at lon_first + j*dlon degrees east"}


def times(store: str, t0: datetime, t1: datetime) -> list[datetime]:
    """Times of the store that cover t0 … t1 (whole days, so the climatology is even)."""
    s = STORES[store]
    t = datetime(t0.year, t0.month, t0.day, s["hour"])
    end = datetime(t1.year, t1.month, t1.day) + timedelta(days=1)
    out = []
    while t < end:
        out.append(t)
        t += timedelta(hours=s["step_hours"])
    return out


def chunk_url(source: str, var: str, t: datetime) -> str:
    s = SOURCES[source]
    i, rest = divmod(int((t - s["t0"]).total_seconds()), s["hours"] * 3600)
    if rest or i < 0:
        raise ValueError(f"{t} is not a time of the {source} store")
    return f"https://storage.googleapis.com/{BUCKET}/{s['name']}/{var}/{i}.0.0"


def _get(session, url: str, first: int, last: int, limit: RateLimit | None, retries: int = 6) -> bytes:
    import requests

    for k in range(retries):
        try:
            r = session.get(url, headers={"Range": f"bytes={first}-{last}"}, timeout=120)
            r.raise_for_status()
            if r.status_code != 206 or not r.content:
                raise requests.RequestException(f"range answer {r.status_code}, {len(r.content)} bytes")
            if limit:
                limit.wait(len(r.content))
            return r.content
        except requests.RequestException as e:
            absent = e.response is not None and e.response.status_code == 404
            if absent or k == retries - 1:
                raise
            time.sleep(2 ** k)
    raise AssertionError


def blocks(head: bytes) -> tuple[np.ndarray, np.ndarray]:
    """First and last byte (excluded) of each block, in the order of the values. The blocks
    may lie in the buffer in any order. Fails closed on an unexpected layout."""
    nbytes, size, cbytes = (int(x) for x in np.frombuffer(head[4:16], "<u4"))
    n = -(-nbytes // size)
    if nbytes != NLAT * NLON * 4 or head[3] != 4 or head[2] & 2 or 16 + 4 * n > len(head):
        raise ValueError("unexpected Blosc layout")
    starts = np.frombuffer(head[16:16 + 4 * n], "<i4").astype(int)
    order = np.sort(starts)
    if order[0] != 16 + 4 * n or np.any(np.diff(order) <= 0) or order[-1] >= cbytes:
        raise ValueError("unexpected Blosc block offsets")
    return starts, np.append(order, cbytes)[np.searchsorted(order, starts) + 1]


def read_domain(source: str, var: str, t: datetime, session,
                limit: RateLimit | None = None) -> tuple[np.ndarray, int]:
    """Source values on rows ROW0 … ROW1, all longitudes, and the bytes read."""
    from numcodecs import Blosc

    url = chunk_url(source, var, t)
    head = _get(session, url, 0, 255, limit)
    starts, ends = blocks(head)
    nbytes, size = (int(x) for x in np.frombuffer(head[4:12], "<u4"))
    per = size // 4
    a, b = ROW0 * NLON, (ROW1 + 1) * NLON
    g0, g1 = a // per, (b - 1) // per
    lo, hi = int(starts[g0:g1 + 1].min()), int(ends[g0:g1 + 1].max())
    body = _get(session, url, lo, hi - 1, limit)
    if len(body) != hi - lo:
        raise ValueError(f"{url}: {len(body)} bytes instead of {hi - lo}")
    codec, parts = Blosc(), []
    for g in range(g0, g1 + 1):
        block = body[starts[g] - lo:ends[g] - lo]
        raw = min(size, nbytes - g * size)
        # A buffer with this block only: one offset (20) and the same flags, except that a
        # shorter last block is never split in streams (flag 0x10), as Blosc writes it.
        flags = head[2] | (0x10 if raw < size else 0)
        one = head[:2] + bytes([flags, head[3]]) + np.array([raw, raw, 20 + len(block), 20], "<u4").tobytes() + block
        parts.append(np.frombuffer(codec.decode(one), "<f4"))
    v = np.concatenate(parts)
    return v[a - g0 * per:b - g0 * per].reshape(-1, NLON), len(head) + len(body)


def cut(values: np.ndarray, store: str, field: str) -> np.ndarray:
    """The store's points, in stored units, from the rows given by ``read_domain``."""
    rows, cols = rows_cols(store)
    s = STORES[store]
    f = s["fields"].get(field) or s["static"][field]
    return values[rows - ROW0][:, cols].astype("float64") + f["add"]


def interpolated_share(values: np.ndarray) -> float:
    """Median distance of the odd columns from the mean of their neighbours, relative to the
    same distance of the even columns: near 0 when the odd columns are interpolated."""
    d = np.abs(values[::2, 1:-1] - 0.5 * (values[::2, :-2] + values[::2, 2:]))
    return float(np.nanmedian(d[:, ::2]) / np.nanmedian(d[:, 1::2]))


# --- packing --------------------------------------------------------------------------

def encode(values: np.ndarray, offset: float, step: float) -> tuple[np.ndarray, int]:
    """int16 codes (NaN = no data) and the number of clipped values."""
    v = np.asarray(values, "float64")
    ok = np.isfinite(v)
    q = np.rint((np.where(ok, v, offset) - offset) / step)
    clipped = int((np.abs(q) > QMAX).sum())
    return np.where(ok, np.clip(q, -QMAX, QMAX), NODATA).astype("<i2"), clipped


def decode(codes: np.ndarray, offset: float, step: float) -> np.ndarray:
    return np.where(codes == NODATA, np.nan, offset + step * codes.astype("float64"))


def pack(codes: np.ndarray) -> bytes:
    return same_header(gzip.compress(delta_rows(codes).tobytes(), compresslevel=6, mtime=0))


def unpack(data: bytes, rows: int, cols: int) -> np.ndarray:
    raw = gzip.decompress(data)
    if len(raw) != rows * cols * 2:
        raise ValueError(f"expected {rows * cols * 2} bytes, got {len(raw)}")
    return undelta_rows(np.frombuffer(raw, "<i2").reshape(rows, cols))


def rel_path(store: str, field: str, t: datetime) -> str:
    return f"{store}/{field}/{t:%Y}/{t:%Y%m%d%H}.i16.gz"


# --- climatologies --------------------------------------------------------------------

def percentile_codes(hist: np.ndarray, percentiles: list[float]) -> np.ndarray:
    """[percentile, cell] codes from counts [cell, code].

    The percentile p is the smallest stored value whose cumulative frequency reaches p %
    (inverse of the empirical distribution, no interpolation between values), so at most
    (100 - p) % of the times are strictly above it. Cells with no data give NODATA.
    """
    cum = np.cumsum(hist, axis=1, dtype="int64")
    n = cum[:, -1]
    out = np.empty((len(percentiles), hist.shape[0]), "<i2")
    for k, p in enumerate(percentiles):
        need = np.maximum(np.ceil(n * p / 100 - 1e-9), 1)
        out[k] = np.where(n > 0, np.argmax(cum >= need[:, None], axis=1), NODATA)
    return out


def day_index(t: datetime) -> int:
    """0–365, day of a leap year, so that 1 March has the same index every year."""
    return (datetime(2000, t.month, t.day) - datetime(2000, 1, 1)).days


def daily_climatology(total: np.ndarray, count: np.ndarray, window: int = 11, smooth: int = 31) -> np.ndarray:
    """Mean per day of the year from sums and counts [366, ...]: every value of the
    reference period inside a centred ``window`` of days, then a running mean of
    ``smooth`` days, both around the year (the scheme of Hobday et al. 2016)."""
    def around(x: np.ndarray, w: int) -> np.ndarray:
        h = w // 2
        y = np.concatenate([x[-h:], x, x[:h]])
        c = np.concatenate([np.zeros((1, *x.shape[1:])), np.cumsum(y, axis=0, dtype="float64")])
        return c[w:] - c[:-w]

    n = around(count.astype("float64"), window)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean = around(total, window) / n
    ok = np.isfinite(mean)
    k = around(ok.astype("float64"), smooth)
    with np.errstate(invalid="ignore", divide="ignore"):
        return around(np.where(ok, mean, 0.0), smooth) / np.where(k > 0, k, np.nan)
