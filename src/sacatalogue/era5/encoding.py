"""ERA5 fields stored for the site (front CM-11): fields, grid and file format.

One regional store for the whole catalogue, not one crop per cyclone: every field is
kept for every 6-hourly time from the catalogue's first to its last point, over the
band 90° S – 20° N at all longitudes, so the browser reads only the times of the
cyclone that is open and nothing is duplicated between cyclones.

Source: ERA5 on the 0.703125° grid (512 × 256, first-order conservative regridding of
the 0.25° ERA5 by WeatherBench 2), 6-hourly, 13 pressure levels, from the public
ARCO-ERA5 bucket (``sacatalogue.era5.arco``). Nothing here changes the values beyond
the unit conversions listed in ``FIELDS`` and the packing below.

Grid kept (row 0 = north):

- latitude: the source's cell centres from +20.0391° down to −89.6484°, step
  0.703125° (157 rows);
- longitude: the source's cell centres from 0° to 359.296875° east, step 0.703125°
  (512 columns), i.e. column ``j`` is at ``j × 0.703125`` °E.

File format ``i16-delta-gzip/1``, one file per field and time,
``era5/{field}/{YYYY}/{YYYYMMDDHH}.i16.gz``:

- integer code ``n = round((value − offset) / step)`` in int16; ``−32768`` = no data;
  codes beyond ±32767 are clipped (counted by ``check``);
- each row (west → east) is stored as its first code followed by the differences
  between neighbours, in int16 arithmetic (wrapping), so ``code[j] = code[j−1] + d[j]``
  modulo 2¹⁶ restores it exactly;
- little-endian, ``rows × cols`` values, no header, gzip (level 6, ``mtime`` 0);
- value = ``offset + step × n``, in the field's ``units``; the error is at most
  ``step / 2``.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np

FORMAT = "i16-delta-gzip/1"
NODATA = -32768
QMAX = 32767
G0 = 9.80665  # m s-2, WMO standard gravity (geopotential -> geopotential height)

DLON = 0.703125
NLON_SRC = 512
NLAT_SRC = 256
LAT_NORTH_LIMIT = 20.5  # keep source rows with latitude <= this (deg)

# field -> source variable, level (hPa, None = single level), scale applied to the
# source value (source units -> stored units), stored units, offset, step, label.
FIELDS: dict[str, dict] = {
    "msl": {"var": "mean_sea_level_pressure", "level": None, "scale": 0.01, "units": "hPa",
            "offset": 1000.0, "step": 0.1, "label": "Mean sea level pressure",
            "source_units": "Pa"},
    "u10": {"var": "10m_u_component_of_wind", "level": None, "scale": 1.0, "units": "m s-1",
            "offset": 0.0, "step": 0.1, "label": "10 m wind, eastward component",
            "source_units": "m s-1"},
    "v10": {"var": "10m_v_component_of_wind", "level": None, "scale": 1.0, "units": "m s-1",
            "offset": 0.0, "step": 0.1, "label": "10 m wind, northward component",
            "source_units": "m s-1"},
    "z500": {"var": "geopotential", "level": 500, "scale": 1.0 / G0, "units": "m",
             "offset": 5500.0, "step": 1.0, "label": "500 hPa geopotential height (z / 9.80665)",
             "source_units": "m2 s-2"},
    "u500": {"var": "u_component_of_wind", "level": 500, "scale": 1.0, "units": "m s-1",
             "offset": 0.0, "step": 0.1, "label": "500 hPa wind, eastward component",
             "source_units": "m s-1"},
    "v500": {"var": "v_component_of_wind", "level": 500, "scale": 1.0, "units": "m s-1",
             "offset": 0.0, "step": 0.1, "label": "500 hPa wind, northward component",
             "source_units": "m s-1"},
    "u250": {"var": "u_component_of_wind", "level": 250, "scale": 1.0, "units": "m s-1",
             "offset": 0.0, "step": 0.1, "label": "250 hPa wind, eastward component",
             "source_units": "m s-1"},
    "v250": {"var": "v_component_of_wind", "level": 250, "scale": 1.0, "units": "m s-1",
             "offset": 0.0, "step": 0.1, "label": "250 hPa wind, northward component",
             "source_units": "m s-1"},
}


def source_vars() -> list[str]:
    """Source variables needed by FIELDS, in a stable order."""
    out: list[str] = []
    for f in FIELDS.values():
        if f["var"] not in out:
            out.append(f["var"])
    return out


def encode(values: np.ndarray, field: str) -> tuple[np.ndarray, dict]:
    """int16 codes of values already in the stored units (NaN = no data) and counts."""
    f = FIELDS[field]
    v = np.asarray(values, dtype="float64")
    ok = np.isfinite(v)
    q = np.rint((np.where(ok, v, f["offset"]) - f["offset"]) / f["step"])
    n_clip = int((ok & (np.abs(q) > QMAX)).sum())
    q = np.clip(q, -QMAX, QMAX)
    q = np.where(ok, q, NODATA).astype("<i2")
    stats = {"n_valid": int(ok.sum()), "n_clip": n_clip,
             "vmin": float(v[ok].min()) if ok.any() else None,
             "vmax": float(v[ok].max()) if ok.any() else None}
    return q, stats


def decode(codes: np.ndarray, field: str) -> np.ndarray:
    f = FIELDS[field]
    c = np.asarray(codes)
    out = f["offset"] + f["step"] * c.astype("float64")
    return np.where(c == NODATA, np.nan, out)


def delta_rows(codes: np.ndarray) -> np.ndarray:
    """First code of each row, then neighbour differences (int16, wrapping)."""
    c = np.asarray(codes, dtype="<i4")
    d = c.copy()
    d[:, 1:] = c[:, 1:] - c[:, :-1]
    return (((d + 32768) % 65536) - 32768).astype("<i2")


def undelta_rows(d: np.ndarray) -> np.ndarray:
    """Inverse of ``delta_rows`` (cumulative sum modulo 2**16)."""
    s = np.cumsum(np.asarray(d, dtype="<i8"), axis=1)
    return (((s + 32768) % 65536) - 32768).astype("<i2")


def same_header(b: bytes) -> bytes:
    """Byte 9 of a gzip file names the operating system, and Python versions fill it in
    differently (3 or 255). Always 3, so that the same field gives the same file."""
    return b[:9] + b"\x03" + b[10:]


def file_body(codes: np.ndarray) -> bytes:
    return same_header(gzip.compress(delta_rows(codes).tobytes(), compresslevel=6, mtime=0))


def read_body(data: bytes, rows: int, cols: int) -> np.ndarray:
    raw = gzip.decompress(data)
    if len(raw) != rows * cols * 2:
        raise ValueError(f"expected {rows * cols * 2} bytes, got {len(raw)}")
    return undelta_rows(np.frombuffer(raw, dtype="<i2").reshape(rows, cols))


def rel_path(field: str, stamp: str) -> str:
    """Path under the processed folder; ``stamp`` = YYYYMMDDHH."""
    return f"era5/{field}/{stamp[:4]}/{stamp}.i16.gz"


def write_atomic(path: Path, data: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".part")
    tmp.write_bytes(data)
    tmp.replace(path)


def grid_meta(lat_kept: np.ndarray) -> dict:
    """Grid block of meta.json from the kept latitudes (north first)."""
    return {"rows": int(lat_kept.size), "cols": NLON_SRC,
            "lat_first": float(lat_kept[0]), "lat_last": float(lat_kept[-1]),
            "dlat": -DLON, "lon_first": 0.0, "dlon": DLON,
            "note": "cell centres; row 0 north; column j at j*dlon degrees east (0..360)"}


def fields_meta() -> dict:
    """Per-field block of meta.json (what the browser needs to decode and label)."""
    return {k: {"label": f["label"], "units": f["units"], "offset": f["offset"],
                "step": f["step"], "nodata": NODATA, "source_variable": f["var"],
                "level_hPa": f["level"], "source_units": f["source_units"],
                "conversion": f"stored = source x {f['scale']:.10g}"}
            for k, f in FIELDS.items()}
