"""10 m wind speed from monthly ERA5 files already on disk (front CM-14).

The files are CDS downloads (netCDF-4, one per month and component, hourly, global 0.25°).
Speed is √(u² + v²) at the 6-hourly times, on the grid of the ``wind025`` store. Layouts other
than the one expected fail closed.
"""

from __future__ import annotations

import re
from collections.abc import Iterator
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

from . import ocean as oc

NAMES = {"u10": ("u10", "10u"), "v10": ("v10", "10v")}


def month_file(template: str, var: str, year: int, month: int) -> Path:
    """``template`` holds {var}, {year} and {month}; {month:02d} gives two digits."""
    return Path(template.format(var=var, year=year, month=month))


def _text(x) -> str:
    return x.decode() if isinstance(x, bytes) else str(x)


def file_times(ds) -> list[datetime]:
    m = re.match(r"(seconds|hours) since (\d{4}-\d{1,2}-\d{1,2})(?:[ T](\d{1,2}):(\d{2})(?::(\d{2})(?:\.0*)?)?)?",
                 _text(ds.attrs["units"]))
    if not m:
        raise ValueError(f"time units not understood: {_text(ds.attrs['units'])}")
    y, mo, d = (int(x) for x in m[2].split("-"))
    t0 = datetime(y, mo, d, *(int(x or 0) for x in m.groups()[2:]))
    unit = {"seconds": 1, "hours": 3600}[m[1]]
    return [t0 + timedelta(seconds=int(x) * unit) for x in ds[:]]


class Component:
    """One monthly file of one wind component."""

    def __init__(self, path: Path, var: str):
        import h5py

        self.f = h5py.File(path, "r")
        try:
            name = next((n for n in NAMES[var] if n in self.f), None)
            if name is None:
                raise ValueError(f"{path}: no {var}")
            self.d = self.f[name]
            time = next((n for n in ("valid_time", "time") if n in self.f and self.f[n].ndim == 1), None)
            if time is None:
                raise ValueError(f"{path}: no time axis")
            self.times = file_times(self.f[time])
            lat, lon = self.f["latitude"][:], self.f["longitude"][:]
            if self.d.shape != (len(self.times), oc.NLAT, oc.NLON):
                raise ValueError(f"{path}: shape {self.d.shape}")
            if not np.allclose(lat, 90 - 0.25 * np.arange(oc.NLAT), atol=1e-3):
                raise ValueError(f"{path}: latitudes are not 90 to -90 by 0.25")
            j = np.rint(lon.astype("float64") / 0.25).astype(int)
            if not np.allclose(lon, 0.25 * j, atol=1e-3) or not np.array_equal(np.diff(j), np.ones(oc.NLON - 1)):
                raise ValueError(f"{path}: longitudes are not 0.25 apart")
            self.col = (oc.rows_cols("wind025")[1] - j[0]) % oc.NLON  # file column of each store column
            units = _text(self.d.attrs.get("units", ""))
            if units.replace("**", "").replace("/", " ") not in ("m s-1", "m s"):
                raise ValueError(f"{path}: units {units!r}")
        except Exception:
            self.f.close()
            raise

    def read(self, index: list[int]) -> np.ndarray:
        """Values [time, row, column] of the store's region; NaN = no data."""
        a, b, step = index[0], index[-1] + 1, (index[1] - index[0] if len(index) > 1 else 1)
        if index != list(range(a, b, step)):
            raise ValueError("times are not evenly spaced")
        raw = self.d[a:b:step, oc.ROW0:oc.ROW1 + 1, :][:, :, self.col]
        v = raw.astype("float64")
        for k in ("_FillValue", "missing_value"):
            if k in self.d.attrs:
                v[raw == np.ravel(self.d.attrs[k])[0]] = np.nan
        return v * float(np.ravel(self.d.attrs.get("scale_factor", 1.0))[0]) + float(
            np.ravel(self.d.attrs.get("add_offset", 0.0))[0])

    def close(self) -> None:
        self.f.close()


def speeds(template: str, year: int, month: int, wanted: list[datetime]) -> Iterator[tuple[datetime, np.ndarray]]:
    """Speed at each wanted time of the month, read in the time blocks of the file."""
    u = v = None
    try:
        u = Component(month_file(template, "u10", year, month), "u10")
        v = Component(month_file(template, "v10", year, month), "v10")
        if u.times != v.times:
            raise ValueError(f"{year}-{month:02d}: u10 and v10 have different times")
        at = {t: i for i, t in enumerate(u.times)}
        if len(at) != len(u.times):
            raise ValueError(f"{year}-{month:02d}: repeated times")
        lost = [t for t in wanted if t not in at]
        if lost:
            raise ValueError(f"{year}-{month:02d}: {len(lost)} times are not in the file (first {lost[0]})")
        block = (u.d.chunks or (24,))[0]
        groups: dict[int, list[datetime]] = {}
        for t in wanted:
            groups.setdefault(at[t] // max(block, 24), []).append(t)
        for ts in groups.values():
            index = [at[t] for t in ts]
            even = len(set(np.diff(index))) <= 1  # not after an interrupted run that left holes
            for some in [index] if even else [[i] for i in index]:
                yield from zip([u.times[i] for i in some], np.hypot(u.read(some), v.read(some)))
    finally:
        for c in (u, v):
            if c is not None:
                c.close()
