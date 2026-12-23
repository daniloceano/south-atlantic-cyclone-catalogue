"""wind025 from monthly u10 and v10 files on disk (CM-14). Synthetic global files."""

from datetime import datetime, timedelta

import numpy as np
import pytest

from sacatalogue.era5 import local_wind as lw
from sacatalogue.era5 import ocean as oc

h5py = pytest.importorskip("h5py")
LAT, LON = 90 - 0.25 * np.arange(oc.NLAT), 0.25 * np.arange(oc.NLON)


def values(var, hour, lon):
    """Different at each hour and place; lon in 0–360."""
    base = (LAT[:, None] / 10 + (lon[None] % 360) / 50 + hour) if var == "u10" else np.full((oc.NLAT, len(lon)), 3.0)
    return base.astype("float32")


def write(path, var, hours=30, first_lon=0.0, packed=False, old_time=False, lat=LAT):
    lon = LON + first_lon
    data = np.stack([values(var, h, lon) for h in range(hours)])
    with h5py.File(path, "w") as f:
        if packed:
            codes = np.rint((data - 20) / 0.002).astype("int16")
            codes[7, 400, 0] = -32767
            d = f.create_dataset(var, data=codes, chunks=(12, 181, 360), compression="gzip", compression_opts=1)
            d.attrs.update(scale_factor=0.002, add_offset=20.0, _FillValue=np.array([-32767], "int16"))
        else:
            d = f.create_dataset(var, data=data, chunks=(12, 181, 360), compression="gzip", compression_opts=1)
        d.attrs["units"] = "m s**-1"
        name = "time" if old_time else "valid_time"
        if old_time:
            t = f.create_dataset(name, data=(datetime(2000, 1, 1) - datetime(1900, 1, 1)).days * 24 + np.arange(hours))
            t.attrs["units"] = "hours since 1900-01-01 00:00:00.0"
        else:
            t = f.create_dataset(name, data=946684800 + 3600 * np.arange(hours))
            t.attrs["units"] = "seconds since 1970-01-01"
        f["latitude"], f["longitude"] = lat, lon


def expected(hour):
    rows, cols = oc.rows_cols("wind025")
    return np.hypot(values("u10", hour, LON), values("v10", hour, LON))[rows][:, cols]


@pytest.mark.parametrize("kw", [{}, {"first_lon": -180.0, "packed": True, "old_time": True}])
def test_speed_on_the_store_grid(tmp_path, kw):
    for var in ("u10", "v10"):
        write(tmp_path / f"{var}_2000_01.nc", var, **kw)
    wanted = [datetime(2000, 1, 1) + timedelta(hours=h) for h in (0, 6, 12, 18, 24)]
    out = dict(lw.speeds(str(tmp_path / "{var}_{year}_{month:02d}.nc"), 2000, 1, wanted))
    assert list(out) == wanted
    for t, v in out.items():
        assert v.shape == (381, 561)
        assert np.abs(v - expected(int((t - wanted[0]).total_seconds() // 3600))).max() < 0.003


def test_uneven_times_are_read_one_by_one(tmp_path):
    for var in ("u10", "v10"):
        write(tmp_path / f"{var}.nc", var)
    wanted = [datetime(2000, 1, 1, h) for h in (0, 6, 18)]
    out = dict(lw.speeds(str(tmp_path / "{var}.nc"), 2000, 1, wanted))
    assert list(out) == wanted
    assert np.abs(out[wanted[2]] - expected(18)).max() < 1e-4


def test_fill_value_becomes_nan(tmp_path):
    write(tmp_path / "u10.nc", "u10", packed=True)
    c = lw.Component(tmp_path / "u10.nc", "u10")
    v = c.read([7])
    c.close()
    assert np.isnan(v).sum() == 1 and np.isnan(v[0, 400 - oc.ROW0, -oc.COL0])


def test_unexpected_files_are_refused(tmp_path):
    write(tmp_path / "u10_2000_01.nc", "u10", lat=LAT[::-1])
    write(tmp_path / "v10_2000_01.nc", "v10")
    template = str(tmp_path / "{var}_{year}_{month:02d}.nc")
    with pytest.raises(ValueError, match="latitudes"):
        next(lw.speeds(template, 2000, 1, [datetime(2000, 1, 1)]))
    write(tmp_path / "u10_2000_01.nc", "u10")
    with pytest.raises(ValueError, match="not in the file"):
        next(lw.speeds(template, 2000, 1, [datetime(2000, 1, 9)]))
