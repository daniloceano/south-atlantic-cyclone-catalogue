"""Brightness-temperature values (CM-10): encoding, file body, box mean, sampling.

Synthetic arrays only; nothing is downloaded.
"""

import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sacatalogue.satellite import values

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "satellite"))
import make_satellite_values as msv  # noqa: E402


def test_encode_decode_round_trip_within_half_step():
    v = np.linspace(-110, 55, 10_001)
    b, st = values.encode(v, "ir")
    assert b.dtype == np.uint8 and b.min() == 1 and b.max() == 255
    err = np.abs(values.decode(b, "ir") - v)
    assert err.max() <= values.step("ir") / 2 + 1e-9
    assert st["n_valid"] == v.size and st["n_clip_lo"] == st["n_clip_hi"] == 0


def test_nodata_and_clipping():
    v = np.array([np.nan, -130.0, 80.0, -110.0, 55.0])
    b, st = values.encode(v, "wv")
    assert b.tolist() == [0, 1, 255, 1, 255]
    assert st == {"n_valid": 4, "n_clip_lo": 1, "n_clip_hi": 1, "vmin_obs": -130.0, "vmax_obs": 80.0}
    d = values.decode(b, "wv")
    assert np.isnan(d[0]) and d[1] == -110.0 and d[2] == pytest.approx(55.0)


def test_documented_formula():
    # byte b -> vmin + (b - 1) * (vmax - vmin) / 254 (the formula the site uses)
    for b in (1, 2, 128, 254, 255):
        assert values.decode(np.array([b], np.uint8), "ir")[0] == pytest.approx(-110 + (b - 1) * 165 / 254)


def test_file_body_is_plain_gzip_and_deterministic(tmp_path):
    rng = np.random.default_rng(0)
    codes = rng.integers(0, 256, (values.N, values.N), dtype=np.uint8)
    data = values.to_bytes(codes)
    assert data == values.to_bytes(codes)            # mtime 0: same bytes every run
    assert gzip.decompress(data) == codes.tobytes()  # row-major, no header
    p = tmp_path / "x.u8.gz"
    p.write_bytes(data)
    assert np.array_equal(values.from_bytes(p.read_bytes()), codes)
    assert np.array_equal(values.from_bytes(codes.tobytes()), codes)  # already inflated
    with pytest.raises(ValueError):
        values.from_bytes(b"\x00" * 10)


def test_box_mean_ignores_nan():
    a = np.array([[1.0, 3.0, np.nan, np.nan], [5.0, 7.0, np.nan, 2.0]])
    m = values.box_mean(a, 2)
    assert m.tolist() == [[4.0, 2.0]]
    assert np.isnan(values.box_mean(np.full((2, 2), np.nan))[0, 0])


def test_legend_encoding_block():
    enc = values.legend_encoding()
    assert set(enc) == {"ir", "wv"}
    assert enc["ir"]["nodata"] == 0 and enc["ir"]["width"] == 512 and enc["ir"]["units"] == "°C"
    assert enc["ir"]["step"] == pytest.approx(165 / 254, abs=1e-6)


def test_gridsat_crop_values_nearest_and_kelvin():
    grid = {"lat0": -70.0, "dlat": 1.0, "nlat": 141, "lon0": -180.0, "dlon": 1.0, "nlon": 360}
    field = np.full((141, 360), 250.0, dtype="float32")
    field[70, 140] = 200.0  # lat 0, lon -40
    v = msv.gridsat_crop_values(field, -40.0, 0.0, grid)
    assert v.shape == (512, 512)
    assert np.nanmax(v) == pytest.approx(250.0 - 273.15, abs=1e-4)
    assert np.nanmin(v) == pytest.approx(200.0 - 273.15, abs=1e-4)


def test_goes_crop_values_outside_disk_is_nan():
    grid = {"lon0": -75.0, "x_scale": 5.6e-05, "x_offset": -0.151844, "y_scale": -5.6e-05,
            "y_offset": 0.151844, "nx": 5424, "ny": 5424}
    field = np.full((5424, 5424), 260.0, dtype="float32")
    rc = msv.goes_crop_index(100.0, -30.0, grid)          # Indian Ocean: off the disk
    assert not rc[2].any()
    assert np.isnan(msv.goes_crop_values(field, rc)).all()
    rc = msv.goes_crop_index(-40.0, -30.0, grid)
    v = msv.goes_crop_values(field, rc)
    assert v.shape == (512, 512) and np.nanmax(v) == pytest.approx(260.0 - 273.15, abs=1e-4)


def test_goes_key_from_name():
    name = "OR_ABI-L2-MCMIPF-M6_G16_s20191300000215_e20191300009523_c20191300010032.nc"
    assert msv.goes_key_from_name(name) == f"ABI-L2-MCMIPF/2019/130/00/{name}"


def test_value_path():
    p = msv.value_path(Path("/p"), "wv", 19970326, pd.Timestamp("1997-05-29 12:00"))
    assert str(p) == "/p/satellite_values/wv/1997/19970326_1997052912.u8.gz"
