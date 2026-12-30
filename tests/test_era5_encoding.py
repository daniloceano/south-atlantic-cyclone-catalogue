"""ERA5 fields for the site (CM-11): encoding, row deltas, file body, paths.

Synthetic arrays only; nothing is downloaded.
"""

import gzip

import numpy as np
import pytest

from sacatalogue.era5 import encoding as enc


@pytest.mark.parametrize("field", list(enc.FIELDS))
def test_round_trip_within_half_step(field):
    f = enc.FIELDS[field]
    rng = np.random.default_rng(1)
    v = f["offset"] + rng.uniform(-3000, 3000, size=(157, 512)) * f["step"]
    codes, st = enc.encode(v, field)
    back = enc.decode(enc.read_body(enc.file_body(codes), 157, 512), field)
    assert np.abs(back - v).max() <= f["step"] / 2 + 1e-9
    assert st["n_clip"] == 0 and st["n_valid"] == v.size


def test_delta_wraps_and_restores_extremes():
    c = np.array([[32767, -32767, 32767, 0, -32768, 5]], dtype="<i2")
    d = enc.delta_rows(c)
    assert d.dtype == np.dtype("<i2")
    assert (enc.undelta_rows(d) == c).all()


def test_nodata_and_clipping():
    v = np.array([[np.nan, 1000.0, 1000.0 + 0.1 * 40000, 1000.0 - 0.1 * 40000]])
    codes, st = enc.encode(v, "msl")
    assert codes.tolist() == [[enc.NODATA, 0, enc.QMAX, -enc.QMAX]]
    assert st["n_clip"] == 2 and st["n_valid"] == 3
    d = enc.decode(codes, "msl")
    assert np.isnan(d[0, 0]) and d[0, 1] == 1000.0


def test_body_layout_is_documented_one():
    # gzip of int16 little-endian rows: first code, then neighbour differences
    codes = np.array([[10, 12, 9], [-5, -5, 0]], dtype="<i2")
    raw = gzip.decompress(enc.file_body(codes))
    assert np.frombuffer(raw, "<i2").tolist() == [10, 2, -3, -5, 0, 5]


def test_documented_value_formula_and_units():
    assert enc.decode(np.array([137]), "msl")[0] == pytest.approx(1013.7)
    assert enc.decode(np.array([-80]), "z500")[0] == pytest.approx(5420.0)
    assert enc.FIELDS["z500"]["scale"] == pytest.approx(1 / 9.80665)
    assert enc.FIELDS["msl"]["scale"] == 0.01


def test_paths_and_meta():
    assert enc.rel_path("u250", "2019060112") == "era5/u250/2019/2019060112.i16.gz"
    m = enc.fields_meta()
    assert set(m) == set(enc.FIELDS) and m["msl"]["units"] == "hPa"
    lat = np.arange(20.0390625, -90, -0.703125)
    g = enc.grid_meta(lat)
    assert g["rows"] == lat.size and g["cols"] == 512 and g["dlat"] < 0


def test_file_does_not_depend_on_the_python_version():
    from sacatalogue.era5 import encoding, ocean

    codes = np.arange(12, dtype="<i2").reshape(3, 4)
    for body in (encoding.file_body(codes), ocean.pack(codes)):
        assert body[:10] == bytes([0x1F, 0x8B, 8, 0, 0, 0, 0, 0, 0, 3])
