"""Wind, wave and SST stores (CM-14): grid, partial read, packing, climatologies.

Synthetic arrays only; nothing is downloaded.
"""

from datetime import datetime

import numpy as np
import pytest

from sacatalogue.era5 import ocean as oc
from sacatalogue.era5.encoding import NODATA


@pytest.mark.parametrize("store", list(oc.STORES))
def test_grid_matches_the_points_cut(store):
    lat = np.repeat((90 - 0.25 * np.arange(oc.ROW0, oc.ROW1 + 1))[:, None], oc.NLON, 1)
    lon = np.repeat((0.25 * np.arange(oc.NLON))[None], lat.shape[0], 0)
    g, name = oc.grid_meta(store), next(iter(oc.STORES[store]["fields"]))
    add = oc.STORES[store]["fields"][name]["add"]
    la, lo = oc.cut(lat, store, name) - add, oc.cut(lon, store, name) - add
    assert la.shape == (g["rows"], g["cols"])
    assert np.allclose(la[:, 0], g["lat_first"] + g["dlat"] * np.arange(g["rows"]))
    assert np.allclose(lo[0], (g["lon_first"] + g["dlon"] * np.arange(g["cols"])) % 360)
    assert g["lat_last"] == pytest.approx(la[-1, 0])


@pytest.mark.parametrize("ordered", [True, False])
def test_partial_read_equals_the_full_field(ordered, monkeypatch):
    numcodecs = pytest.importorskip("numcodecs")
    rng = np.random.default_rng(2)
    full = np.cumsum(rng.normal(size=(oc.NLAT, oc.NLON)), axis=1).astype("<f4").round(2)
    full[:, :40] = np.nan
    if ordered:  # with threads, Blosc writes the blocks as they finish
        monkeypatch.setattr(numcodecs.blosc, "use_threads", False)
    buf = bytes(numcodecs.Blosc(cname="lz4", clevel=5, shuffle=1, blocksize=512 * 1024).encode(full))

    class Answer:
        status_code = 206

        def __init__(self, content):
            self.content = content

        def raise_for_status(self):
            pass

    class Session:
        def get(self, url, headers, timeout):
            a, b = headers["Range"][6:].split("-")
            return Answer(buf[int(a):int(b) + 1])

    v, n = oc.read_domain("6h", "x", datetime(2000, 1, 1), Session())
    np.testing.assert_array_equal(v, full[oc.ROW0:oc.ROW1 + 1])
    if ordered:
        assert n < 0.75 * len(buf)


@pytest.mark.parametrize("store,field", [(s, f) for s, d in oc.STORES.items() for f in d["fields"]])
def test_round_trip(store, field):
    f = oc.STORES[store]["fields"][field]
    v = np.random.default_rng(1).uniform(*f["range"], size=(30, 50))
    v[3, 4:9] = np.nan
    codes, clipped = oc.encode(v, f["offset"], f["step"])
    back = oc.decode(oc.unpack(oc.pack(codes), 30, 50), f["offset"], f["step"])
    assert clipped == 0
    assert np.array_equal(np.isnan(back), np.isnan(v))
    assert np.nanmax(np.abs(back - v)) <= f["step"] / 2 + 1e-9


def test_times_cover_whole_days():
    t = oc.times("waves", datetime(1979, 1, 1, 3), datetime(1979, 1, 2, 21))
    assert (len(t), t[0], t[-1]) == (8, datetime(1979, 1, 1), datetime(1979, 1, 2, 18))
    assert [x.hour for x in oc.times("sst", t[0], t[-1])] == [12, 12]


def test_percentiles_against_numpy():
    rng = np.random.default_rng(3)
    x = rng.integers(0, 60, size=(500, 7))
    hist = np.stack([np.bincount(x[:, j], minlength=80) for j in range(7)])
    hist = np.vstack([hist, np.zeros((1, 80), int)])
    got = oc.percentile_codes(hist, [90, 95, 99])
    np.testing.assert_array_equal(got[:, :7], np.percentile(x, [90, 95, 99], axis=0, method="inverted_cdf"))
    assert (got[:, 7] == NODATA).all()
    assert ((x > got[1, :7]).mean(0) <= 0.05).all()


def test_daily_climatology_of_a_seasonal_cycle():
    d = np.arange(366)
    cycle = 20 + 5 * np.cos(2 * np.pi * d / 366)
    count = np.full((366, 2), 30)
    count[59] = 7  # 29 February
    total = cycle[:, None] * count
    total[:, 1], count[:, 1] = 0, 0  # land
    clim = oc.daily_climatology(total, count)
    assert np.isnan(clim[:, 1]).all()
    assert np.abs(clim[:, 0] - cycle).max() < 0.1
    assert oc.day_index(datetime(2001, 3, 1)) == oc.day_index(datetime(2004, 3, 1)) == 60


def test_interpolated_columns_are_recognised():
    x = np.random.default_rng(4).normal(size=(40, 81))
    y = x.copy()
    y[:, 1:-1:2] = 0.5 * (y[:, :-2:2] + y[:, 2::2])
    assert oc.interpolated_share(y) < 1e-6 < 0.5 < oc.interpolated_share(x)


def test_static_field_is_cut_and_packed_like_the_others():
    f = oc.STORES["waves"]["static"]["depth"]
    v = np.tile(np.linspace(5, 999, oc.NLON), (oc.ROW1 - oc.ROW0 + 1, 1))
    d = oc.cut(v, "waves", "depth")
    g = oc.grid_meta("waves")
    codes, clipped = oc.encode(d, f["offset"], f["step"])
    back = oc.decode(oc.unpack(oc.pack(codes), g["rows"], g["cols"]), f["offset"], f["step"])
    assert d.shape == (g["rows"], g["cols"]) and clipped == 0
    assert np.abs(back - d).max() <= 0.5


def test_no_name_is_both_a_field_and_static():
    for s in oc.STORES.values():
        assert not set(s["fields"]) & set(s.get("static", {}))
