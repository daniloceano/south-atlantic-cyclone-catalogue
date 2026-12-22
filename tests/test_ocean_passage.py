"""Passage of a cyclone (CM-14): which wind and which waves are the cyclone's. Synthetic fields."""

from datetime import datetime, timedelta

import numpy as np

from sacatalogue.era5 import passage as ps
from sacatalogue.era5.encoding import NODATA

LAT, LON = np.meshgrid(np.arange(0.0, -61, -1), np.arange(-60.0, 21), indexing="ij")
T0 = datetime(2000, 1, 1)
H6 = timedelta(hours=6)


def at(out, lat, lon):
    k = np.flatnonzero(out["cell"] == int(-lat) * LAT.shape[1] + int(lon + 60))
    return int(k[0]) if len(k) else None


def run(store, track, others, fields, p95=100, limits=(150,)):
    return ps.passage(store, track, others, lambda f, t: fields(f, t), np.full(LAT.shape, p95, "int16"),
                      LAT, LON, list(limits))


def test_displace_and_distance():
    la, lo = ps.displace(0.0, 0.0, 90.0, ps.EARTH_KM * np.pi / 2)
    assert np.allclose([la, lo], [0, 90])
    la, lo = ps.displace(-30.0, -40.0, 200.0, 700.0)
    assert np.isclose(ps.distance_km(la, lo, (-30.0, -40.0)), 700)


def test_wind_inside_the_circle_and_nearest_centre():
    track = {T0: (-30.0, -30.0), T0 + H6: (-30.0, -30.0)}
    wind = {T0: 120, T0 + H6: 160}
    out = run("wind025", track, {T0: [(-30.0, -24.0)]}, lambda f, t: np.full(LAT.shape, wind[t], "int16"))
    assert ps.distance_km(LAT.ravel()[out["cell"]], LON.ravel()[out["cell"]], (-30, -30)).max() <= 1000
    mine, shared = at(out, -30, -32), at(out, -30, -25)
    assert (out["max"][mine], out["steps"][mine], out["steps_p95"][mine], out["steps_limits"][0, mine]) == (160, 2, 2, 1)
    assert out["steps"][shared] == 1  # nearer to the other cyclone at the first time
    assert at(out, -30, -15) is None


def test_beyond_is_strict_and_no_data_is_skipped():
    v = np.full(LAT.shape, 100, "int16")
    v[30, 30], v[30, 31] = 101, NODATA
    out = run("wind025", {T0: (-30.0, -30.0)}, {}, lambda f, t: v)
    assert out["steps_p95"].sum() == 1 and out["steps_p95"][at(out, -30, -30)] == 1
    assert at(out, -30, -29) is None


def test_missing_time_is_skipped():
    out = run("wind025", {T0: (-30.0, -30.0)}, {}, lambda f, t: None)
    assert len(out["cell"]) == 0 and out["steps_limits"].shape == (1, 0)


def test_waves_are_traced_back_to_the_cyclone():
    """One cyclone time at 50° S 20° W; high waves far to the north 48 h later."""
    period, hours = 14.0, 48
    km = ps.GROUP_KMH * period * hours
    assert km > 1800  # out of reach of the 1000 km circle by itself

    def fields(comes_from):
        def read(f, t):
            if f == "hs":
                return np.where((t == T0 + timedelta(hours=hours)) & (LAT == -31) & (LON == -20), 200, 50).astype("int16")
            return np.full(LAT.shape, period if f == "tp" else comes_from)
        return read

    track = {T0: (-50.0, -20.0)}
    out = run("waves", track, {}, fields(180.0))
    assert out["cell"].tolist() == [31 * LAT.shape[1] + 40]
    assert (out["max"][0], out["steps"][0], out["steps_limits"][0, 0]) == (200, 1, 1)
    assert len(run("waves", track, {}, fields(0.0))["cell"]) == 0  # from the north: not this cyclone
    back = float(ps.displace(-31.0, -20.0, 180.0, km)[0])
    assert len(run("waves", track, {T0: [(back, -20.0)]}, fields(180.0))["cell"]) == 0  # another one was nearer


def test_waves_after_72_hours_are_left_out():
    t = ps.times_needed("waves", {T0: (0, 0), T0 + H6: (0, 0)})
    assert (t[0], t[-1]) == (T0, T0 + H6 + timedelta(hours=72))
