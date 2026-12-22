import numpy as np
import pandas as pd
import pytest

from sacatalogue import explosive as ex


def track(pressure, lat=-60.0, start="2000-01-01", track_id=1, closed=True):
    n = len(pressure)
    lat = np.broadcast_to(np.asarray(lat, float), n)
    return pd.DataFrame({"track_id": track_id, "time": pd.date_range(start, periods=n, freq="h"), "lon": -40.0,
                         "lat": lat, "mslp": np.asarray(pressure, float),
                         "mslp_lon_source": np.where(closed, 320.0, -999.0),
                         "mslp_lat_source": np.where(closed, lat, -999.0)})


FLAT = np.full((12, 91, 360), 1000.0)
SLOPE = FLAT - np.arange(91)[None, :, None]  # 1 hPa lower for each degree south


def one(points, clim=FLAT):
    return ex.classify(points, clim).iloc[0]


def test_one_bergeron_at_60_south():
    r = one(track(1000 - np.arange(31.0)))
    assert r.explosive and r.rate_relative == pytest.approx(1) and r.rate_classic == pytest.approx(1)
    assert r.window_start == pd.Timestamp("2000-01-01") and r.window_end == pd.Timestamp("2000-01-02")


def test_latitude_adjustment():
    r = one(track(1000 - np.arange(25.0), lat=-30))
    assert r.rate_relative == pytest.approx(np.sin(np.radians(60)) / 0.5)


def test_moving_south_alone_is_not_deepening():
    n = 25
    lat = -np.linspace(48, 72, n)
    r = one(track(1000 + lat, lat=lat), SLOPE)
    assert r.rate_relative == pytest.approx(0, abs=1e-9) and r.rate_classic == pytest.approx(1) and not r.explosive


def test_short_track_has_no_class():
    r = one(track(1000 - 5 * np.arange(24.0)))
    assert pd.isna(r.explosive) and pd.isna(r.rate_relative)


def test_windows_do_not_mix_tracks():
    p = pd.concat([track([1000.0] * 30), track([900.0] * 30, track_id=2, start="2000-01-02 06:00")])
    assert ex.classify(p, FLAT)["rate_relative"].abs().max() == 0


def test_change_of_meaning_is_flagged():
    closed = np.arange(25) > 10
    r = one(track(1000 - np.arange(25.0), closed=closed))
    assert r.pressure_changes_meaning and not r.closed_start and r.closed_end


def test_climatology_interpolation():
    c = SLOPE + np.arange(12)[:, None, None]
    # Middle of February, 45.5 S, across the 359-0 longitude.
    v = ex.climatological_pressure(c, ["2001-02-15 00:00"], [-45.5], [-0.5])
    assert v[0] == pytest.approx(1000 - 45.5 + 1, abs=0.05)


def test_climatology_file():
    c = ex.load_climatology()
    assert c.shape == (12, 91, 360) and np.isfinite(c).all()
    assert c[:, 30].mean() - c[:, 60].mean() > 20  # subtropical highs against the circumpolar trough


def windows(rows):
    return pd.DataFrame(rows, columns=["track_id", "start", "rate_relative", "closed_start", "closed_end"])


def test_final_class_uses_windows_measured_in_one_way():
    t = pd.date_range("2000-01-01", periods=3, freq="6h")
    rates = windows([(1, t[0], 1.4, False, True), (1, t[1], 1.1, True, True),    # another window makes it explosive
                     (2, t[0], 1.1, False, True), (2, t[1], 0.5, True, True),    # not confirmed
                     (3, t[0], 1.6, False, True),                                # confirmed
                     (4, t[0], 0.7, False, True)])                               # below 1, no usable window
    again = pd.DataFrame({"track_id": [1, 2, 3], "start": t[0], "rate_centre": [0.9, 0.95, 1.3]})
    d = ex.final_class(rates, again, [1, 2, 3, 4, 5]).set_index("track_id")
    assert d["explosive"].tolist()[:4] == [True, False, True, False] and pd.isna(d.loc[5, "explosive"])
    assert d.loc[1, "rate"] == 1.1 and d.loc[1, "basis"] == "low" and d.loc[1, "window_start"] == t[1]
    assert d.loc[3, "rate"] == 1.3 and d.loc[3, "basis"] == "centre" and pd.isna(d.loc[4, "rate"])
    with pytest.raises(ValueError):
        ex.final_class(rates, again[:2], [1, 2, 3, 4])
