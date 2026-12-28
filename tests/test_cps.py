"""CPS parameters and labels on idealised fields (no download)."""

import numpy as np
import pytest

from sacatalogue.cps import classify
from sacatalogue.cps import parameters as cps
from sacatalogue.cps import smooth

LAT = np.arange(-22, -38.1, -0.25)
LON = np.arange(-60, 0.1, 0.25)
LAT0, LON0 = -30.0, -30.0


def field(depth, north_south=0.0):
    """Height with a low of depth[p] (m) at the centre and a thickness gradient (m per degree)."""
    la, lo = np.meshgrid(LAT, LON, indexing="ij")
    r = cps.distance_km(LAT0, LON0, la, lo)
    out = []
    for p in cps.LEVELS:
        z = -7000 * np.log(p / 1000) - depth(p) * np.exp(-(r / 200) ** 2)
        out.append(z + north_south * (la - LAT0) * np.log(900 / p) / np.log(900 / 600))
    return np.array(out)


def test_warm_and_cold_core():
    warm = cps.parameters(field(lambda p: 200 * p / 900), LAT, LON, LAT0, LON0, (100.0, 0.0))
    cold = cps.parameters(field(lambda p: 200 * (1 - p / 1000) + 50), LAT, LON, LAT0, LON0, (100.0, 0.0))
    assert warm["VTL"] > 0 and warm["VTU"] > 0
    assert cold["VTL"] < 0 and cold["VTU"] < 0


def test_b_is_positive_for_a_southern_frontal_cyclone():
    # Warm air to the north, cyclone moving east: in the Southern Hemisphere B > 0.
    z = field(lambda p: 0.0, north_south=10.0)
    east = cps.parameters(z, LAT, LON, LAT0, LON0, (100.0, 0.0))["B"]
    west = cps.parameters(z, LAT, LON, LAT0, LON0, (-100.0, 0.0))["B"]
    south = cps.parameters(z, LAT, LON, LAT0, LON0, (0.0, -100.0))["B"]
    # Mean of |y| over a half disc of radius R is 4R / 3 pi: 2 x 212 km x 10 m per 111 km.
    assert east == pytest.approx(38.2, abs=1.5)
    assert west == pytest.approx(-east, abs=0.5)
    assert abs(south) < 1


def test_b_needs_a_motion():
    z = field(lambda p: 100.0)
    for move in (None, (0.0, 0.0)):
        p = cps.parameters(z, LAT, LON, LAT0, LON0, move)
        assert np.isnan(p["B"]) and np.isfinite(p["VTL"])
        assert classify.label(p) is None


def test_antimeridian_and_longitude_convention():
    z = field(lambda p: 200 * p / 900, north_south=10.0)
    a = cps.parameters(z, LAT, LON, LAT0, LON0, (100.0, 20.0))
    b = cps.parameters(z, LAT, (LON - 150) % 360, LAT0, 180.0, (100.0, 20.0))
    assert a == pytest.approx(b)
    assert cps.motion(-30, 179.5, -30, -179.5)[0] == pytest.approx(111 * np.cos(np.radians(30)))


def test_box_must_hold_the_circle():
    with pytest.raises(ValueError):
        cps.parameters(field(lambda p: 1.0), LAT, LON, -23.0, LON0, None)


@pytest.mark.parametrize("b, vtl, vtu, name", [
    (30, -100, -100, "extratropical"), (0, 20, 20, "tropical"), (15, -20, -100, "subtropical"),
    (15, -60, -100, "extratropical"), (-30, 20, -50, "unclassified"), (0, 20, -5, "unclassified")])
def test_label(b, vtl, vtu, name):
    assert classify.label({"B": b, "VTL": vtl, "VTU": vtu}) == name


def test_longest_run():
    h = [0, 12, 24, 36, 48, 72]
    s = "subtropical"
    assert classify.longest_run(h, [None, s, s, s, None, s], s, 12) == 24
    assert classify.longest_run(h, [s] * 6, s, 12) == 48  # the 24 h gap breaks the run
    assert classify.longest_run(h, [None] * 6, s, 12) == 0


def test_running_mean():
    nan = float("nan")
    assert smooth.running_mean([0, 3, 6, 30, 0]) == pytest.approx([1.5, 3, 13, 12, 15])
    assert smooth.running_mean([nan, 3, 6, nan, 0]) == pytest.approx([3, 4.5, 4.5, 3, 0])  # missing B
    assert smooth.running_mean([1, 2, 3, 4, 5], 5) == pytest.approx([2, 2.5, 3, 3.5, 4])
    assert smooth.running_mean([1.0, nan], 1)[0] == 1 and np.isnan(smooth.running_mean([nan, nan])).all()
    with pytest.raises(ValueError):
        smooth.running_mean([1, 2], 2)


def test_box_must_hold_the_circle_in_longitude():
    with pytest.raises(ValueError):
        cps.parameters(field(lambda p: 1.0), LAT, LON, LAT0, -58.0, None)


@pytest.mark.parametrize("in_order", [True, False])  # several compression threads may write them in any order
def test_read_rows_decodes_only_the_blocks_it_needs(in_order):
    numcodecs = pytest.importorskip("numcodecs")
    pytest.importorskip("requests")
    from datetime import datetime

    from sacatalogue.cps import arco

    x = np.random.default_rng(1).normal(5e4, 1e3, (37, arco.NLAT, arco.NLON)).round(1).astype("<f4")
    body = numcodecs.Blosc(cname="lz4", blocksize=512 * 1024).encode(x)
    n = -(-x.nbytes // int(np.frombuffer(body[8:12], "<u4")[0]))  # Blosc may choose another block size
    starts = np.frombuffer(body[16:16 + 4 * n], "<i4")
    edges = np.append(np.sort(starts), len(body))
    blocks = [body[i:edges[np.searchsorted(edges, i) + 1]] for i in starts]
    order = np.arange(n) if in_order else np.random.default_rng(2).permutation(n)
    offsets = np.empty(n, "<i4")
    offsets[order] = 16 + 4 * n + np.cumsum([0] + [len(blocks[k]) for k in order[:-1]])
    body = body[:16] + offsets.tobytes() + b"".join(blocks[k] for k in order)
    assert np.array_equal(np.frombuffer(numcodecs.Blosc().decode(body), "<f4"), x.ravel())  # still a valid file

    class Session:
        sent = 0

        def get(self, url, headers, timeout):
            a, b = map(int, headers["Range"][6:].split("-"))
            Session.sent += b - a + 1

            class Answer:
                status_code = 206
                content = body[a:b + 1]

                def raise_for_status(self):
                    pass
            return Answer()

    z, lat, n = arco.read_rows(datetime(2000, 1, 1, 3), -61.3, -40, Session())
    rows = ((90 - lat) / 0.25).astype(int)
    assert lat[0] >= -40 and lat[-1] <= -61.3 and n == Session.sent < len(body) / 3
    levels = [arco.ALL_LEVELS.index(p) for p in cps.LEVELS]
    assert np.array_equal(z, x[levels][:, rows] / cps.G)


@pytest.mark.parametrize("lat0, lon0", [(-40, 10), (-60, 179.9), (-75, -179), (-86.5, 100)])
def test_cut_holds_the_circle(lat0, lon0):
    from sacatalogue.cps import arco

    lat = 90 - np.arange(400, 721) * 0.25
    lon = np.arange(arco.NLON) * 0.25
    z = np.broadcast_to(np.cos(np.radians(lon)), (len(cps.LEVELS), lat.size, lon.size))
    box, la, lo = arco.cut(z, lat, lat0, lon0, cps.RADIUS_KM)
    assert np.allclose(box[0, 0], np.cos(np.radians(lo)))  # values follow their longitudes
    cps.parameters(box, la, lo, lat0, lon0, (50.0, -20.0))  # raises if the circle is cut


def test_run_stops_when_the_source_is_down(tmp_path, monkeypatch):
    """Failed days in a row stop the run instead of asking for every day left; one failure does not."""
    pd = pytest.importorskip("pandas")
    import argparse
    import importlib.util
    import time
    from concurrent.futures import ThreadPoolExecutor
    from pathlib import Path

    spec = importlib.util.spec_from_file_location("make_cps", Path(__file__).parents[1] / "scripts/cps/make_cps.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    asked = []

    def day(d, path, conns, mb_s):
        asked.append(path.stem)
        time.sleep(0.02)  # so that the days end one after the other, as in a real run
        assert mb_s == 10
        if path.stem == "20000103" or path.stem >= "20000110":
            raise OSError("no answer")
        return {"bytes": 1}

    monkeypatch.setattr(m, "ProcessPoolExecutor", ThreadPoolExecutor)
    monkeypatch.setattr(m, "do_day", day)
    days = [f"{t:%Y%m%d}" for t in pd.date_range("2000-01-01", periods=2000)]
    a = argparse.Namespace(workers=1, conns=1, max_mb_s=10, max_failures=3, log_every=1000)
    recs = m.walk({k: None for k in days}, len(days), tmp_path, a)
    assert len(recs) == 8
    # Failures in a row are counted as the days end; a few more may have started meanwhile.
    assert 12 <= len(asked) < 2000
    assert len((tmp_path / "failed.jsonl").read_text().splitlines()) == 4
