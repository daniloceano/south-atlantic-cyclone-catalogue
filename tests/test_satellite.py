"""Satellite imagery (CM-05): geometry, colour tables, chunk decoding, images, plan.

Tiny synthetic arrays only; nothing is downloaded.
"""

import io
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from PIL import Image

from sacatalogue.satellite import colours, geometry, remote, render

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "satellite"))
import make_satellite_images as msi  # noqa: E402


def test_goes_projection_reference_point():
    # GOES-R Product User Guide worked example (GOES-East, lon0 = -75)
    x, y, vis = geometry.goes_scan_angles(-84.690932, 33.846162, -75.0)
    assert vis
    assert x == pytest.approx(-0.024052, abs=2e-6)
    assert y == pytest.approx(0.095340, abs=2e-6)


def test_goes_sub_satellite_point_and_far_side():
    x, y, vis = geometry.goes_scan_angles(-75.0, 0.0, -75.0)
    assert vis and abs(x) < 1e-12 and abs(y) < 1e-12
    _, _, vis = geometry.goes_scan_angles(105.0, 0.0, -75.0)
    assert not vis


def test_goes_pixel_index_centre():
    grid = {"lon0": -75.0, "x_scale": 5.6e-05, "x_offset": -0.151844, "y_scale": -5.6e-05,
            "y_offset": 0.151844, "nx": 5424, "ny": 5424}
    r, c, ok = geometry.goes_pixel_index(np.array([-75.0, 100.0]), np.array([0.0, 0.0]), grid)
    assert ok.tolist() == [True, False]
    assert abs(r[0] - 2711.5) <= 1 and abs(c[0] - 2711.5) <= 1


def test_view_zenith_limit():
    assert geometry.view_zenith(-75.0, 0.0, -75.0) == pytest.approx(0.0, abs=1e-9)
    assert geometry.view_zenith(-75.0, -60.0, -75.0) == pytest.approx(68.07, abs=0.05)
    grid = {"lon0": -75.0, "x_scale": 5.6e-05, "x_offset": -0.151844, "y_scale": -5.6e-05,
            "y_offset": 0.151844, "nx": 5424, "ny": 5424}
    _, _, ok = geometry.goes_pixel_index(np.array([-75.0, 0.0, 0.0]), np.array([-79.0, -50.0, -10.0]), grid)
    assert ok.tolist() == [False, False, True]   # beyond 87° (on the disk); 84°


def test_crop_grid_centre_north_up_and_wrap():
    lon, lat = geometry.crop_grid(-40.0, -30.0, 4, 30.0)
    assert lat[0, 0] > lat[-1, 0]           # row 0 is north
    assert lon[0, 0] < lon[0, -1]
    assert lon.mean() == pytest.approx(-40.0)
    assert lat.mean() == pytest.approx(-30.0)
    lon, _ = geometry.crop_grid(175.0, -50.0, 6, 30.0)
    assert lon.min() >= -180 and lon.max() < 180
    assert (lon[0] < 0).any() and (lon[0] > 0).any()   # crosses the antimeridian
    box = geometry.crop_box(175.0, -50.0)
    assert box == {"west": 160.0, "east": 190.0, "south": -65.0, "north": -35.0}


def test_regular_grid_index():
    grid = {"lat0": -70.0, "dlat": 0.07, "nlat": 2000, "lon0": -180.0, "dlon": 0.07, "nlon": 5143}
    r, c, ok = geometry.regular_grid_index(np.array([-180.0, 0.0, 179.99, 10.0]),
                                           np.array([-70.0, 0.0, 0.0, -80.0]), grid)
    assert ok.tolist() == [True, True, True, False]
    assert (r[0], c[0]) == (0, 0)
    assert r[1] == 1000 and c[1] == round(180 / 0.07)
    assert c[2] == 0                          # wraps to the first column


@pytest.mark.parametrize("name", ["ir", "wv"])
def test_colour_tables(name):
    stops = colours.PRODUCTS[name]["stops"]
    colours.check_stops(stops)
    lut = colours.build_lut(stops)
    out = colours.apply_lut(np.array([stops[0][0] + 50, stops[-1][0] - 50, np.nan]), lut)
    assert tuple(out[0, :3]) == colours.hex_to_rgb(stops[0][1])     # warm end, clipped
    assert tuple(out[1, :3]) == colours.hex_to_rgb(stops[-1][1])    # cold end, clipped
    assert out[2, 3] == 0 and out[0, 3] == 255


def test_ir_step_at_minus_30():
    lut = colours.build_lut(colours.IR_STOPS)
    out = colours.apply_lut(np.array([-29.9, -30.1]), lut)
    grey, cyan = out[0, :3], out[1, :3]
    assert grey[0] == grey[1] == grey[2]          # greys above -30 °C
    assert not (cyan[0] == cyan[1] == cyan[2])    # colours below


def test_check_stops_refuses_wrong_order():
    with pytest.raises(ValueError):
        colours.check_stops([(-50.0, "#000000"), (10.0, "#ffffff")])


def test_legend_schema():
    leg = colours.legend()
    assert set(leg) == {"products"}
    assert set(leg["products"]) == {"ir", "wv", "tc"}
    for k in ("ir", "wv"):
        p = leg["products"][k]
        assert p["units"] == "°C" and len(p["stops"]) >= 5
        vals = [v for v, _ in p["stops"]]
        assert vals == sorted(vals, reverse=True)
        assert all(isinstance(c, str) and len(c) == 7 and c[0] == "#" for _, c in p["stops"])
    assert leg["products"]["tc"]["units"] is None and "stops" not in leg["products"]["tc"]


def test_true_colour():
    c = np.array([[0.0, 1.0, np.nan]])
    out = colours.true_colour(c, c, c)
    assert out.shape == (1, 3, 4)
    assert tuple(out[0, 0, :3]) == (0, 0, 0)
    assert tuple(out[0, 1, :3]) == (255, 255, 255)
    assert out[0, 2, 3] == 0


@pytest.mark.parametrize("shuffle", [False, True])
def test_decode_chunk(shuffle):
    a = (np.arange(12, dtype="<i2") * 300 - 1000).reshape(3, 4)
    raw = a.tobytes()
    filters = [remote.H5_FILTER_DEFLATE]
    if shuffle:
        raw = np.frombuffer(raw, np.uint8).reshape(-1, 2).T.tobytes()
        filters = [remote.H5_FILTER_SHUFFLE, remote.H5_FILTER_DEFLATE]
    out = remote.decode_chunk(zlib.compress(raw), (3, 4), np.dtype("<i2"), filters)
    np.testing.assert_array_equal(out, a)


def test_coalesce_ranges():
    spans = [(100, 10), (0, 50), (50, 50), (200, 5)]
    merged = remote.coalesce(spans)
    assert [(a, b) for a, b, _ in merged] == [(0, 110), (200, 205)]
    assert sorted(merged[0][2]) == [0, 1, 2]


def test_read_chunks_places_and_scales(monkeypatch):
    full = np.arange(16, dtype="<i2").reshape(4, 4)
    full[0, 0] = -1  # fill
    blobs, chunks, pos = [], {}, 0
    for r in (0, 2):
        for c in (0, 2):
            b = zlib.compress(full[r:r + 2, c:c + 2].tobytes())
            chunks[(r, c)] = (pos, len(b))
            blobs.append(b)
            pos += len(b)
    data = b"".join(blobs)

    class Fake:
        def ranges(self, url, spans):
            return [data[o:o + s] for o, s in spans]

    var = {"shape": (4, 4), "chunk_shape": (2, 2), "dtype": np.dtype("<i2"),
           "filters": [remote.H5_FILTER_DEFLATE], "chunks": chunks, "scale": 0.5, "offset": 100.0,
           "fill": -1}
    out = remote.read_chunks(Fake(), "u", var, wanted=[(0, 0), (2, 2)])
    assert np.isnan(out[0, 0]) and out[1, 1] == 100 + 0.5 * 5
    assert out[3, 3] == 100 + 0.5 * 15
    assert np.isnan(out[0, 2])   # chunk not read


def test_make_image_size_and_transparency():
    v = np.full((64, 64), -50.0)
    v[:, :16] = np.nan
    rgba = colours.apply_lut(v, colours.build_lut(colours.IR_STOPS))
    rings = [np.array([[-45.0, -35.0], [-35.0, -35.0], [-35.0, -25.0], [-45.0, -35.0]])]
    data = render.make_image(rgba, geometry.crop_box(-40, -30), rings)
    img = Image.open(io.BytesIO(data))
    assert img.format == "WEBP" and img.size == (32, 32)
    a = np.asarray(img.convert("RGBA"))[..., 3]
    assert a[:, 0].max() < 255 and a[:, -1].min() == 255


def test_plan_sources_and_products():
    times = pd.to_datetime(["1979-06-01 00:00", "1995-06-01 12:00", "1995-06-01 13:00",
                            "2017-12-31 12:00", "2018-01-01 00:00", "2019-06-01 12:00"])
    pts = pd.DataFrame({"track_id": [19790001, 19950001, 19950001, 20170001, 20170001, 20190001],
                        "time": times, "lon": -40.0, "lat": -30.0})
    cyc = pd.DataFrame({"track_id": [19790001, 19950001, 20170001, 20190001],
                        "genesis_time": pd.to_datetime(["1979-06-01", "1995-06-01", "2017-12-30", "2019-06-01"])})
    plan = msi.build_plan(pts, cyc)
    assert 19790001 not in set(plan.track_id)                       # 1979: none
    assert len(plan[plan.track_id == 19950001]) == 1                 # 13 UTC dropped
    assert set(plan[plan.track_id == 20170001].source) == {"gridsat_b1"}   # by genesis year
    assert set(plan[plan.track_id == 20190001].source) == {"goes16"}
    assert msi.products_for("goes16", 12) == ["ir", "wv", "tc"]
    assert msi.products_for("goes16", 0) == ["ir", "wv"]
    assert msi.products_for("gridsat_b1", 12) == ["ir", "wv"]
    jobs = msi.jobs_from_plan(plan)
    assert jobs[0]["source"] == "goes16"
    grid_times = [j["time"] for j in jobs if j["source"] == "gridsat_b1"]
    assert grid_times == sorted(grid_times, reverse=True)
