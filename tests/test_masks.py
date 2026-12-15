import numpy as np
import pandas as pd
import pytest

from sacatalogue.masks import normalise_lon
from sacatalogue.select import select_tracks


def test_normalise_lon():
    assert np.allclose(normalise_lon([315.0, 0.0, 180.0, -45.0, 20.0]), [-45.0, 0.0, -180.0, -45.0, 20.0])


@pytest.mark.parametrize("lon,lat,expected", [
    (-45.0, -25.0, True),     # off Santos, Brazil
    (315.0, -25.0, True),     # same point, 0..360 convention
    (-10.0, -30.0, True),     # mid basin
    (-30.0, -2.0, True),      # near the Equator
    (-30.0, 1.0, False),      # north of the Equator
    (-30.0, -62.0, False),    # south of 60 S
    (25.0, -40.0, False),     # east of 20 E
    (-75.0, -30.0, False),    # Pacific, off Chile
    (-47.0, -23.0, False),    # over land (Sao Paulo state)
    (-68.5, -57.5, False),    # Drake Passage west of Cape Horn
    (-68.0, -59.0, False),    # Drake Passage, south of Cape Horn latitude
    (-67.5, -46.0, True),     # Golfo San Jorge, west of the Cape Horn meridian
    (-68.9, -50.5, True),     # Argentine shelf off Santa Cruz
])
def test_in_south_atlantic(masks, lon, lat, expected):
    assert bool(masks.in_south_atlantic(lon, lat)[0]) is expected


@pytest.mark.parametrize("lon,lat,expected", [
    (-47.0, -23.0, True),     # Sao Paulo state
    (-60.0, -30.0, True),     # Argentina
    (-70.0, -33.0, True),     # Chile
    (-45.0, -25.0, False),    # ocean
    (20.0, -30.0, False),     # South Africa
])
def test_on_continent(masks, lon, lat, expected):
    assert bool(masks.on_continent(lon, lat)[0]) is expected


def test_select_tracks(masks):
    pts = pd.DataFrame({
        "track_id": [1, 1, 2, 2, 3, 3],
        "time": pd.to_datetime(["2000-01-01T00", "2000-01-01T06"] * 3),
        "lon": [-60.0, -62.0,     # 1: genesis over land, stays over land
                -45.0, -40.0,     # 2: ocean, South Atlantic
                -80.0, -85.0],    # 3: Pacific only
        "lat": [-30.0, -31.0, -25.0, -26.0, -30.0, -31.0],
    })
    s = select_tracks(pts, masks).set_index("track_id")
    assert s.loc[1, "genesis_on_continent"] and not s.loc[1, "touches_south_atlantic"] and s.loc[1, "selected"]
    assert not s.loc[2, "genesis_on_continent"] and s.loc[2, "touches_south_atlantic"] and s.loc[2, "selected"]
    assert not s.loc[3, "selected"]
    assert s.loc[2, "n_points_south_atlantic"] == 2
