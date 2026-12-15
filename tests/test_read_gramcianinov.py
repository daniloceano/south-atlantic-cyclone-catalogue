"""Tests of the Gramcianinov track reader.

The excerpt ``tests/data/ff_cyc_ExSAt_era5_197901_excerpt.csv`` is the first lines
(three complete tracks), unchanged, of ``ERA5/ExSAt/ff_cyc_ExSAt_era5_197901.csv`` from
Gramcianinov, C.B., Campos, R.M., de Camargo, R., Hodges, K.I., Guedes Soares, C.,
Peliz, A. (2020): "Atlantic extratropical cyclone tracks in 41 years of ERA5 and
CFSR/CFSv2 databases", Mendeley Data, V4, doi:10.17632/kwcvfr52hp.4, licensed CC BY 4.0
(https://creativecommons.org/licenses/by/4.0/). See ``tests/data/README.md``.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sacatalogue.masks import normalise_lon
from sacatalogue.read_gramcianinov import read_gramcianinov, read_track_file

EXCERPT = Path(__file__).parent / "data" / "ff_cyc_ExSAt_era5_197901_excerpt.csv"


def text_rows(path):
    """The excerpt parsed by hand, independently of the reader."""
    rows = []
    for line in path.read_text().splitlines():
        tid, t, lon, lat, vor = line.split(",")
        rows.append((int(tid), pd.Timestamp(t), float(lon), float(lat), float(vor)))
    return rows


def test_read_track_file_keeps_values():
    df = read_track_file(EXCERPT)
    rows = text_rows(EXCERPT)
    assert list(df.columns) == ["track_id", "time", "lon_source", "lat", "vor42", "source_file", "source_line"]
    assert len(df) == len(rows)
    assert df["track_id"].dtype == np.int64
    assert df["source_line"].tolist() == list(range(1, len(rows) + 1))
    assert (df["source_file"] == EXCERPT.name).all()
    for (tid, t, lon, lat, vor), (_, r) in zip(rows, df.iterrows()):
        assert (r["track_id"], r["time"], r["lon_source"], r["lat"], r["vor42"]) == (tid, t, lon, lat, vor)


def test_first_line_literal():
    df = read_track_file(EXCERPT)
    first = EXCERPT.read_text().splitlines()[0].split(",")
    assert df.loc[0, "track_id"] == int(first[0])
    assert df.loc[0, "time"] == pd.Timestamp(first[1])
    assert df.loc[0, "lon_source"] == float(first[2])


def test_read_gramcianinov_tidy_table():
    pts, report = read_gramcianinov(None, files=[EXCERPT])
    rows = text_rows(EXCERPT)
    assert report.points_read == len(rows) == len(pts)
    assert report.tracks_read == 3 == pts["track_id"].nunique()
    assert report.dropped == {}
    assert list(pts.columns) == ["track_id", "time", "lon", "lat", "vor42", "lon_source",
                                 "source_file", "source_line"]
    # Longitude: the only change, exact.
    expected = np.where(pts["lon_source"] >= 180.0, pts["lon_source"] - 360.0, pts["lon_source"])
    assert np.array_equal(pts["lon"].to_numpy(), expected)
    assert pts["lon"].between(-180.0, 180.0, inclusive="left").all()
    # Sorted by track and time, identifiers unchanged.
    assert pts.equals(pts.sort_values(["track_id", "time"]).reset_index(drop=True))
    assert set(pts["track_id"]) == {r[0] for r in rows}
    # Hourly time step, as stated by the dataset README.
    steps = pts.groupby("track_id")["time"].diff().dropna().unique()
    assert list(steps) == [pd.Timedelta(hours=1)]


def test_validation_drops_duplicated_times(tmp_path):
    lines = EXCERPT.read_text().splitlines()
    bad = tmp_path / "ff_cyc_ExSAt_era5_197901.csv"
    bad.write_text("\n".join(lines + [lines[0]]) + "\n")   # repeat the first point
    pts, report = read_gramcianinov(None, files=[bad])
    bad_id = int(lines[0].split(",")[0])
    assert bad_id in report.dropped and "duplicated" in report.dropped[bad_id]
    assert bad_id not in set(pts["track_id"])
    assert pts["track_id"].nunique() == 2


def test_validation_drops_id_in_two_files(tmp_path):
    lines = EXCERPT.read_text().splitlines()
    a, b = tmp_path / "a.csv", tmp_path / "b.csv"
    a.write_text("\n".join(lines) + "\n")
    b.write_text(lines[0] + "\n")
    _, report = read_gramcianinov(None, files=[a, b])
    assert "more than one file" in report.dropped[int(lines[0].split(",")[0])]


@pytest.mark.parametrize("lon", [0.0, 179.999999, 180.0, 300.123456, 359.999999, -45.5, -180.0])
def test_normalise_lon_exact_and_idempotent(lon):
    once = float(normalise_lon(lon))
    assert -180.0 <= once < 180.0
    assert float(normalise_lon(once)) == once
    if 180.0 <= lon < 360.0:
        assert once == lon - 360.0
