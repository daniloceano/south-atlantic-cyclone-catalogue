"""Tests of the reader on the updated Gramcianinov database (format ``update``).

The excerpt ``tests/data/ff_cyc_ExSAt_era5_197902_mslp_10spd_excerpt.csv`` is lines
3229–3418 (tracks 19790109, 19790110 and 19790112, complete), unchanged, of
``ExSAt/ff_cyc_ExSAt_era5_197902_mslp_10spd.csv`` of the updated ERA5 track database of
C. B. Gramcianinov (unpublished; sent by the author to D. Couto de Souza, received
2026-12-16; to be published on Zenodo). See ``tests/data/README.md``.

Tracks 19790110 and 19790112 continue into March 1979 and show the month wrap: their
time-step number (column 2) restarts at 1 and the date written jumps back to
1979-02-01 00 UTC.
"""

from pathlib import Path

import numpy as np
import pandas as pd

from sacatalogue.read_gramcianinov import (UPDATE_COLUMNS, file_month_start, read_gramcianinov,
                                           read_track_file, track_files)

EXCERPT = Path(__file__).parent / "data" / "ff_cyc_ExSAt_era5_197902_mslp_10spd_excerpt.csv"


def text_rows(path):
    """The excerpt parsed by hand, independently of the reader."""
    return [line.split(",") for line in path.read_text().splitlines()]


def test_read_track_file_keeps_values():
    df = read_track_file(EXCERPT, fmt="update")
    rows = text_rows(EXCERPT)
    assert list(df.columns) == UPDATE_COLUMNS + ["source_file", "source_line"]
    assert len(df) == len(rows) == 190
    for f, (_, r) in zip(rows, df.iterrows()):
        assert int(f[0]) == r["track_id"] and int(f[1]) == r["frame"]
        assert pd.Timestamp(f[2]) == r["time"]
        for v, c in zip(f[3:], UPDATE_COLUMNS[3:]):
            assert float(v) == r[c]


def test_month_wrap_repair():
    pts, report = read_gramcianinov(None, files=[EXCERPT], fmt="update")
    rows = text_rows(EXCERPT)
    assert report.dropped == {}
    assert report.repaired == {"tracks": 2, "points": int(sum(1 for _ in pts.itertuples() if _.time_repaired)),
                               "files": 1}
    assert set(pts.loc[pts["time_repaired"], "track_id"]) == {19790110, 19790112}
    # Every step is exactly 1 h after the repair.
    steps = pts.groupby("track_id")["time"].diff().dropna().unique()
    assert list(steps) == [pd.Timedelta(hours=1)]
    # time_source is the date as written, for every point.
    by_line = pts.set_index("source_line")
    for n, f in enumerate(rows, start=1):
        assert by_line.loc[n, "time_source"] == pd.Timestamp(f[2])
    # Repaired points are exactly one month later than written; others unchanged.
    rep = pts[pts["time_repaired"]]
    assert (rep["time"] == rep["time_source"] + pd.DateOffset(months=1)).all()
    assert (rep["time"] >= pd.Timestamp("1979-03-01")).all()
    keep = pts[~pts["time_repaired"]]
    assert (keep["time"] == keep["time_source"]).all()
    # Track 19790110 crosses from 1979-02-28 23 UTC to 1979-03-01 00 UTC.
    t = pts[pts["track_id"] == 19790110].set_index("time")
    assert {"1979-02-28 23:00", "1979-03-01 00:00"} <= {f"{x:%Y-%m-%d %H:%M}" for x in t.index}


def test_update_columns_and_lon():
    pts, _ = read_gramcianinov(None, files=[EXCERPT], fmt="update")
    assert list(pts.columns[:6]) == ["track_id", "time", "lon", "lat", "vor42", "lon_source"]
    expected = np.where(pts["lon_source"] >= 180.0, pts["lon_source"] - 360.0, pts["lon_source"])
    assert np.array_equal(pts["lon"].to_numpy(), expected)
    # Added fields are stored as in the source, sentinel included.
    assert (pts["mslp_lon_source"] == -999.0).any()
    assert pts.equals(pts.sort_values(["track_id", "time"]).reset_index(drop=True))


def test_not_hourly_after_repair_is_dropped(tmp_path):
    lines = EXCERPT.read_text().splitlines()
    # Remove one point from the middle of track 19790109: a 2 h step.
    f = tmp_path / "ff_cyc_ExSAt_era5_197902_mslp_10spd.csv"
    f.write_text("\n".join(lines[:10] + lines[11:]) + "\n")
    pts, report = read_gramcianinov(None, files=[f], fmt="update")
    assert 19790109 in report.dropped and "1 h" in report.dropped[19790109]
    assert 19790109 not in set(pts["track_id"])


def test_track_files_update_layout(tmp_path):
    folder = tmp_path / "ExSAt"
    folder.mkdir()
    for name in ["ff_cyc_ExSAt_era5_197902_mslp_10spd.csv", "ff_cyc_ExSAt_era5_197901_mslp_10spd.csv",
                 "ff_cyc_ExSAt_cfsr_197901_mslp_10spd.csv", "notes.csv"]:
        (folder / name).write_text("")
    files = track_files(tmp_path, "ERA5", "ExSAt", fmt="update")
    assert [p.name for p in files] == ["ff_cyc_ExSAt_era5_197901_mslp_10spd.csv",
                                       "ff_cyc_ExSAt_era5_197902_mslp_10spd.csv"]
    assert file_month_start(files[1].name) == pd.Timestamp("1979-02-01")
