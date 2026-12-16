"""Tests of the per-file time-offset correction of the updated database.

Excerpts (``tests/data/README.md``): update track 20010336 of
``ff_cyc_ExSAt_era5_200105_mslp_10spd.csv``, a file listed in
``config/time_offsets_update_2026-12-16.yaml`` (+2 h), and its V4 partner 20010276 of
``ERA5/ExSAt/ff_cyc_ExSAt_era5_200105.csv`` (same positions and T42 vorticity, 2 h later).
The 1979-02 excerpt comes from a file that is not listed.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from sacatalogue.read_gramcianinov import load_time_offsets, read_gramcianinov, read_track_file

ROOT = Path(__file__).resolve().parents[1]
DATA = Path(__file__).parent / "data"
OFFSETS = ROOT / "config" / "time_offsets_update_2026-12-16.yaml"
LISTED = DATA / "ff_cyc_ExSAt_era5_200105_mslp_10spd_excerpt.csv"
LISTED_SOURCE = "ff_cyc_ExSAt_era5_200105_mslp_10spd.csv"
V4_PARTNER = DATA / "ff_cyc_ExSAt_era5_200105_v4_excerpt.csv"
UNLISTED = DATA / "ff_cyc_ExSAt_era5_197902_mslp_10spd_excerpt.csv"


@pytest.fixture(scope="module")
def offsets():
    """The real offsets table, with the excerpt standing for its source file."""
    table = load_time_offsets(OFFSETS)
    return {LISTED.name: table[LISTED_SOURCE], **table}


def test_offsets_file():
    table = load_time_offsets(OFFSETS)
    assert table, "no file listed"
    assert all(isinstance(h, int) and h != 0 for h in table.values())
    assert all(name.endswith("_mslp_10spd.csv") for name in table)
    assert table[LISTED_SOURCE] == 2
    assert "ff_cyc_ExSAt_era5_197902_mslp_10spd.csv" not in table


def test_listed_file_is_shifted_and_equals_v4(offsets):
    pts, report = read_gramcianinov(None, files=[LISTED], fmt="update", time_offsets=offsets)
    raw, _ = read_gramcianinov(None, files=[LISTED], fmt="update", time_offsets=None)
    assert report.dropped == {}
    assert pts["time_shifted"].all() and (pts["time_offset_hours"] == 2).all()
    assert report.shifted["tracks"] == 1 and report.shifted["points"] == len(pts)
    # time_source is the date as written; time is 2 h later; nothing else changes.
    written = read_track_file(LISTED, fmt="update").sort_values("time")
    assert np.array_equal(pts["time_source"].to_numpy(), written["time"].to_numpy())
    assert (pts["time"] == pts["time_source"] + pd.Timedelta(hours=2)).all()
    assert (raw["time"] == raw["time_source"]).all() and not raw["time_shifted"].any()
    for c in ("track_id", "lon", "lat", "vor42", "lon_source", "frame", "wind10", "mslp"):
        assert pts[c].equals(raw[c]), c
    # After the correction the track equals its V4 partner, times included.
    v4 = read_track_file(V4_PARTNER, fmt="v4").sort_values("time").reset_index(drop=True)
    assert np.array_equal(pts["time"].to_numpy(), v4["time"].to_numpy())
    for c in ("lon_source", "lat", "vor42"):
        assert np.array_equal(pts[c].to_numpy(), v4[c].to_numpy()), c


def test_unlisted_file_is_untouched(offsets):
    pts, report = read_gramcianinov(None, files=[UNLISTED], fmt="update", time_offsets=offsets)
    ref, _ = read_gramcianinov(None, files=[UNLISTED], fmt="update", time_offsets=None)
    assert not pts["time_shifted"].any() and (pts["time_offset_hours"] == 0).all()
    assert report.shifted["tracks"] == 0
    assert pts["time"].equals(ref["time"])
    # Month-wrap repair unchanged by the offset step.
    assert pts["time_repaired"].equals(ref["time_repaired"])


def test_both_files_together(offsets):
    pts, report = read_gramcianinov(None, files=[LISTED, UNLISTED], fmt="update", time_offsets=offsets)
    assert set(pts.loc[pts["time_shifted"], "source_file"]) == {LISTED.name}
    assert report.shifted["files"] == 1


def test_offsets_rejected_for_v4():
    with pytest.raises(ValueError):
        read_gramcianinov(None, files=[V4_PARTNER], fmt="v4", time_offsets={V4_PARTNER.name: 2})
