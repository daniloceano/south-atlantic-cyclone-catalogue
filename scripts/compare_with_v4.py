#!/usr/bin/env python3
"""Compare the updated Gramcianinov database (received 2026-12-16) with Mendeley Data V4.

Reads both versions of the ERA5 ``ExSAt`` tracks with ``sacatalogue.read_gramcianinov``
and reports, without changing either: file layout and format, period, number of tracks
and points, identifiers in common, whether tracks with the same identifier are
identical, and whether tracks are identical regardless of identifier (same timestamps,
same source longitude and latitude, same T42 vorticity, compared exactly). It also
checks the month-wrap repair of the updated files against V4: a repaired track is
confirmed when V4 holds the same track with the repaired dates.

The update is read as the catalogue reads it: month-wrap repair, then the per-file time
offsets of ``--time-offsets`` (default ``config/time_offsets_update_2026-12-16.yaml``;
``none`` = no offset correction). The correction is checked here: every shifted track
must be identical (times included) to a V4 track with the corrected dates, and to none
with the dates before the correction. Tracks still equal to V4 at other times are listed.

Output: ``compare_v4.json`` in ``--out`` (rendered by ``make_build_report.py``, § 6).

Usage (on Swell):
  python scripts/compare_with_v4.py --v4 data/raw/gramcianinov_v4 \\
      --update data/raw/gramcianinov_update_2026-12-16 \\
      --v4-build data/processed/v4/build_log.json --update-build data/processed/build_log.json \\
      --out data/processed
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.read_gramcianinov import FORMATS, read_gramcianinov, track_files  # noqa: E402


def digests(points: pd.DataFrame, time_col: str = "time", with_vor: bool = True) -> pd.Series:
    """One digest per track of (times, source lon, lat[, vor42]), exact bytes."""
    points = points.sort_values(["track_id", time_col], kind="stable")
    out = {}
    cols = [time_col, "lon_source", "lat"] + (["vor42"] if with_vor else [])
    for tid, g in points.groupby("track_id", sort=False):
        h = hashlib.sha1()
        for c in cols:
            h.update(np.ascontiguousarray(g[c].to_numpy()).tobytes())
        out[int(tid)] = h.hexdigest()
    return pd.Series(out, name="digest")


def layout(raw: Path, fmt: str) -> dict:
    files = track_files(raw, "ERA5", "ExSAt", fmt)
    first = files[0].read_text().splitlines()[0]
    others = sorted(p.relative_to(raw).as_posix() for p in raw.rglob("*")
                    if p.is_file() and p not in files)
    return {"folder": FORMATS[fmt].folder_of(raw, "ERA5", "ExSAt").relative_to(raw).as_posix(),
            "files": len(files), "first_file": files[0].name, "last_file": files[-1].name,
            "columns": len(first.split(",")), "first_line": first,
            "readme": [o for o in others if "readme" in o.lower()],
            "other_files": len(others)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--v4", default=str(data_root() / "raw" / "gramcianinov_v4"))
    ap.add_argument("--update", default=str(data_root() / "raw" / "gramcianinov_update_2026-12-16"))
    ap.add_argument("--v4-build", default=str(data_root() / "processed" / "v4" / "build_log.json"))
    ap.add_argument("--update-build", default=str(data_root() / "processed" / "build_log.json"))
    ap.add_argument("--time-offsets", default=str(ROOT / "config" / "time_offsets_update_2026-12-16.yaml"))
    ap.add_argument("--out", default=str(data_root() / "processed"))
    args = ap.parse_args()
    v4_raw, up_raw = Path(args.v4), Path(args.update)
    offsets = None if args.time_offsets in ("none", "") else args.time_offsets

    v4, v4_rep = read_gramcianinov(v4_raw, fmt="v4")
    up, up_rep = read_gramcianinov(up_raw, fmt="update", time_offsets=offsets)

    def span(p):
        g = p.groupby("track_id")["time"].min().dt.year
        return {"time_range": [str(p["time"].min()), str(p["time"].max())],
                "genesis_years": [int(g.min()), int(g.max())],
                "tracks": int(p["track_id"].nunique()), "points": int(len(p)),
                "per_year": {int(k): int(v) for k, v in g.value_counts().sort_index().items()}}

    ids_v4, ids_up = set(v4["track_id"].unique()), set(up["track_id"].unique())
    common = ids_v4 & ids_up

    d_v4 = digests(v4)
    d_up = digests(up)                                  # repaired dates
    d_up_written = digests(up.assign(time=up["time_source"]))  # dates as written
    same_id_identical = int((d_v4.loc[sorted(common)] == d_up.loc[sorted(common)]).sum())

    # Same identifier, not identical: how do they differ?
    diff_kinds = {}
    v4_by = dict(tuple(v4.groupby("track_id")))
    up_by = dict(tuple(up.groupby("track_id")))
    for tid in sorted(common):
        if d_v4[tid] == d_up[tid]:
            continue
        a, b = v4_by[tid].sort_values("time"), up_by[tid].sort_values("time")
        if len(a) == len(b) and (a["time"].to_numpy() == b["time"].to_numpy()).all():
            kind = "same times, different values"
        elif a["time"].iloc[0] == b["time"].iloc[0]:
            kind = "same start, different length or times"
        else:
            kind = "different start time (another cyclone under the same id)"
        diff_kinds[kind] = diff_kinds.get(kind, 0) + 1

    # Identical tracks regardless of identifier.
    v4_digest_set = set(d_v4.to_numpy())
    twin = d_up.isin(v4_digest_set)
    twin_written = d_up_written.isin(v4_digest_set)
    v4_by_digest = pd.Series(d_v4.index, index=d_v4.to_numpy())
    v4_by_digest = v4_by_digest[~v4_by_digest.index.duplicated(keep=False)]
    twin_ids = d_up[twin].map(v4_by_digest)
    twin_same_id = int((twin_ids.dropna().astype("int64") == twin_ids.dropna().index).sum())

    # Position-only twins (vor42 ignored), to separate "same track, other vorticity".
    d_v4_pos, d_up_pos = digests(v4, with_vor=False), digests(up, with_vor=False)
    pos_twin = d_up_pos.isin(set(d_v4_pos.to_numpy()))

    # Same values in the same order, but at shifted times: pair the tracks on
    # (lon_source, lat, vor42) only and measure the time offset V4 - update.
    def value_digests(p):
        p = p.sort_values(["track_id", "time"], kind="stable")
        out = {}
        for tid, g in p.groupby("track_id", sort=False):
            h = hashlib.sha1()
            for c in ("lon_source", "lat", "vor42"):
                h.update(np.ascontiguousarray(g[c].to_numpy()).tobytes())
            out[int(tid)] = (h.hexdigest(), g["time"].iloc[0], g["source_file"].iloc[0])
        return out
    vv, uv = value_digests(v4), value_digests(up)
    v4_first = {}
    for tid, (h, t0, _f) in vv.items():
        v4_first.setdefault(h, []).append(t0)
    shift_rows = []
    for tid, (h, t0, f) in uv.items():
        if twin.get(tid, False) or h not in v4_first or len(v4_first[h]) != 1:
            continue
        shift_rows.append({"track_id": tid, "file": f,
                           "shift_h": (v4_first[h][0] - t0) / pd.Timedelta(hours=1)})
    sh = pd.DataFrame(shift_rows, columns=["track_id", "file", "shift_h"])
    per_file = sh.groupby("file")["shift_h"].agg(lambda s: ",".join(f"{v:+g}" for v in sorted(s.unique())))
    files_n = up.groupby("source_file")["track_id"].nunique()
    shifted_files = sorted(per_file.index)
    time_shift = {
        "update_tracks_same_values_other_times": int(len(sh)),
        "shift_hours_v4_minus_update": {f"{k:+g}": int(v) for k, v in sh["shift_h"].value_counts().sort_index().items()},
        "files_with_shifted_tracks": len(shifted_files),
        "per_file": {f: {"shift_h": per_file[f], "shifted_tracks": int((sh["file"] == f).sum()),
                         "tracks_in_file": int(files_n[f]),
                         "tracks_identical_to_v4": int(twin.loc[up.loc[up["source_file"] == f, "track_id"].unique()].sum())}
                     for f in shifted_files},
        "per_year": {int(k): int(v) for k, v in (sh["track_id"] // 10000).value_counts().sort_index().items()},
    }

    # Per-file time-offset correction checked against V4.
    shifted_ids = pd.Index(sorted(up.loc[up["time_shifted"], "track_id"].unique()))
    before = up.assign(time=up["time"] - pd.to_timedelta(up["time_offset_hours"], unit="h"))
    d_up_before = digests(before)
    tid_v4 = d_up.loc[shifted_ids].map(v4_by_digest)
    off_of = up.groupby("track_id")["time_offset_hours"].first()
    shifted_files = up.loc[up["time_shifted"]].groupby("source_file")
    offset_correction = {
        "offsets_file": offsets,
        "files": int(up.loc[up["time_shifted"], "source_file"].nunique()),
        "tracks": len(shifted_ids), "points": int(up["time_shifted"].sum()),
        "identical_to_v4_with_corrected_dates": int(twin.loc[shifted_ids].sum()),
        "with_unique_v4_partner": int(tid_v4.notna().sum()),
        "identical_to_v4_before_correction": int(d_up_before.loc[shifted_ids].isin(v4_digest_set).sum()),
        "files_all_tracks_identical": int(sum(
            bool(twin.loc[g["track_id"].unique()].all()) for _, g in shifted_files)),
        "offset_hours_tracks": {str(k): int(v) for k, v in
                                off_of.loc[shifted_ids].value_counts().sort_index().items()},
        "per_file": {f: {"offset_h": int(g["time_offset_hours"].iloc[0]),
                         "tracks": int(g["track_id"].nunique()),
                         "identical_to_v4": int(twin.loc[g["track_id"].unique()].sum())}
                     for f, g in shifted_files},
    }

    rep_ids = set(up.loc[up["time_repaired"], "track_id"].unique())
    rep = pd.Index(sorted(rep_ids))
    last_v4 = v4["time"].max()
    rep_in_v4_period = [t for t in rep if up_by[t]["time"].max() <= last_v4]
    rep_v4 = pd.Index(sorted(rep_in_v4_period))
    month_wrap = {
        "repaired_tracks": len(rep),
        "repaired_tracks_ending_within_v4_period": len(rep_v4),
        "with_identical_v4_track_using_repaired_dates": int(twin.loc[rep_v4].sum()),
        "with_identical_v4_track_positions_only_repaired_dates": int(pos_twin.loc[rep_v4].sum()),
        "with_identical_v4_track_using_dates_as_written": int(twin_written.loc[rep_v4].sum()),
        "not_repaired_tracks_with_identical_v4_track": int(twin.drop(rep).sum()),
    }

    # Catalogue (selection) counts of both builds, if available.
    builds = {}
    for name, path in (("v4", args.v4_build), ("update", args.update_build)):
        p = Path(path)
        if p.exists():
            c = json.loads(p.read_text())["counts"]
            builds[name] = {"tracks_read": c["tracks_read"], "selected_tracks": c["selected_tracks"],
                            "by_criterion": c["by_criterion"], "genesis_region": c["genesis_region"],
                            "years_selected": c["years_selected"]}

    up_years = {int(k): int(v) for k, v in up.groupby("track_id")["time"].min().dt.year.value_counts().items()}
    only_up = pd.Series(sorted(ids_up - ids_v4))
    only_v4 = pd.Series(sorted(ids_v4 - ids_up))
    res = {
        "v4": {"raw": str(v4_raw.resolve()), "layout": layout(v4_raw, "v4"), **span(v4),
               "dropped_by_reader": len(v4_rep.dropped)},
        "update": {"raw": str(up_raw.resolve()), "layout": layout(up_raw, "update"), **span(up),
                   "dropped_by_reader": len(up_rep.dropped), "month_wrap_repair": up_rep.repaired},
        "ids": {"common": len(common), "only_v4": len(ids_v4 - ids_up), "only_update": len(ids_up - ids_v4),
                "only_v4_per_year": {int(k): int(v) for k, v in (only_v4 // 10000).value_counts().sort_index().items()},
                "only_update_per_year": {int(k): int(v) for k, v in (only_up // 10000).value_counts().sort_index().items()}},
        "same_id": {"identical": same_id_identical, "not_identical": len(common) - same_id_identical,
                    "how_they_differ": diff_kinds},
        "content": {"update_tracks_with_identical_v4_track": int(twin.sum()),
                    "of_which_same_id": twin_same_id,
                    "update_tracks_with_same_positions_in_v4_ignoring_vor42": int(pos_twin.sum()),
                    "update_tracks_without_identical_v4_track": int((~twin).sum()),
                    "of_which_genesis_after_v4_end": int(sum(
                        up_by[t]["time"].min() > last_v4 for t in d_up.index[~twin])),
                    "v4_tracks_without_identical_update_track": int((~d_v4.isin(set(d_up.to_numpy()))).sum())},
        "month_wrap": month_wrap,
        "time_shift": time_shift,
        "time_offset_correction": offset_correction,
        "builds": builds,
        "update_per_year": dict(sorted(up_years.items())),
    }
    out = Path(args.out)
    (out / "compare_v4.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    print(json.dumps({k: res[k] for k in ("ids", "same_id", "content", "month_wrap")}, indent=1))
    print(json.dumps({k: v for k, v in time_shift.items() if k != "per_file"}, indent=1))
    print(json.dumps({k: v for k, v in offset_correction.items() if k != "per_file"}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
