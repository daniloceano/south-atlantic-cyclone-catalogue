#!/usr/bin/env python3
"""Link the old monitor catalogue's tracks to the new catalogue, on exact matches only.

An old ``track_id`` is linked to a new one only if
  1. both tracks have exactly the same set of timestamps, and
  2. at every timestamp, |lon_old - lon_new| and |lat_old - lat_new| are within
     ``tol = 0.5 * 10**-d + 1e-9`` degrees, where ``d`` is the precision at which the old
     file stores that track, measured from the file (not assumed): the largest number of
     decimals written in the track's longitudes and latitudes. The old file was written
     with the shortest representation of each float, so trailing zeros are dropped
     (-42.1236 is -42.12360) and values derived by ``lon - 360`` from 6-decimal numbers
     carry binary artefacts (-65.98846400000002); decimals beyond 6, the precision of the
     Gramcianinov files, are therefore counted as 6. The rule says: the old value equals
     the new one rounded to the precision the old file kept; 1e-9 only absorbs binary
     floating point.
Old tracks with no candidate stay unmatched; with more than one candidate (or when two
old tracks claim the same new one) they are reported as ambiguous and never resolved.
Identifiers are compared, never rewritten.

Inputs: the old source table (read-only) and the Gramcianinov ERA5 files (all tracks,
not only the selected ones, so that ambiguity is detected over the whole database).
Outputs: ``old_to_new_ids.csv`` and ``match_summary.json`` in ``--out``.

Usage (on Swell):
  python scripts/match_old_catalogue.py \\
      --old /home/danilocs/backups/cyclone_monitor/2026-12-15_mac_data/data/raw/tracks_SAt_source.csv \\
      --format update --raw data/raw/gramcianinov_update_2026-12-16 --out data/processed
(``--format v4 --raw data/raw/gramcianinov_v4`` for the Mendeley Data V4 build.)
For ``--format update`` the per-file time offsets are those the build used
(``arguments.time_offsets`` of ``<out>/build_log.json``), unless ``--time-offsets`` is given
(``none`` = no offset correction).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.read_gramcianinov import FORMATS, read_gramcianinov  # noqa: E402
from sacatalogue.regions import genesis_region  # noqa: E402

OLD_COLUMNS = {"track_id": "track_id", "date": "time", "lon vor": "lon", "lat vor": "lat",
               "vor42": "vor42", "region": "region"}


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def decimals_of(text: pd.Series) -> pd.Series:
    """Number of decimals written in each value of a column read as text."""
    return text.str.extract(r"\.(\d+)$", expand=False).fillna("").str.len()


def by_track(df: pd.DataFrame) -> dict:
    df = df.sort_values(["track_id", "time"], kind="stable")
    out = {}
    for tid, g in df.groupby("track_id", sort=False):
        out[int(tid)] = (g["time"].to_numpy(), g["lon"].to_numpy(), g["lat"].to_numpy(),
                         g["vor42"].to_numpy())
    return out


def diagnose(t, lon, lat, tol, new_tracks, by_time, last_new_time) -> dict:
    """Why an old track has no exact twin. Diagnostics only: never used to link.

    Counts, for every new track, how many of the old track's points it reproduces
    exactly (same time, position within ``tol``) and reports the best one.
    """
    if t[0] > last_new_time.to_datetime64():
        return {"reason": "genesis after the last time of the new database"}
    shared = defaultdict(int)
    nearest = np.inf     # closest new point at the same timestamps (degrees, lon/lat plane)
    for tm, x, y in zip(t, lon, lat):
        if tm not in by_time:
            continue
        ids, nx, ny = by_time[tm]
        nearest = min(nearest, float(np.hypot(nx - x, ny - y).min()))
        hit = (np.abs(nx - x) <= tol) & (np.abs(ny - y) <= tol)
        for nid in ids[hit]:
            shared[int(nid)] += 1
    if not shared:
        return {"reason": "no point of the track is in the new database",
                "nearest_new_point_deg": nearest if np.isfinite(nearest) else None}
    best = max(shared, key=shared.get)
    nt = new_tracks[best][0]
    if shared[best] == len(t) and len(nt) > len(t):
        why = "all points found in one longer new track (old track is a segment of it)"
    elif shared[best] == len(t):
        why = "all points found, but in more than one new track"
    elif shared[best] == len(nt):
        why = "part of the points found; the new track is a segment of the old one"
    else:
        why = "part of the points found in one new track (different start or end)"
    return {"reason": why, "closest_new_track_id": best, "closest_shared_points": shared[best],
            "old_points": len(t), "closest_new_points": len(nt), "nearest_new_point_deg": nearest}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", required=True, help="old monitor source table (read-only)")
    ap.add_argument("--format", choices=sorted(FORMATS), default="update")
    ap.add_argument("--raw", default=None, help="dataset folder (default: the one of --format)")
    ap.add_argument("--source", default="ERA5")
    ap.add_argument("--area", default="ExSAt")
    ap.add_argument("--catalogue", default=None,
                    help="catalogue_cyclones.parquet (default: <out>/catalogue_cyclones.parquet)")
    ap.add_argument("--regions", default=str(ROOT / "config" / "genesis_regions.yaml"))
    ap.add_argument("--time-offsets", default=None,
                    help="update format: per-file time offsets (default: the build's, from build_log.json)")
    ap.add_argument("--out", default=str(data_root() / "processed"))
    args = ap.parse_args()
    out = Path(args.out)
    old_path = Path(args.old)

    # ---- old catalogue (read-only) --------------------------------------------------
    old = pd.read_csv(old_path, usecols=list(OLD_COLUMNS), dtype={"lon vor": str, "lat vor": str})
    old = old.rename(columns=OLD_COLUMNS)
    dec = pd.concat([decimals_of(old["lon"]), decimals_of(old["lat"])], axis=1).max(axis=1)
    decimals_hist = {int(k): int(v) for k, v in dec.value_counts().sort_index().items()}
    old["prec"] = dec.clip(upper=6)
    track_prec = old.groupby("track_id")["prec"].max()
    tol_of = {int(k): 0.5 * 10.0 ** (-int(v)) + 1e-9 for k, v in track_prec.items()}
    old["lon"] = old["lon"].astype(float)
    old["lat"] = old["lat"].astype(float)
    old["time"] = pd.to_datetime(old["time"])
    old_dups = int(old.duplicated(["track_id", "time"]).sum())
    old_tracks = by_track(old)
    old_region = old.sort_values(["track_id", "time"]).groupby("track_id")["region"].first()

    # The genesis-region definition must reproduce the old labels.
    regions = yaml.safe_load(Path(args.regions).read_text())["regions"]
    first = old.sort_values(["track_id", "time"]).groupby("track_id")[["lon", "lat"]].first()
    recomputed = pd.Series(genesis_region(first["lon"], first["lat"], regions).to_numpy(), index=first.index)
    region_agree = int((recomputed.fillna("none") == old_region.fillna("none").loc[recomputed.index]).sum())
    region_disagree = sorted(int(i) for i in recomputed.index[
        recomputed.fillna("none") != old_region.fillna("none").loc[recomputed.index]])

    # ---- new database (all ERA5 tracks) ---------------------------------------------
    raw = args.raw or str(data_root() / "raw" / {"update": "gramcianinov_update_2026-12-16",
                                                    "v4": "gramcianinov_v4"}[args.format])
    if args.time_offsets is None and (out / "build_log.json").exists():
        args.time_offsets = json.loads((out / "build_log.json").read_text())["arguments"].get("time_offsets")
    if args.time_offsets in ("none", "") or args.format != "update":
        args.time_offsets = None
    new_points, _ = read_gramcianinov(raw, args.source, args.area, fmt=args.format,
                                      time_offsets=args.time_offsets)
    new_tracks = by_track(new_points)
    cat_path = Path(args.catalogue) if args.catalogue else out / "catalogue_cyclones.parquet"
    cat = pd.read_parquet(cat_path)
    selected = set(int(i) for i in cat["track_id"])
    new_region = cat.set_index("track_id")["genesis_region"]

    # Points of the new database by timestamp, for the diagnostics of unmatched tracks.
    by_time = {tm: (g["track_id"].to_numpy(), g["lon"].to_numpy(), g["lat"].to_numpy())
               for tm, g in new_points.groupby("time", sort=False)}
    last_new_time = new_points["time"].max()

    index = defaultdict(list)          # (first time, n points) -> new ids
    for tid, (t, *_rest) in new_tracks.items():
        index[(t[0], len(t))].append(tid)

    rows = []
    for oid, (t, lon, lat, vor) in old_tracks.items():
        tol = tol_of[oid]
        cands = []
        for nid in index.get((t[0], len(t)), []):
            nt, nlon, nlat, nvor = new_tracks[nid]
            if not np.array_equal(nt, t):
                continue
            dlon, dlat = np.abs(nlon - lon), np.abs(nlat - lat)
            if dlon.max() <= tol and dlat.max() <= tol:
                cands.append((nid, float(dlon.max()), float(dlat.max()), float(np.abs(nvor - vor).max())))
        row = {"old_track_id": oid, "n_candidates": len(cands), "old_region": old_region.get(oid)}
        if len(cands) == 1:
            nid, dlon, dlat, dvor = cands[0]
            row.update(status="matched", new_track_id=nid, max_abs_dlon=dlon, max_abs_dlat=dlat,
                       max_abs_dpos=max(dlon, dlat), max_abs_dvor42=dvor, same_id=(nid == oid),
                       new_selected=nid in selected,
                       new_genesis_region=new_region.get(nid) if nid in selected else None)
        elif len(cands) > 1:
            row.update(status="ambiguous", candidates=" ".join(str(c[0]) for c in cands))
        else:
            row.update(status="unmatched", **diagnose(t, lon, lat, tol, new_tracks, by_time, last_new_time))
        rows.append(row)

    res = pd.DataFrame(rows)
    for c in ["new_track_id", "max_abs_dlon", "max_abs_dlat", "max_abs_dpos", "max_abs_dvor42",
              "same_id", "new_selected", "new_genesis_region", "candidates", "reason",
              "closest_new_track_id", "closest_shared_points", "old_points", "closest_new_points",
              "nearest_new_point_deg"]:
        if c not in res:
            res[c] = None
    # Two old tracks claiming the same new track: ambiguous as well.
    m = res["status"] == "matched"
    dup_new = res.loc[m, "new_track_id"].duplicated(keep=False)
    if dup_new.any():
        idx = res.loc[m].index[dup_new.to_numpy()]
        res.loc[idx, "candidates"] = res.loc[idx, "new_track_id"].astype("Int64").astype(str)
        res.loc[idx, "status"] = "ambiguous"
        res.loc[idx, ["new_track_id", "max_abs_dlon", "max_abs_dlat", "max_abs_dpos",
                      "max_abs_dvor42", "same_id", "new_selected", "new_genesis_region"]] = None
    cols = ["old_track_id", "new_track_id", "status", "n_candidates", "same_id", "new_selected",
            "max_abs_dlon", "max_abs_dlat", "max_abs_dpos", "max_abs_dvor42", "old_region",
            "new_genesis_region", "candidates", "reason", "closest_new_track_id",
            "closest_shared_points", "old_points", "closest_new_points", "nearest_new_point_deg"]
    for c in cols:
        if c not in res:
            res[c] = None
    res = res[cols].sort_values("old_track_id")
    res["new_track_id"] = pd.to_numeric(res["new_track_id"]).astype("Int64")
    for c in ("closest_new_track_id", "closest_shared_points", "old_points", "closest_new_points"):
        res[c] = pd.to_numeric(res[c]).astype("Int64")
    res["tolerance_deg"] = res["old_track_id"].map(tol_of)
    res.to_csv(out / "old_to_new_ids.csv", index=False)

    matched = res[res["status"] == "matched"]
    q = [0, 0.5, 0.9, 0.99, 1.0]
    summary = {
        "old_file": str(old_path), "old_file_sha256": sha256_of(old_path),
        "new_format": args.format, "new_raw": str(Path(raw).resolve()),
        "old_decimals_written_per_value": decimals_hist,
        "old_track_precision_decimals": {int(k): int(v) for k, v in track_prec.value_counts().sort_index().items()},
        "tolerance_deg_by_precision": {int(d): 0.5 * 10.0 ** (-int(d)) + 1e-9 for d in sorted(track_prec.unique())},
        "old_points": int(len(old)), "old_duplicated_timestamps": old_dups,
        "old_tracks": int(len(res)),
        "matched_1to1": int(len(matched)),
        "unmatched": int((res["status"] == "unmatched").sum()),
        "ambiguous": int((res["status"] == "ambiguous").sum()),
        "matched_same_id": int(matched["same_id"].astype(bool).sum()),
        "matched_new_selected": int(matched["new_selected"].astype(bool).sum()),
        "old_track_precision_decimals_matched": {
            int(k): int(v) for k, v in track_prec.loc[matched["old_track_id"]].value_counts().sort_index().items()},
        "unmatched_no_point_track_length": {
            str(k): float(v) for k, v in pd.Series([len(old_tracks[i][0]) for i in res.loc[
                res["reason"] == "no point of the track is in the new database", "old_track_id"]], dtype=float)
            .quantile([0, 0.5, 1.0]).items()},
        "matched_track_length": {str(k): float(v) for k, v in pd.Series(
            [len(old_tracks[i][0]) for i in matched["old_track_id"]], dtype=float).quantile([0, 0.5, 1.0]).items()},
        "unmatched_no_point_nearest_new_point_deg": {
            str(k): float(v) for k, v in res.loc[res["reason"] == "no point of the track is in the new database",
                                                 "nearest_new_point_deg"].astype(float)
            .quantile([0, 0.1, 0.5, 1.0]).items()},
        "unmatched_after_2019": int((res.loc[res["status"] == "unmatched", "reason"]
                                     == "genesis after the last time of the new database").sum()),
        "matched_region_equal": int((matched["old_region"].fillna("none")
                                     == matched["new_genesis_region"].fillna("none")).sum()),
        "unmatched_reasons": {str(k): int(v) for k, v in res.loc[res["status"] == "unmatched", "reason"]
                              .value_counts().items()},
        "max_abs_dpos_quantiles_deg": {str(k): float(v) for k, v in
                                       matched["max_abs_dpos"].astype(float).quantile(q).items()}
        if len(matched) else {},
        "max_abs_dpos_histogram_deg": {str(k): int(v) for k, v in
                                       (matched["max_abs_dpos"].astype(float) * 1e6).round().astype(int)
                                       .value_counts().sort_index().items()} if len(matched) else {},
        "max_abs_dvor42_quantiles": {str(k): float(v) for k, v in
                                     matched["max_abs_dvor42"].astype(float).quantile(q).items()}
        if len(matched) else {},
        "old_years": [int(old["time"].dt.year.min()), int(old["time"].dt.year.max())],
        "old_tracks_per_genesis_year_unmatched": {
            int(k): int(v) for k, v in pd.Series(
                [old_tracks[i][0][0] for i in res.loc[res["status"] == "unmatched", "old_track_id"]],
                dtype="datetime64[ns]").dt.year.value_counts().sort_index().items()},
        "old_region_counts": {str(k): int(v) for k, v in old_region.fillna("none").value_counts().items()},
        "region_definition_reproduces_old_labels": {"agree": region_agree,
                                                    "disagree": len(region_disagree),
                                                    "disagree_ids": region_disagree[:50]},
    }
    (out / "match_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps({k: summary[k] for k in ("old_tracks", "matched_1to1", "unmatched", "ambiguous",
                                              "old_track_precision_decimals")}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
