#!/usr/bin/env python3
"""Link the old monitor catalogue's tracks to the new catalogue, on exact matches only.

An old ``track_id`` is linked to a new one only if
  1. both tracks have exactly the same set of timestamps, and
  2. at every timestamp, |lon_old - lon_new| and |lat_old - lat_new| are within
     ``tol = 0.5 * 10**-d + 1e-9`` degrees, where ``d`` is the number of decimals stored
     in the old file (measured from the file, not assumed): the old value equals the new
     one rounded to the old file's precision; 1e-9 only absorbs binary floating point.
Old tracks with no candidate stay unmatched; with more than one candidate (or when two
old tracks claim the same new one) they are reported as ambiguous and never resolved.
Identifiers are compared, never rewritten.

Inputs: the old source table (read-only) and the Gramcianinov ERA5 files (all tracks,
not only the selected ones, so that ambiguity is detected over the whole database).
Outputs: ``old_to_new_ids.csv`` and ``match_summary.json`` in ``--out``.

Usage (on Swell):
  python scripts/match_old_catalogue.py \\
      --old /home/danilocs/backups/cyclone_monitor/2026-12-15_mac_data/data/raw/tracks_SAt_source.csv \\
      --raw data/raw/gramcianinov_v4 --out data/processed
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

from sacatalogue.read_gramcianinov import read_gramcianinov  # noqa: E402
from sacatalogue.regions import genesis_region  # noqa: E402

OLD_COLUMNS = {"track_id": "track_id", "date": "time", "lon vor": "lon", "lat vor": "lat",
               "vor42": "vor42", "region": "region"}


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def max_decimals(path: Path, columns: list[str]) -> dict:
    """Largest number of decimals written in each column of a CSV (read as text)."""
    text = pd.read_csv(path, usecols=columns, dtype=str)
    out = {}
    for c in columns:
        dec = text[c].dropna().str.extract(r"\.(\d+)$", expand=False).fillna("").str.len()
        out[c] = int(dec.max())
    return out


def by_track(df: pd.DataFrame) -> dict:
    df = df.sort_values(["track_id", "time"], kind="stable")
    out = {}
    for tid, g in df.groupby("track_id", sort=False):
        out[int(tid)] = (g["time"].to_numpy(), g["lon"].to_numpy(), g["lat"].to_numpy(),
                         g["vor42"].to_numpy())
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--old", required=True, help="old monitor source table (read-only)")
    ap.add_argument("--raw", default=str(ROOT / "data" / "raw" / "gramcianinov_v4"))
    ap.add_argument("--source", default="ERA5")
    ap.add_argument("--area", default="ExSAt")
    ap.add_argument("--catalogue", default=None,
                    help="catalogue_cyclones.parquet (default: <out>/catalogue_cyclones.parquet)")
    ap.add_argument("--regions", default=str(ROOT / "config" / "genesis_regions.yaml"))
    ap.add_argument("--out", default=str(ROOT / "data" / "processed"))
    args = ap.parse_args()
    out = Path(args.out)
    old_path = Path(args.old)

    # ---- old catalogue (read-only) --------------------------------------------------
    decimals = max_decimals(old_path, ["lon vor", "lat vor", "vor42"])
    d = min(decimals["lon vor"], decimals["lat vor"])
    tol = 0.5 * 10.0 ** (-d) + 1e-9
    old = pd.read_csv(old_path, usecols=list(OLD_COLUMNS)).rename(columns=OLD_COLUMNS)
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
    new_points, _ = read_gramcianinov(args.raw, args.source, args.area)
    new_tracks = by_track(new_points)
    cat_path = Path(args.catalogue) if args.catalogue else out / "catalogue_cyclones.parquet"
    cat = pd.read_parquet(cat_path)
    selected = set(int(i) for i in cat["track_id"])
    new_region = cat.set_index("track_id")["genesis_region"]

    index = defaultdict(list)          # (first time, n points) -> new ids
    for tid, (t, *_rest) in new_tracks.items():
        index[(t[0], len(t))].append(tid)

    rows = []
    for oid, (t, lon, lat, vor) in old_tracks.items():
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
            # Diagnostics only (never used to link): why did the same identifier not match?
            if oid not in new_tracks:
                why = "identifier not in the new database"
            else:
                nt, nlon, nlat, _ = new_tracks[oid]
                if not np.array_equal(nt, t):
                    why = "same identifier, different timestamps"
                else:
                    why = (f"same identifier and timestamps, positions differ by up to "
                           f"{max(np.abs(nlon - lon).max(), np.abs(nlat - lat).max()):.6f} deg")
            row.update(status="unmatched", reason=why)
        rows.append(row)

    res = pd.DataFrame(rows)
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
            "new_genesis_region", "candidates", "reason"]
    for c in cols:
        if c not in res:
            res[c] = None
    res = res[cols].sort_values("old_track_id")
    res["new_track_id"] = res["new_track_id"].astype("Int64")
    res.to_csv(out / "old_to_new_ids.csv", index=False)

    matched = res[res["status"] == "matched"]
    q = [0, 0.5, 0.9, 0.99, 1.0]
    summary = {
        "old_file": str(old_path), "old_file_sha256": sha256_of(old_path),
        "old_decimals": decimals, "tolerance_deg": tol,
        "old_points": int(len(old)), "old_duplicated_timestamps": old_dups,
        "old_tracks": int(len(res)),
        "matched_1to1": int(len(matched)),
        "unmatched": int((res["status"] == "unmatched").sum()),
        "ambiguous": int((res["status"] == "ambiguous").sum()),
        "matched_same_id": int(matched["same_id"].astype(bool).sum()),
        "matched_new_selected": int(matched["new_selected"].astype(bool).sum()),
        "matched_region_equal": int((matched["old_region"].fillna("none")
                                     == matched["new_genesis_region"].fillna("none")).sum()),
        "unmatched_reasons": {str(k): int(v) for k, v in res.loc[res["status"] == "unmatched", "reason"]
                              .str.replace(r"[\d.]+ deg$", "N deg", regex=True).value_counts().items()},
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
                                              "tolerance_deg")}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
