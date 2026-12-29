#!/usr/bin/env python3
"""Which dates are right where the updated database and V4 disagree by a constant offset?

Diagnostic only (reads, changes nothing). In 85 files of the updated database every
track equals a V4 track except that all its dates are earlier by a constant number of
hours (``compare_with_v4.py`` → ``time_shift``). TRACK samples the added fields at the
real time of each time step, so the update's ``wind10`` (inferred: maximum 10 m wind
speed near the centre) can tell which dates are right: it is compared with the old
monitor's ERA5 10 m wind maxima (largest of the four quadrant maxima at each time step,
``site/public/data/wind/<year>.json`` of the site repository), which were computed at
the old catalogue's times = V4's times for the matched tracks.

For a random sample of old tracks matched to V4 whose V4 track equals an update track
(shifted or not), the mean |update wind10 − old max wind10| is measured (a) at the
update's date label and (b) at the update's date + the V4 offset. The two wind
definitions differ (search radius), so they never agree exactly; what matters is which
alignment gives the same small difference as the unshifted tracks.

Usage (on Swell):
  python scripts/diagnostics/check_time_offset_with_old_wind.py \\
      --old-wind <site repo>/site/public/data/wind --out data/processed
Output: ``time_offset_wind_check.json`` in ``--out``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))

from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.read_gramcianinov import read_gramcianinov  # noqa: E402

SEED, N = 1, 300


def value_digest(points: pd.DataFrame) -> dict:
    out = {}
    for tid, g in points.sort_values(["track_id", "time"]).groupby("track_id", sort=False):
        h = hashlib.sha1()
        for c in ("lon_source", "lat", "vor42"):
            h.update(np.ascontiguousarray(g[c].to_numpy()).tobytes())
        out[h.hexdigest()] = int(tid)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--v4", default=str(data_root() / "raw" / "gramcianinov_v4"))
    ap.add_argument("--update", default=str(data_root() / "raw" / "gramcianinov_update_2026-12-16"))
    ap.add_argument("--v4-match", default=str(data_root() / "processed" / "v4" / "old_to_new_ids.csv"))
    ap.add_argument("--old-wind", required=True, help="site/public/data/wind of the site repository")
    ap.add_argument("--out", default=str(data_root() / "processed"))
    args = ap.parse_args()

    v4, _ = read_gramcianinov(args.v4, fmt="v4")
    up, _ = read_gramcianinov(args.update, fmt="update")
    dv, du = value_digest(v4), value_digest(up)
    v4_to_up = {dv[h]: du[h] for h in dv.keys() & du.keys()}
    old = pd.read_csv(args.v4_match)
    old = old[old["status"] == "matched"][["old_track_id", "new_track_id"]].astype(int)
    old["up"] = old["new_track_id"].map(v4_to_up)
    old = old.dropna().astype({"up": int})
    vstart, ustart = v4.groupby("track_id")["time"].min(), up.groupby("track_id")["time"].min()
    old["shift_h"] = [(vstart[v] - ustart[u]) / pd.Timedelta(hours=1) for v, u in zip(old["new_track_id"], old["up"])]

    cache = {}
    ug = dict(tuple(up.groupby("track_id")))
    rows = []
    for group, sub in (("shifted", old[old["shift_h"] != 0]), ("not shifted", old[old["shift_h"] == 0])):
        sub = sub.sample(min(N, len(sub)), random_state=SEED)
        for r in sub.itertuples():
            year = r.old_track_id // 10000
            if year not in cache:
                cache[year] = json.loads((Path(args.old_wind) / f"{year}.json").read_text())["tracks"]
            w = cache[year].get(str(r.old_track_id))
            if not w:
                continue
            omax = {pd.Timestamp(t): max(q[2] for q in v["w10"]["max"].values()) for t, v in w.items() if "w10" in v}
            u = ug[r.up]
            for label, s in (("update date label", 0.0), ("update date + V4 offset (= V4 date)", r.shift_h)):
                o = np.array([omax.get(t, np.nan) for t in u["time"] + pd.Timedelta(hours=s)])
                ok = ~np.isnan(o)
                if ok.any():
                    rows.append({"group": group, "alignment": label, "points": int(ok.sum()),
                                 "sum_abs_diff": float(np.abs(u["wind10"].to_numpy()[ok] - o[ok]).sum())})
    df = pd.DataFrame(rows)
    g = df.groupby(["group", "alignment"]).agg(tracks=("points", "size"), points=("points", "sum"),
                                               sum_abs_diff=("sum_abs_diff", "sum"))
    g["mean_abs_diff_m_s"] = g["sum_abs_diff"] / g["points"]
    res = {"old_tracks_paired_with_update_tracks": int(len(old)),
           "of_which_shifted": int((old["shift_h"] != 0).sum()),
           "sample_per_group": N, "seed": SEED,
           "old_wind": str(Path(args.old_wind).resolve()),
           "table": [{"group": i[0], "alignment": i[1], "tracks": int(r.tracks), "points": int(r.points),
                      "mean_abs_diff_m_s": round(float(r.mean_abs_diff_m_s), 3)} for i, r in g.iterrows()]}
    (Path(args.out) / "time_offset_wind_check.json").write_text(json.dumps(res, indent=1) + "\n")
    print(g[["tracks", "points", "mean_abs_diff_m_s"]].to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
