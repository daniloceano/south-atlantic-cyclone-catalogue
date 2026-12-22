#!/usr/bin/env python3
"""Recompute the CPS at times of the previous catalogue and compare with its values.

Input: the previous site JSON (`details/{year}.json`: hourly positions and the 3-hourly CPS
computed by Andres Rodriguez, marked `cps_original`). A fixed-seed sample is spread over
latitude bands and previous classes. Where the values differ, the field of one hour before
and one hour after is tried as well (`shift_h`). Output: a CSV with old and new values.

Usage: python scripts/cps/compare_with_previous.py --details .../site/public/data/details --out cmp.csv --cache DIR
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from sacatalogue.cps import arco, parameters as cps  # noqa: E402


PARAMS = ("B", "VTL", "VTU")
SAME = 0.05  # largest difference taken as rounding (positions and values are rounded to 0.01)


def previous(details: Path) -> pd.DataFrame:
    """Every previous CPS row with the position 3 h before (the one that gave its motion)."""
    rows = []
    for f in sorted(details.glob("*.json")):
        for tid, tr in json.loads(f.read_text())["tracks"].items():
            pts = {p["date"]: p for p in tr["timesteps"]}
            for p in tr["timesteps"]:
                if not p.get("cps_original") or p.get("cps_B") is None:
                    continue
                t = pd.Timestamp(p["date"])
                q = pts.get((t - pd.Timedelta(hours=3)).strftime("%Y-%m-%dT%H:%M:%S"))
                if q is None:
                    continue
                rows.append((tid, t, p["lat"], p["lon"], q["lat"], q["lon"], p["cps_B"], p["cps_VTL"],
                             p["cps_VTU"], p.get("cps_dir"), p.get("cps_class")))
    return pd.DataFrame(rows, columns="track_id time lat lon lat_prev lon_prev B VTL VTU dir cls".split())


def one(a: tuple) -> dict:
    r, cache = a
    move = cps.motion(r["lat_prev"], r["lon_prev"], r["lat"], r["lon"])
    tried = {}
    for shift in (0, -1, 1):
        t = (r["time"] + pd.Timedelta(hours=shift)).to_pydatetime()
        v = cps.parameters(*arco.box(t, r["lat"], r["lon"], cache), r["lat"], r["lon"], move)
        tried[shift] = v
        if max(abs(v[k] - r[k]) for k in PARAMS) <= SAME:
            break
    else:
        shift = None  # no field reproduces the previous values
    new = dict(tried[0], shift_h=shift, same_hour_ok=shift == 0)
    # The previous `dir` is the direction the cyclone comes from.
    new["dir"] = (270 - np.degrees(np.arctan2(move[1], move[0]))) % 360
    return {**r, **{f"{k}_new" if k in (*PARAMS, "dir") else k: v for k, v in new.items()}}


def main() -> None:
    warnings.simplefilter("ignore", FutureWarning)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--details", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--n", type=int, default=72)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    df = previous(a.details)
    print(f"{len(df)} previous rows, {df.track_id.nunique()} cyclones")
    band = pd.cut(df.lat, [-90, -60, -50, -40, -30, 0])
    per = max(1, a.n // (band.nunique() * df.cls.nunique()) + 1)
    s = (df.groupby([band, "cls"], observed=True, group_keys=False)
         .apply(lambda g: g.sample(min(per, len(g)), random_state=7)).sample(frac=1, random_state=7).head(a.n))
    jobs = [(r, a.cache) for r in s.to_dict("records")]
    with ProcessPoolExecutor(a.workers) as ex:
        out = pd.DataFrame(ex.map(one, jobs))
    out.to_csv(a.out, index=False)
    print("field that reproduces the previous values (hours from the stated time):")
    print(out.shift_h.value_counts(dropna=False).to_string())
    for p in PARAMS:
        d = (out[f"{p}_new"] - out[p]).abs()
        print(f"{p}: median |diff| {d.median():.3f}, p90 {d.quantile(.9):.3f}, max {d.max():.3f}, "
              f"bias {(out[f'{p}_new'] - out[p]).mean():.3f}, r {out[p].corr(out[f'{p}_new']):.5f}")


if __name__ == "__main__":
    main()
