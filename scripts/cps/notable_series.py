#!/usr/bin/env python3
"""3-hourly CPS of the 19 notable cyclones, with running means of 1, 3 and 5 times (CM-07).

Published positions (--site, data/notable/positions.csv) are 6- or 12-hourly. Here they are
INTERPOLATED LINEARLY to 3 h, only to test the running mean on a 3-hourly series.
--akara-track adds the case `akara_track`: the full 3-hourly track of de Souza et al. (2026),
file Akara/CPS/cps_completo.csv of github.com/Victorrani/Cyclone_Analysis, not interpolated.
The CPS values of that file are kept as B_file, VTL_file and VTU_file for comparison.

Usage: python scripts/cps/notable_series.py --site ../cyclone_monitor_south_atlantic \
           --akara-track FILE --out DIR --cache DIR
"""

from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from sacatalogue.cps import arco, classify, parameters as cps, smooth  # noqa: E402

PARAMS = ("B", "VTL", "VTU")


def interpolated(site: Path) -> pd.DataFrame:
    d = pd.read_csv(site / "data/notable/positions.csv")
    d["time"] = pd.to_datetime(d.time_utc).dt.tz_localize(None)
    out = []
    for case, g in d.groupby("case", sort=False):
        g = g.set_index("time")[["lat", "lon", "class"]].rename(columns={"class": "published"})
        t = pd.date_range(g.index[0], g.index[-1], freq="3h")
        t = t.union(g.index)
        x = g[["lat", "lon"]].astype(float).reindex(t).interpolate("time")
        out.append(x.assign(published=g.published.reindex(t), case=case).rename_axis("time").reset_index())
    return pd.concat(out, ignore_index=True)


def akara_track(f: Path) -> pd.DataFrame:
    d = pd.read_csv(f)
    b = (d.B_left - d.B_right).where(d.B_left > 0)  # the first time has a missing-value code
    return pd.DataFrame({"time": pd.to_datetime(d.time.astype(str), format="%Y%m%d%H%M"), "lat": d.Lat, "lon": d.Lon,
                         "case": "akara_track", "B_file": b, "VTL_file": d.VTL, "VTU_file": d.VTU})


def run(a: tuple) -> dict:
    r, cache = a
    z, lat, lon = arco.box(r["time"].to_pydatetime(), r["lat"], r["lon"], cache)
    move = cps.motion(*r["prev"], r["lat"], r["lon"]) if r["prev"] is not None else None
    return cps.parameters(z, lat, lon, r["lat"], r["lon"], move)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--site", type=Path, required=True)
    ap.add_argument("--akara-track", type=Path)
    ap.add_argument("--only", help="one case")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    d = interpolated(a.site)
    if a.akara_track:
        d = pd.concat([d, akara_track(a.akara_track)], ignore_index=True)
    if a.only:
        d = d[d.case == a.only].reset_index(drop=True)
    pairs = pd.Series(list(zip(d.lat, d.lon)), index=d.index).groupby(d.case).shift(1)
    d["prev"] = pairs.where(pairs.notna(), None)
    with ProcessPoolExecutor(a.workers) as ex:
        d = d.join(pd.DataFrame(ex.map(run, [(r, a.cache) for r in d.to_dict("records")]))[list(PARAMS)])
    for n in (1, 3, 5):
        for p in PARAMS:
            d[f"{p}_{n}"] = d.groupby("case", sort=False)[p].transform(lambda s: smooth.running_mean(list(s), n))
        d[f"cls_{n}"] = [classify.label(dict(zip(PARAMS, v))) for v in d[[f"{p}_{n}" for p in PARAMS]].to_numpy()]
    d = d.drop(columns=["prev", *PARAMS])
    a.out.mkdir(parents=True, exist_ok=True)
    d.round(np.int64(2)).to_csv(a.out / f"cps_series{'_' + a.only if a.only else ''}.csv", index=False)
    print(f"{len(d)} times, {d.case.nunique()} cases -> {a.out}")


if __name__ == "__main__":
    main()
