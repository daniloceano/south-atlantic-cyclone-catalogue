#!/usr/bin/env python3
"""Effect of a running mean of 3 or 5 times on the classes of the previous 3-hourly CPS (CM-07).

Input: site/public/data/details/*.json of a clone of the site repository (--site), original CPS
times only. Prints shares, for all years and from 1994 on (earlier values may be one hour off).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from sacatalogue.cps import classify, smooth  # noqa: E402

PARAMS = ["B", "VTL", "VTU"]


def load(site: Path) -> pd.DataFrame:
    rows = []
    for f in sorted((site / "site/public/data/details").glob("*.json")):
        for tid, tr in json.loads(f.read_text())["tracks"].items():
            rows += [(tid, p["date"], p["cps_B"], p["cps_VTL"], p["cps_VTU"]) for p in tr["timesteps"]
                     if p.get("cps_original") and p.get("cps_B") is not None]
    d = pd.DataFrame(rows, columns=["id", "time", *PARAMS])
    d["time"] = pd.to_datetime(d.time)
    return d


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--site", type=Path, required=True)
    d = load(ap.parse_args().site)
    for n in (1, 3, 5):
        s = pd.DataFrame({p: d.groupby("id", sort=False)[p].transform(lambda v: smooth.running_mean(list(v), n)) for p in PARAMS})
        d[f"cls_{n}"] = [classify.label(dict(zip(PARAMS, v))) or "missing" for v in s.to_numpy()]
    for name, g in (("all years", d), ("1994 on", d[d.time.dt.year >= 1994])):
        print(f"{name}: {len(g)} times, {g.id.nunique()} cyclones")
        for n in (1, 3, 5):
            c = g[f"cls_{n}"]
            new = (g.id != g.id.shift()) | (c != c.shift()) | (g.time.diff() > pd.Timedelta(hours=3.5))
            r = g.assign(run=new.cumsum()).groupby("run").agg(id=("id", "first"), cls=(f"cls_{n}", "first"),
                                                             a=("time", "first"), b=("time", "last"))
            r["h"] = (r.b - r.a).dt.total_seconds() / 3600
            held = r[r.h >= classify.MIN_HOURS].groupby("cls").id.nunique().to_dict()
            print(f"  {n}: same as unsmoothed {(c == g.cls_1).mean():.3f}; runs per cyclone {len(r) / g.id.nunique():.2f}; "
                  f"single-time runs {(r.h == 0).sum()}; cyclones holding a class {classify.MIN_HOURS:.0f} h {held}")


if __name__ == "__main__":
    main()
