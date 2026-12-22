#!/usr/bin/env python3
"""CPS of the site's 19 notable cyclones at their published times and positions (CM-07, step 1).

Inputs, from a clone of the site repository (--site): data/notable/positions.csv (published
positions and classes) and site/public/notable/era5/msl (0.25 deg pressure, front CM-12).
Geopotential: ARCO-ERA5, 0.25 deg (sacatalogue.cps.arco).

No position is interpolated. For each time the CPS is computed with
  pub   the published position, 500 km: the protocol
  era5  the centre in ERA5: the deepest closed pressure minimum within SEARCH_KM of the
        published position (missing when there is none), 500 km
  r300  as `pub`, within 300 km (sensitivity to the size of the cyclone)
The motion is taken from the previous centre; `B_mid` uses the previous and the next one.

Usage: python scripts/cps/notable_cases.py --site ../cyclone_monitor_south_atlantic --out DIR --cache DIR
"""

from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from sacatalogue.cps import arco, classify, parameters as cps  # noqa: E402
from sacatalogue.era5 import encoding as enc  # noqa: E402

SEARCH_KM = 300.0


def read_msl(site: Path, t: pd.Timestamp) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    root = site / "site/public/notable/era5"
    g = json.loads((root / "meta.json").read_text())["grid"]
    codes = enc.read_body((root / f"msl/{t:%Y}/{t:%Y%m%d%H}.i16.gz").read_bytes(), g["rows"], g["cols"])
    lat = g["lat_first"] + g["dlat"] * np.arange(g["rows"])
    lon = g["lon_first"] + g["dlon"] * np.arange(g["cols"])
    return enc.decode(codes, "msl"), lat, (lon + 180) % 360 - 180


def era5_centre(site: Path, t: pd.Timestamp, lat0: float, lon0: float) -> dict:
    p, lat, lon = read_msl(site, t)
    la, lo = np.meshgrid(lat, lon, indexing="ij")
    d = cps.distance_km(lat0, lon0, la, lo)
    best = None
    for i, j in np.argwhere(d <= SEARCH_KM):
        # Closed minimum: no lower value within 2 cells (0.5 deg).
        w = p[max(i - 2, 0):i + 3, max(j - 2, 0):j + 3]
        if p[i, j] <= np.nanmin(w) and (best is None or p[i, j] < best[0]):
            best = (p[i, j], lat[i], lon[j], d[i, j])
    near = float(p[np.unravel_index(np.argmin(d), d.shape)])
    if best is None:
        return dict(lat_era5=np.nan, lon_era5=np.nan, msl_era5=np.nan, off_km=np.nan, msl_at_pub=near)
    return dict(lat_era5=best[1], lon_era5=best[2], msl_era5=float(best[0]), off_km=best[3], msl_at_pub=near)


def run(a: tuple) -> dict:
    r, cache = a
    z, lat, lon = arco.box(r["time"].to_pydatetime(), r["lat"], r["lon"], cache)
    out = dict(r)

    def put(tag: str, la: float, lo: float, prev, nxt, radius: float = cps.RADIUS_KM) -> None:
        if not np.isfinite(la):
            v = dict.fromkeys(("B", "VTL", "VTU"), np.nan)
            mid = np.nan
        else:
            ok = prev is not None and np.isfinite(prev[0])
            v = cps.parameters(z, lat, lon, la, lo, cps.motion(*prev, la, lo) if ok else None, radius)
            ends = [q if q is not None and np.isfinite(q[0]) else (la, lo) for q in (prev, nxt)]
            mid = cps.parameters(z, lat, lon, la, lo, cps.motion(*ends[0], *ends[1]), radius)["B"]
        out.update({f"{k}_{tag}": x for k, x in v.items()}, **{f"Bmid_{tag}": mid, f"cls_{tag}": classify.label(v)})

    put("pub", r["lat"], r["lon"], r["prev"], r["next"])
    put("r300", r["lat"], r["lon"], r["prev"], r["next"], 300.0)
    put("era5", r["lat_era5"], r["lon_era5"], r["prev_era5"], r["next_era5"])
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--site", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    d = pd.read_csv(a.site / "data/notable/positions.csv")
    d["time"] = pd.to_datetime(d.time_utc).dt.tz_localize(None)
    d = d.rename(columns={"class": "published"})[["case", "time", "lat", "lon", "published"]].astype({"lat": float, "lon": float})
    d = d.join(pd.DataFrame([era5_centre(a.site, r.time, r.lat, r.lon) for r in d.itertuples()]))
    for tag, la, lo in (("", "lat", "lon"), ("_era5", "lat_era5", "lon_era5")):
        pairs = pd.Series(list(zip(d[la], d[lo])), index=d.index)
        for name, k in (("prev", 1), ("next", -1)):
            s = pairs.groupby(d.case).shift(k)
            d[name + tag] = s.where(s.notna(), None)
    with ProcessPoolExecutor(a.workers) as ex:
        o = pd.DataFrame(ex.map(run, [(r, a.cache) for r in d.to_dict("records")]))
    o = o.drop(columns=["prev", "next", "prev_era5", "next_era5"])
    a.out.mkdir(parents=True, exist_ok=True)
    o.round(2).to_csv(a.out / "cps_notable_times.csv", index=False)
    print(f"{len(o)} times, {o.case.nunique()} cases -> {a.out}")


if __name__ == "__main__":
    main()
