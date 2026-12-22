"""How many cyclones does each published criterion of explosive deepening mark? (test, not the product)

Tracks: the previous monitor catalogue (site repository, site/public/data/details/YYYY.json), 6-hourly.
Pressure: ERA5 mean-sea-level pressure at 0.25 deg from the public ARCO-ERA5 copy (HTTPS, no key;
about 13 GB for four years and 3 GB for the climatology, nothing stored but the results).
Method and results: docs/explosive.md.

  python compare_criteria.py climatology --part 0..3 --work DIR     (four parts, may run together)
  python compare_criteria.py year --year 1985 --details DIR --work DIR
  python compare_criteria.py table --work DIR
"""
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import minimum_filter

from era5_surface import angular_distance, read_field

SOUTH = 360  # first row of the Southern Hemisphere


def pressure(t) -> np.ndarray:
    return read_field("mean_sea_level_pressure", t)[SOUTH:] / 100


def climatology(part: int, work: Path) -> None:
    """Sums by month for 1981-2020: days 1 (00 UTC), 11 (12 UTC) and 21 (00 UTC)."""
    times = [pd.Timestamp(y, m, d, h) for y in range(1981 + part, 2021, 4) for m in range(1, 13)
             for d, h in ((1, 0), (11, 12), (21, 0))]
    total, n = np.zeros((12, 361, 1440)), np.zeros(12)
    with ThreadPoolExecutor(8) as ex:
        for t, p in zip(times, ex.map(pressure, times)):
            total[t.month - 1] += p
            n[t.month - 1] += 1
    np.savez(work / f"climatology_{part}.npz", total=total, n=n)


def year(y: int, details: Path, work: Path) -> None:
    tracks = json.loads((details / f"{y}.json").read_text())["tracks"]
    points = pd.DataFrame([(int(i), s["date"], s["lon"], s["lat"]) for i, x in tracks.items() for s in x["timesteps"]],
                          columns=["track_id", "time", "lon", "lat"])
    points["time"] = pd.to_datetime(points["time"])
    points = points[points["time"].dt.hour % 6 == 0]
    groups = dict(list(points.groupby("time")))

    def one_time(t):
        p = pressure(t)
        is_min = p == minimum_filter(p, size=5, mode=("nearest", "wrap"))
        rows = []
        for r in groups[t].itertuples():
            a, b = max(int((-r.lat - 7) * 4), 0), min(int((-r.lat + 7) * 4) + 1, 361)
            d = angular_distance(r.lat, r.lon, SOUTH + a, SOUTH + b)
            s = p[a:b]
            row = [r.track_id, t, r.lon, r.lat, s[np.unravel_index(d.argmin(), d.shape)], s[d <= 5].min()]
            near = np.where(is_min[a:b] & (d <= 5), d, 99)
            k = np.unravel_index(near.argmin(), near.shape)
            rows.append(row + ([s[k], -(a + k[0]) * 0.25, k[1] * 0.25] if near[k] < 99 else [np.nan] * 3))
        return rows

    with ThreadPoolExecutor(8) as ex:
        rows = [r for part in ex.map(one_time, sorted(groups)) for r in part]
    pd.DataFrame(rows, columns=["track_id", "time", "lon", "lat", "p_centre", "p_min5", "p_low", "lat_low", "lon_low"]
                 ).to_csv(work / f"pressure_{y}.csv", index=False)


def table(work: Path) -> None:
    parts = [np.load(work / f"climatology_{k}.npz") for k in range(4)]
    clim = sum(z["total"] for z in parts) / sum(z["n"] for z in parts)[:, None, None]

    def clim_at(t, lat, lon):
        f = t.dt.month - 1 + (t.dt.day - 15) / 30.4
        m = np.floor(f).astype(int)
        w = (f - m).to_numpy()
        i = np.clip(np.rint(-lat * 4).astype(int), 0, 360).to_numpy()
        j = (np.rint(lon * 4).astype(int) % 1440).to_numpy()
        return (1 - w) * clim[m.to_numpy() % 12, i, j] + w * clim[(m.to_numpy() + 1) % 12, i, j]

    d = pd.concat([pd.read_csv(f, parse_dates=["time"]) for f in sorted(work.glob("pressure_*.csv"))])
    d = d.sort_values(["track_id", "time"]).reset_index(drop=True)
    g, closed, east = d["track_id"], d["p_low"].notna(), d["lon"] % 360
    pressures = {
        "closed low, else vorticity centre (as the column)": (d["p_low"].where(closed, d["p_centre"]),
                                                              d["lat_low"].where(closed, d["lat"]),
                                                              d["lon_low"].where(closed, east)),
        "closed lows only": (d["p_low"], d["lat_low"].fillna(d["lat"]), d["lon_low"].fillna(east)),
        "lowest value within 5 deg": (d["p_min5"], d["lat"], east),
        "vorticity centre": (d["p_centre"], d["lat"], east)}
    full = (d["time"].groupby(g).shift(-4) - d["time"]) == pd.Timedelta("24h")
    print(f"{g.nunique()} cyclones; {100 * (1 - closed.mean()):.0f} % of the 6-hourly points without a closed low")
    for name, (p, lat, lon) in pressures.items():
        rel = p - clim_at(d["time"], lat, lon)
        phi = sum(lat.groupby(g).shift(-k) for k in range(5)) / 5
        scale = np.sin(np.radians(60)) / np.sin(np.radians(phi.abs())) / 24
        rate = pd.DataFrame({"track_id": g, "classic": (p - p.groupby(g).shift(-4)) * scale,
                             "relative": (rel - rel.groupby(g).shift(-4)) * scale})[full]
        best = rate.groupby("track_id").max().reindex(g.unique())
        n = best["classic"].ge(1), best["relative"].ge(1)
        print(f"{name}: classic {n[0].sum()} ({100 * n[0].mean():.1f} %), relative {n[1].sum()} "
              f"({100 * n[1].mean():.1f} %), marked by both {(n[0] & n[1]).sum()}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["climatology", "year", "table"])
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--part", type=int, choices=range(4))
    ap.add_argument("--year", type=int)
    ap.add_argument("--details", type=Path)
    a = ap.parse_args()
    a.work.mkdir(parents=True, exist_ok=True)
    if a.step == "climatology":
        climatology(a.part, a.work)
    elif a.step == "year":
        year(a.year, a.details, a.work)
    else:
        table(a.work)


if __name__ == "__main__":
    main()
