"""Explosive deepening of every cyclone of the catalogue build (front CM-08, docs/explosive.md).

Reads catalogue_points.parquet; no download except in `verify`. Writes next to it:
  catalogue_explosive.parquet   one row per cyclone (src/sacatalogue/explosive.py)
  explosive_log.json            inputs (sha256), code, counts, sensitivity

  python make_explosive.py run --processed DIR
  python make_explosive.py verify --processed DIR --points 300     columns against ERA5 (about 2 GB)
"""
import argparse
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "src"), str(ROOT / "scripts")]
from build_catalogue import git_state, sha256_of  # noqa: E402
from sacatalogue import explosive as ex  # noqa: E402

COLUMNS = ["track_id", "time", "lon", "lat", "mslp", "mslp_lon_source", "mslp_lat_source"]


def summary(d: pd.DataFrame) -> dict:
    e = d[d["explosive"].fillna(False).astype(bool)]
    mid = e["window_start"] + pd.Timedelta(hours=ex.WINDOW_H // 2)
    return {"cyclones": len(d), "without_24h_window": int(d["explosive"].isna().sum()), "explosive": len(e),
            "explosive_changing_meaning": int(e["pressure_changes_meaning"].sum()),
            "explosive_by_month": mid.dt.month.value_counts().sort_index().to_dict(),
            "explosive_by_year": mid.dt.year.value_counts().sort_index().to_dict(),
            "classic_rate_1_or_more": int(d["rate_classic_max"].ge(1).sum()),
            "both": int((d["rate_classic_max"].ge(1) & d["rate_relative"].ge(1)).sum()),
            "relative_rate_between_0.9_and_1.1": int(d["rate_relative"].between(0.9, 1.1).sum())}


def run(processed: Path) -> None:
    source = processed / "catalogue_points.parquet"
    points = pd.read_parquet(source, columns=COLUMNS).sort_values(["track_id", "time"], kind="stable")
    clim = ex.load_climatology()
    d = ex.classify(points, clim)
    out = processed / "catalogue_explosive.parquet"
    tmp = out.with_suffix(".tmp")
    d.to_parquet(tmp, index=False)
    tmp.rename(out)

    log = {"made_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "code": git_state(),
           "input": {"points_sha256": sha256_of(source), "climatology_sha256": sha256_of(ex.CLIMATOLOGY)},
           "output_sha256": sha256_of(out), "result": summary(d)}
    # Sensitivity: windows at every hour instead of every 6 h.
    log["hourly_windows"] = summary(ex.classify(points, clim, step_h=1))
    # Comparison group: starting box and period of Andrade et al. (2024), 15-60 S, 75-10 W, 2010-2020.
    e = d[d["explosive"].fillna(False).astype(bool)].merge(
        points[["track_id", "time", "lon", "lat"]], left_on=["track_id", "window_start"], right_on=["track_id", "time"])
    box = e["lat"].between(-60, -15) & e["lon"].between(-75, -10) & e["window_start"].dt.year.between(2010, 2020)
    log["explosive_starting_in_andrade_box_2010_2020"] = {
        "relative": int(box.sum()), "by_month": e.loc[box, "window_start"].dt.month.value_counts().sort_index().to_dict()}
    cyc = pd.read_parquet(processed / "catalogue_cyclones.parquet", columns=["track_id", "genesis_region"]).merge(d)
    cyc["genesis_region"] = cyc["genesis_region"].fillna("none")
    log["by_genesis_region"] = {k: {"cyclones": len(g), "explosive": int(g["explosive"].sum())}
                                for k, g in cyc.groupby("genesis_region")}
    top = d.nlargest(15, "rate_relative")
    log["fastest"] = json.loads(top.to_json(orient="records", date_format="iso"))
    (processed / "explosive_log.json").write_text(json.dumps(log, indent=1, default=str) + "\n")
    print(json.dumps(log, indent=1, default=str))


def verify(processed: Path, n: int) -> None:
    from era5_surface import angular_distance, read_field

    points = pd.read_parquet(processed / "catalogue_points.parquet", columns=[*COLUMNS, "wind10"])
    sample = points.iloc[np.sort(np.random.default_rng(20261222).choice(len(points), n, replace=False))]

    def one(r):
        p, u, v = (read_field(k, r.time) for k in
                   ("mean_sea_level_pressure", "10m_u_component_of_wind", "10m_v_component_of_wind"))
        p, d = p / 100, angular_distance(r.lat, r.lon)
        closed = r.mslp_lon_source != ex.MISSING
        at = angular_distance(r.mslp_lat_source, r.mslp_lon_source) if closed else d
        return {"track_id": r.track_id, "time": r.time, "closed": closed,
                "mslp_minus_era5": r.mslp - p.flat[at.argmin()], "deg_to_centre": at.flat[d.argmin()],
                "mslp_minus_lowest_5deg": r.mslp - p[d <= 5].min(),
                "wind10_minus_era5_6deg": r.wind10 - np.hypot(u, v)[d <= 6].max()}

    with ThreadPoolExecutor(8) as pool:
        t = pd.DataFrame(pool.map(one, sample.itertuples()))
    t.to_csv(processed / "explosive_verify.csv", index=False)
    pd.set_option("display.width", 200)
    for closed, g in t.groupby("closed"):
        print(f"\nminimum {'given' if closed else '= -999'}: {len(g)} points")
        print(g.drop(columns=["track_id", "time", "closed"]).describe(percentiles=[.05, .5, .95]).T.round(3).to_string())


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=["run", "verify"])
    a.add_argument("--processed", type=Path, default=ROOT / "data/processed")
    a.add_argument("--points", type=int, default=300)
    a = a.parse_args()
    run(a.processed) if a.step == "run" else verify(a.processed, a.points)
