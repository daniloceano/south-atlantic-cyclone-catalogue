"""Explosive deepening of every cyclone of the catalogue build (front CM-08, docs/explosive.md).

Reads catalogue_points.parquet; no download except in `verify`. Writes next to it:
  catalogue_explosive.parquet   one row per cyclone (src/sacatalogue/explosive.py)
  explosive_log.json            inputs (sha256), code, counts, sensitivity

  python make_explosive.py run --processed DIR
  python make_explosive.py verify --processed DIR --points 300     columns against ERA5 (about 2 GB)
  python make_explosive.py doubtful --processed DIR                flagged cyclones measured again (about 4 GB)
  python make_explosive.py compare --processed DIR                 counts as in published climatologies

  python make_explosive.py final --processed DIR                   the product: catalogue_explosive_final.parquet

`final` measures again every window of 1 or more whose pressure changes meaning (several GB of ERA5; what was
read is kept in explosive_remeasured.csv, so it can be started again). It is the class shown on the site.
`doubtful` writes explosive_doubtful.parquet and `compare` explosive_compare.json; neither changes the class of `run`.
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
from sacatalogue.paths import data_root  # noqa: E402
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


def doubtful(processed: Path) -> None:
    """Flagged explosive cyclones: both ends of the window measured in the same way, from ERA5.

    `rate_centre`: pressure at the vorticity centre at both ends. `rate_min5`: lowest pressure within
    5 deg at both ends (may take a neighbouring low). `confirmed`: `rate_centre` is 1 or more too.
    """
    from era5_surface import angular_distance, read_field

    d = pd.read_parquet(processed / "catalogue_explosive.parquet")
    d = d[d["explosive"].fillna(False).astype(bool) & d["pressure_changes_meaning"].fillna(False).astype(bool)]
    points = pd.read_parquet(processed / "catalogue_points.parquet", columns=["track_id", "time", "lon", "lat"])
    clim = ex.load_climatology()
    ends = pd.concat([d[["track_id", c]].rename(columns={c: "time"}).assign(end=c) for c in ("window_start", "window_end")])
    ends = ends.merge(points, on=["track_id", "time"], how="left", validate="one_to_one")
    if ends["lat"].isna().any():
        raise ValueError("window ends without a track point")

    def one(item):
        t, group = item
        p = read_field("mean_sea_level_pressure", t) / 100
        rows = []
        for r in group.itertuples():
            a = angular_distance(r.lat, r.lon)
            near = np.where(a <= 5, p, np.inf)
            j, i = np.unravel_index(near.argmin(), near.shape)
            rows.append((r.track_id, r.end, p.flat[a.argmin()], near[j, i], 90 - j * 0.25, i * 0.25))
        return rows

    with ThreadPoolExecutor(4) as pool:
        rows = [r for part in pool.map(one, ends.groupby("time")) for r in part]
    ends = ends.merge(pd.DataFrame(rows, columns=["track_id", "end", "centre", "min5", "lat5", "lon5"]), on=["track_id", "end"])
    ends["x_centre"] = ends["centre"] - ex.climatological_pressure(clim, ends["time"], ends["lat"], ends["lon"])
    ends["x_min5"] = ends["min5"] - ex.climatological_pressure(clim, ends["time"], ends["lat5"], ends["lon5"])
    w = ends.pivot(index="track_id", columns="end", values=["x_centre", "x_min5"])
    out = d.set_index("track_id")[["rate_relative", "window_start", "mean_lat", "closed_start"]]
    scale = np.sin(np.radians(60)) / np.sin(np.radians(out["mean_lat"].abs())) / ex.WINDOW_H
    for k in ("centre", "min5"):
        out[f"rate_{k}"] = (w[f"x_{k}", "window_start"] - w[f"x_{k}", "window_end"]) * scale
    out["confirmed"] = out["rate_centre"].ge(1)
    out.reset_index().to_parquet(processed / "explosive_doubtful.parquet", index=False)
    print(json.dumps({"flagged": len(out), "low_missing_at_start": int((~out["closed_start"].astype(bool)).sum()),
                      "confirmed": int(out["confirmed"].sum()), "min5_1_or_more": int(out["rate_min5"].ge(1).sum()),
                      "neither": int((out["rate_centre"].lt(1) & out["rate_min5"].lt(1)).sum()),
                      "rate_minus_rate_centre": (out["rate_relative"] - out["rate_centre"]).describe().round(3).to_dict()}, indent=1))


def final(processed: Path) -> None:
    """Class with windows measured in one way only (decision of D. Couto de Souza, 2026-12-22)."""
    from era5_surface import angular_distance, read_field

    source = processed / "catalogue_points.parquet"
    points = pd.read_parquet(source, columns=COLUMNS).sort_values(["track_id", "time"], kind="stable")
    clim = ex.load_climatology()
    rates = ex.deepening_rates(points, clim)
    need = ex.to_remeasure(rates)
    place = points.set_index(["track_id", "time"])[["lon", "lat"]]
    ends = pd.concat([need[["track_id", "start"]].rename(columns={"start": "time"}),
                      need[["track_id"]].assign(time=need["start"] + pd.Timedelta(hours=ex.WINDOW_H))])
    ends = ends.drop_duplicates().join(place, on=["track_id", "time"])
    if ends["lat"].isna().any():
        raise ValueError("window ends without a track point")
    kept = processed / "explosive_remeasured.csv"
    done = pd.read_csv(kept, parse_dates=["time"]) if kept.exists() else pd.DataFrame(columns=["track_id", "time", "centre"])
    left = ends[~pd.MultiIndex.from_frame(ends[["track_id", "time"]]).isin(pd.MultiIndex.from_frame(done[["track_id", "time"]]))]
    print(f"{len(need)} windows to measure again, {len(left)} positions to read in {left['time'].nunique()} hours", flush=True)

    def one(item):
        t, group = item
        p = read_field("mean_sea_level_pressure", t) / 100
        return [(r.track_id, t, float(p.flat[angular_distance(r.lat, r.lon).argmin()])) for r in group.itertuples()]

    groups = list(left.groupby("time"))
    with ThreadPoolExecutor(4) as pool:
        for i in range(0, len(groups), 200):
            part = pd.DataFrame([r for g in pool.map(one, groups[i:i + 200]) for r in g], columns=["track_id", "time", "centre"])
            part.to_csv(kept, mode="a", header=not kept.exists(), index=False)
            print(f"{min(i + 200, len(groups))} of {len(groups)} hours", flush=True)
    ends = ends.merge(pd.read_csv(kept, parse_dates=["time"]), on=["track_id", "time"], how="left", validate="one_to_one")
    ends["excess"] = ends["centre"] - ex.climatological_pressure(clim, ends["time"], ends["lat"], ends["lon"])
    excess = ends.set_index(["track_id", "time"])["excess"]
    again = need[["track_id", "start"]].copy()
    first = excess.reindex(pd.MultiIndex.from_frame(again)).to_numpy()
    last = excess.reindex(pd.MultiIndex.from_arrays([again["track_id"], again["start"] + pd.Timedelta(hours=ex.WINDOW_H)])).to_numpy()
    scale = np.sin(np.radians(60)) / np.sin(np.radians(need["mean_lat"].abs().to_numpy())) / ex.WINDOW_H
    again["rate_centre"] = (first - last) * scale
    d = ex.final_class(rates, again, points["track_id"].unique())
    out = processed / "catalogue_explosive_final.parquet"
    d.to_parquet(out.with_suffix(".tmp"), index=False)
    out.with_suffix(".tmp").rename(out)

    e = d[d["explosive"].fillna(False).astype(bool)]
    mid = e["window_start"] + pd.Timedelta(hours=ex.WINDOW_H // 2)
    log = {"made_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "code": git_state(),
           "input": {"points_sha256": sha256_of(source), "climatology_sha256": sha256_of(ex.CLIMATOLOGY)},
           "output_sha256": sha256_of(out), "cyclones": len(d), "without_24h_window": int(d["explosive"].isna().sum()),
           "windows_measured_again": len(need), "explosive": len(e), "basis": e["basis"].value_counts().to_dict(),
           "class_without_rate": int((d["explosive"].notna() & d["rate"].isna()).sum()),
           "explosive_by_month": mid.dt.month.value_counts().sort_index().to_dict()}
    before = processed / "explosive_doubtful.parquet"
    if before.exists():
        b = pd.read_parquet(before, columns=["track_id", "confirmed"])
        lost = b.loc[~b["confirmed"], "track_id"]
        log["not_confirmed_before"] = {"cyclones": len(lost), "explosive_in_another_window": int(lost.isin(e["track_id"]).sum())}
    (processed / "explosive_final_log.json").write_text(json.dumps(log, indent=1, default=str) + "\n")
    print(json.dumps(log, indent=1, default=str))


def compare(processed: Path) -> None:
    """Counts closer to the conventions of Lim and Simmonds (2002) and Andrade et al. (2024)."""
    points = pd.read_parquet(processed / "catalogue_points.parquet", columns=COLUMNS).sort_values(
        ["track_id", "time"], kind="stable")
    rates = ex.deepening_rates(points, ex.load_climatology())
    rates = rates.merge(points[["track_id", "time", "lon", "lat"]], left_on=["track_id", "start"], right_on=["track_id", "time"])
    box = rates["lat"].between(-60, -15) & rates["lon"].between(-75, -10) & rates["start"].dt.year.between(2010, 2020)
    inside = (points["lat"].between(-60, -15) & points["lon"].between(-75, -10) & points["time"].dt.year.between(2010, 2020))
    closed = rates["closed_start"] & rates["closed_end"]
    midnight = rates["start"].dt.hour.eq(0)
    out = {"andrade_box_2010_2020": {"cyclones_with_a_point_inside": int(points.loc[inside, "track_id"].nunique())}}
    for name in ("relative", "classic"):
        on = rates[f"rate_{name}"].ge(1)
        n = lambda m: int(rates.loc[m, "track_id"].nunique())  # noqa: E731
        out[name] = {"all": n(on), "windows_from_00_utc": n(on & midnight), "closed_low_at_both_ends": n(on & closed),
                     "closed_low_at_both_ends_from_00_utc": n(on & closed & midnight),
                     "andrade_box": n(on & box), "andrade_box_closed_low_at_both_ends": n(on & box & closed)}
    (processed / "explosive_compare.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("step", choices=["run", "verify", "doubtful", "compare", "final"])
    a.add_argument("--processed", type=Path, default=data_root() / "processed")
    a.add_argument("--points", type=int, default=300)
    a = a.parse_args()
    if a.step == "verify":
        verify(a.processed, a.points)
    else:
        {"run": run, "doubtful": doubtful, "compare": compare, "final": final}[a.step](a.processed)
