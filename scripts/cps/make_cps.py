#!/usr/bin/env python3
"""Cyclone Phase Space of every cyclone of the catalogue (front CM-07).

Method: docs/cps.md, approved by Danilo on 2026-12-22. For each track, at 00, 03, ... 21 UTC:
500 km around the track position; motion from the track position 3 h before; ERA5 0.25 deg
heights of that exact hour (ARCO-ERA5, no key). B, VTL and VTU are stored as computed; the
running mean of 3 times and the class are added by `assemble`.

One day of ERA5 (8 times) is the unit of work: its values go to one parquet file, written
last and atomically, so a restarted run continues where it stopped.

Input: catalogue_points.parquet under --processed (default data/processed).
Outputs (under --out, default the same folder; nothing else is touched):
  cps_work/days/{YYYY}/{YYYYMMDD}.parquet   values as computed
  cps_work/progress.json, failed.jsonl      state of the run
  cps_sample_work/                          `sample` only
  catalogue_cps.parquet                     final table (`assemble`)
  cps_checks.json                           result of `check`

Usage (on Swell, env sacat312, extra `cps` installed):
  python scripts/cps/make_cps.py plan
  python scripts/cps/make_cps.py sample --days 24 --workers 2 --conns 4 --max-mb-s 20
  python scripts/cps/make_cps.py run --workers 2 --conns 4 --max-mb-s 20        (in tmux; resumes)
  python scripts/cps/make_cps.py progress
  python scripts/cps/make_cps.py assemble
  python scripts/cps/make_cps.py check --n-verify 40

Connections in use at one time: at most workers x conns, kept open and reused from day to day.
--max-mb-s limits the mean rate of the whole run. After --max-failures failed days in a row the run
stops by itself (network or server down) instead of trying every day that is left.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.cps import arco, classify, parameters as cps, smooth  # noqa: E402

STEP = pd.Timedelta(hours=smooth.STEP_HOURS)
PARAMS = ["B", "VTL", "VTU"]
COLS = ["track_id", "time", "lat", "lon", *PARAMS]
REACH = np.degrees(cps.RADIUS_KM / cps.EARTH_KM) + 0.5
# Outside these the check fails (wide limits: they catch errors, not rare cyclones).
PLAUSIBLE = {"B": 400.0, "VTL": 1500.0, "VTU": 1500.0}


def now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def targets(processed: Path) -> pd.DataFrame:
    """3-hourly times of every track, with the position 3 h before (missing at the start)."""
    p = pd.read_parquet(processed / "catalogue_points.parquet", columns=["track_id", "time", "lat", "lon"])
    if p.duplicated(["track_id", "time"]).any():
        raise SystemExit("repeated times inside a track")
    p = p[(p.time.dt.hour % int(smooth.STEP_HOURS) == 0) & (p.time.dt.minute == 0)]
    before = p.assign(time=p.time + STEP).rename(columns={"lat": "lat_prev", "lon": "lon_prev"})
    p = p.merge(before, on=["track_id", "time"], how="left", validate="one_to_one")
    p["day"] = p.time.dt.strftime("%Y%m%d")
    return p.sort_values(["time", "track_id"], ignore_index=True)


def day_file(work: Path, day: str) -> Path:
    return work / "days" / day[:4] / f"{day}.parquet"


def write_parquet(d: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}")
    d.to_parquet(tmp, index=False)
    tmp.replace(path)


def values(z: np.ndarray, lat: np.ndarray, r) -> dict[str, float]:
    move = cps.motion(r.lat_prev, r.lon_prev, r.lat, r.lon) if np.isfinite(r.lat_prev) else None
    return cps.parameters(*arco.cut(z, lat, r.lat, r.lon, cps.RADIUS_KM), r.lat, r.lon, move)


_SESSION = None


def session_of_worker(conns: int):
    """One session per process, so that the connections are reused by all its days."""
    global _SESSION
    if _SESSION is None:
        import requests

        _SESSION = requests.Session()
        _SESSION.mount("https://", requests.adapters.HTTPAdapter(pool_connections=1, pool_maxsize=conns, pool_block=True))
    return _SESSION


def do_day(d: pd.DataFrame, path: Path, conns: int, mb_s: float | None = None) -> dict:
    """One day; `mb_s` is the highest mean rate of this worker."""
    session = session_of_worker(conns)
    t0, nbytes, read_s, rows = time.time(), 0, 0.0, []
    for t, g in d.groupby("time"):
        t1 = time.time()
        z, lat, n = arco.read_rows(t.to_pydatetime(), max(g.lat.min() - REACH, -90), min(g.lat.max() + REACH, 90), session, conns)
        read_s += time.time() - t1
        nbytes += n
        rows += [{"track_id": r.track_id, "time": t, "lat": r.lat, "lon": r.lon, **values(z, lat, r)}
                 for r in g.itertuples()]
        if mb_s:
            time.sleep(max(0.0, nbytes / (mb_s * 1e6) - (time.time() - t0)))
    write_parquet(pd.DataFrame(rows, columns=COLS), path)
    return {"times": d.time.nunique(), "points": len(rows), "bytes": nbytes, "read_s": read_s, "s": time.time() - t0}


def walk(todo: dict[str, pd.DataFrame], total: int, work: Path, a: argparse.Namespace) -> list[dict]:
    work.mkdir(parents=True, exist_ok=True)
    done0, t0, recs, failed, in_a_row = total - len(todo), time.time(), [], 0, 0
    mb_s = a.max_mb_s / a.workers if a.max_mb_s else None
    print(f"{total} days, {done0} already done, {len(todo)} to do", flush=True)
    with ProcessPoolExecutor(a.workers) as ex:
        jobs = {ex.submit(do_day, d, day_file(work, day), a.conns, mb_s): day for day, d in todo.items()}
        for n, job in enumerate(as_completed(jobs), 1):
            try:
                recs.append(job.result())
                in_a_row = 0
            except Exception as e:  # noqa: BLE001 - recorded, retried by the next run
                failed += 1
                in_a_row += 1
                with open(work / "failed.jsonl", "a") as f:
                    f.write(json.dumps({"day": jobs[job], "error": repr(e), "trace": traceback.format_exc(limit=3), "at": now_iso()}) + "\n")
                print(f"{jobs[job]}: FAILED {e!r}", flush=True)
            el = time.time() - t0
            prog = {"days": total, "done": done0 + len(recs), "left": len(todo) - n, "failed_now": failed,
                    "MB_s": round(sum(r["bytes"] for r in recs) / el / 1e6, 1),
                    "eta_hours": round((len(todo) - n) * el / n / 3600, 2), "last_day": jobs[job], "at": now_iso()}
            (work / "progress.json").write_text(json.dumps(prog) + "\n")
            if n == 1 or n % a.log_every == 0 or n == len(todo):
                print("progress " + json.dumps(prog), flush=True)
            if in_a_row >= a.max_failures:
                print(f"STOPPED: {in_a_row} days failed in a row; run again when the source answers", flush=True)
                ex.shutdown(wait=True, cancel_futures=True)
                break
    return recs


def cmd_plan(a) -> None:
    d = targets(a.processed)
    print(json.dumps({"tracks": int(d.track_id.nunique()), "points": len(d), "times": int(d.time.nunique()),
                      "days": int(d.day.nunique()), "first": str(d.time.min()), "last": str(d.time.max()),
                      "without_previous_position": int(d.lat_prev.isna().sum()),
                      "lat": [float(d.lat.min()), float(d.lat.max())],
                      "tracks_crossing_180": int(d[(d.lon - d.lon_prev).abs() > 180].track_id.nunique()),
                      "read_estimate_TB": round(d.time.nunique() * 13e6 / 1e12, 2)}, indent=1))


def cmd_sample(a) -> None:
    """Days spread over the period, in a separate folder: rate, projection and exactness."""
    d = targets(a.processed)
    days = sorted(d.day.unique())
    pick = sorted({days[int(i)] for i in np.linspace(0, len(days) - 1, a.days).round()})
    work = a.out / "cps_sample_work"
    t0 = time.time()
    recs = walk({k: g for k, g in d[d.day.isin(pick)].groupby("day") if not day_file(work, k).exists()}, len(pick), work, a)
    if not recs:
        raise SystemExit("sample: no new day done (remove cps_sample_work to repeat it)")
    el = time.time() - t0
    n_t = sum(r["times"] for r in recs)
    out = {"days": pick, "times": n_t, "points": sum(r["points"] for r in recs), "workers": a.workers, "conns": a.conns, "max_mb_s": a.max_mb_s,
           "MB_per_time": round(sum(r["bytes"] for r in recs) / n_t / 1e6, 1),
           "MB_s": round(sum(r["bytes"] for r in recs) / el / 1e6, 1),
           "s_per_time_read": round(sum(r["read_s"] for r in recs) / n_t, 2),
           "s_per_time_total": round(sum(r["s"] for r in recs) / n_t, 2),
           "projection": {"times": int(d.time.nunique()),
                          "read_TB": round(d.time.nunique() * sum(r["bytes"] for r in recs) / n_t / 1e12, 2),
                          "hours": round(d.time.nunique() * el / n_t / 3600, 1)},
           "verify": verify(pd.concat([pd.read_parquet(day_file(work, k)) for k in pick if day_file(work, k).exists()]), d, a.n_verify, a.seed),
           "at": now_iso()}
    (work / "sample_run.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


def cmd_run(a) -> None:
    d = targets(a.processed)
    work = a.out / "cps_work"
    groups = {k: g for k, g in d.groupby("day")}
    walk({k: g for k, g in groups.items() if not day_file(work, k).exists()}, len(groups), work, a)
    left = sum(not day_file(work, k).exists() for k in groups)
    print(f"days missing: {left}" + (" (run again to retry them)" if left else ""))
    sys.exit(1 if left else 0)


def cmd_progress(a) -> None:
    p = a.out / "cps_work" / "progress.json"
    print(p.read_text() if p.exists() else "no run yet")


def cmd_assemble(a) -> None:
    """All days in one table, with the running mean and the class of each time."""
    d = targets(a.processed)
    files = [day_file(a.out / "cps_work", k) for k in sorted(d.day.unique())]
    missing = [f.name for f in files if not f.exists()]
    if missing:
        raise SystemExit(f"{len(missing)} days missing, e.g. {missing[:3]}: finish the run first")
    v = pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)
    if len(v) != len(d) or v.duplicated(["track_id", "time"]).any():
        raise SystemExit(f"{len(v)} rows for {len(d)} expected times")
    v = v.sort_values(["track_id", "time"], ignore_index=True)
    gap = v.time.diff().where(v.track_id == v.track_id.shift())
    if (gap.dropna() != STEP).any():
        raise SystemExit("a track is not 3-hourly: the running mean would not span 6 h")
    for p in PARAMS:
        v[f"{p}_mean3"] = v.groupby("track_id", sort=False)[p].transform(lambda s: smooth.running_mean(list(s)))
    v["cps_class"] = [classify.label(dict(zip(PARAMS, x))) for x in v[[f"{p}_mean3" for p in PARAMS]].to_numpy()]
    write_parquet(v, a.out / "catalogue_cps.parquet")
    print(f"{len(v)} times of {v.track_id.nunique()} tracks -> catalogue_cps.parquet")
    print(v.cps_class.value_counts(dropna=False).to_string())


def verify(v: pd.DataFrame, d: pd.DataFrame, n: int, seed: int) -> dict:
    """Recompute random points from the whole global field, read another way."""
    s = v.sample(min(n, len(v)), random_state=seed).merge(d[["track_id", "time", "lat_prev", "lon_prev"]], on=["track_id", "time"])
    worst = 0.0
    for t, g in s.groupby("time"):
        z = arco.read_global(t.to_pydatetime())
        for r in g.itertuples():
            x = values(z, 90 - np.arange(arco.NLAT) * 0.25, r)
            for k in PARAMS:
                same = np.isnan(x[k]) and np.isnan(getattr(r, k))
                worst = max(worst, 0.0 if same else abs(x[k] - getattr(r, k)) if np.isfinite(x[k] - getattr(r, k)) else np.inf)
    return {"points": len(s), "max_abs_difference": worst, "pass": bool(len(s) and worst < 1e-6)}


def cmd_check(a) -> None:
    d = targets(a.processed)
    v = pd.read_parquet(a.out / "catalogue_cps.parquet")
    k = d[["track_id", "time", "lat_prev"]].merge(v[["track_id", "time", "B"]], on=["track_id", "time"], how="outer", indicator=True)
    out = {"rows": len(v), "tracks": int(v.track_id.nunique()), "every_time_present": bool((k._merge == "both").all()),
           "missing_VT": int(v[["VTL", "VTU"]].isna().any(axis=1).sum()),
           "missing_B": int(v.B.isna().sum()), "missing_B_without_previous_position": int((k.B.isna() & k.lat_prev.isna()).sum()),
           "outside_plausible": {p: int((v[p].abs() > m).sum()) for p, m in PLAUSIBLE.items()},
           "ranges": {p: [float(v[p].min()), float(v[p].max())] for p in PARAMS},
           "classes": {str(c): int(n) for c, n in v.cps_class.value_counts(dropna=False).items()},
           "verify": verify(v[COLS], d, a.n_verify, a.seed), "at": now_iso()}
    out["pass"] = bool(out["every_time_present"] and out["missing_VT"] == 0 and not any(out["outside_plausible"].values()) and out["verify"]["pass"])
    (a.out / "cps_checks.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))
    sys.exit(0 if out["pass"] else 1)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["plan", "sample", "run", "progress", "assemble", "check"])
    ap.add_argument("--processed", type=Path, default=data_root() / "processed")
    ap.add_argument("--out", type=Path, help="folder of the outputs (default: --processed)")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--conns", type=int, default=4)
    ap.add_argument("--max-mb-s", type=float, help="highest mean read rate of the whole run (default: no limit)")
    ap.add_argument("--max-failures", type=int, default=8, help="stop after this many failed days in a row")
    ap.add_argument("--days", type=int, default=24)
    ap.add_argument("--n-verify", type=int, default=12)
    ap.add_argument("--seed", type=int, default=20261222)
    ap.add_argument("--log-every", type=int, default=50)
    a = ap.parse_args()
    a.out = a.out or a.processed
    {"plan": cmd_plan, "sample": cmd_sample, "run": cmd_run, "progress": cmd_progress,
     "assemble": cmd_assemble, "check": cmd_check}[a.command](a)


if __name__ == "__main__":
    main()
