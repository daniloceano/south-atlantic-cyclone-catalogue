#!/usr/bin/env python3
"""Wind (0.25°), wave (0.5°) and sea surface temperature stores for the site (front CM-14).

Stores, fields, grid and file format: ``sacatalogue.era5.ocean`` and ``docs/ocean-fields.md``.
Reads the public ARCO-ERA5 copy over HTTPS: no key, no CDS.

  python scripts/era5/make_ocean_fields.py plan
  python scripts/era5/make_ocean_fields.py sample --store waves --n-times 40
  python scripts/era5/make_ocean_fields.py run --store wind025 --conns 2 --max-mb-s 10   (tmux; resumes)
  python scripts/era5/make_ocean_fields.py run --store waves --fields te   (only these fields of the store)
  python scripts/era5/make_ocean_fields.py static --store waves
  python scripts/era5/make_ocean_fields.py progress
  python scripts/era5/make_ocean_fields.py check --store wind025
  python scripts/era5/make_ocean_fields.py verify --store wind025 --n-times 30
  python scripts/era5/make_ocean_fields.py climatology --store wind025
  python scripts/era5/make_ocean_fields.py wind-local --wind-files 'DIR/{var}_{year}_{month:02d}.nc' --compare 24
  python scripts/era5/make_ocean_fields.py wind-local --wind-files 'DIR/{var}_{year}_{month:02d}.nc'
  python scripts/era5/make_ocean_fields.py passage --store wind025 --points PATH/catalogue_points.parquet

``wind-local`` makes ``wind025`` from monthly u10 and v10 files already on disk instead of
downloading it; with ``--compare N`` it only compares N times with the public copy.

Outputs under ``--processed`` (default ``data/processed``):

  {store}/{field}/{YYYY}/{YYYYMMDDHH}.i16.gz   one file per field and time
  {store}/static/{field}.i16.gz                ``static``: fields that do not change (depth)
  {store}/meta.json                            grid, fields, encoding, times, source
  {store}/climatology/…                        percentiles (wind025 ws10, waves hs) or
                                               daily mean (sst), and climatology/meta.json
  passage/{store}/{YYYY}.npz                   ``passage``: strongest value and durations of
                                               each cyclone (docs/ocean-fields.md)
  ocean_work/{store}/                          progress.json, failed.jsonl, stats.jsonl
  ocean_checks.json                            results of ``check`` and ``verify``
  ocean_sample/                                ``sample`` only

A time is done when the files of all its fields exist (they are written atomically), so a
restarted run continues where it stopped. ``--start``/``--end`` (YYYY-MM-DD) replace the
range read from ``catalogue_points.parquet``.
"""

from __future__ import annotations

import argparse
import io
import json
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.era5 import local_wind as lw  # noqa: E402
from sacatalogue.era5 import ocean as oc  # noqa: E402
from sacatalogue.era5 import passage as ps  # noqa: E402
from sacatalogue.era5.encoding import FORMAT, NODATA, write_atomic  # noqa: E402

PERCENTILES = [90, 95, 99]
PERCENTILE_FIELD = {"wind025": "ws10", "waves": "hs"}
_local = threading.local()


def now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def session():
    if not hasattr(_local, "s"):
        import requests
        _local.s = requests.Session()
        _local.s.headers["User-Agent"] = "sacatalogue-era5"
    return _local.s


def time_range(args) -> tuple[datetime, datetime]:
    if args.start and args.end:
        return datetime.fromisoformat(args.start), datetime.fromisoformat(args.end)
    import pandas as pd
    t = pd.read_parquet(args.processed / "catalogue_points.parquet", columns=["time"])["time"]
    return pd.Timestamp(t.min()).to_pydatetime(), pd.Timestamp(t.max()).to_pydatetime()


def stores(args) -> list[str]:
    return [args.store] if args.store else list(oc.STORES)


def one_store(args) -> str:
    if not args.store:
        raise SystemExit(f"{args.command}: --store is required")
    return args.store


def names_of(args, store: str) -> list[str]:
    """Fields of the store to work on: ``--fields``, or all."""
    known = oc.STORES[store]["fields"]
    if wrong := [k for k in args.fields or [] if k not in known]:
        raise SystemExit(f"{store} has no field {', '.join(wrong)} (it has {', '.join(known)})")
    return args.fields or list(known)


def field_meta(f: dict) -> dict:
    return {"label": f["label"], "units": f["units"], "offset": f["offset"], "step": f["step"],
            "nodata": NODATA, "source_variable": f["var"], "level_hPa": None}


def write_meta(out: Path, store: str, ts: list[datetime], source: dict | None = None) -> None:
    s = oc.STORES[store]
    meta = {
        "format": FORMAT, "path": f"{store}/{{field}}/{{YYYY}}/{{YYYYMMDDHH}}.i16.gz",
        "time": {"start": f"{ts[0]:%Y-%m-%dT%H:%M:%S}", "end": f"{ts[-1]:%Y-%m-%dT%H:%M:%S}",
                 "step_hours": s["step_hours"]},
        "grid": oc.grid_meta(store),
        "fields": {k: field_meta(f) for k, f in s["fields"].items()},
        "decode": "gzip; int16 little-endian rows x cols; per row cumulative sum modulo 2^16; "
                  "value = offset + step * code; code -32768 = no data",
        "source": source or {"store": f"gs://{oc.BUCKET}/{oc.SOURCES[s['source']]['name']}", "registry_key": "era5_arco_0p25_ocean"},
        "generated_by": "scripts/era5/make_ocean_fields.py", "generated_at": now_iso()}
    if "static" in s:
        meta["static"] = {k: field_meta(f) for k, f in s["static"].items()}
    write_atomic(out / store / "meta.json", (json.dumps(meta, indent=1) + "\n").encode())


def process_time(store: str, t: datetime, out: Path, limit: oc.RateLimit, names: list[str]) -> dict:
    rec = {"time": f"{t:%Y%m%d%H}", "read": 0, "fields": {}}
    for name in names:
        f = oc.STORES[store]["fields"][name]
        p = out / oc.rel_path(store, name, t)
        if p.exists():
            continue
        src, n = oc.read_domain(oc.STORES[store]["source"], f["var"], t, session(), limit)
        v = oc.cut(src, store, name)
        codes, clipped = oc.encode(v, f["offset"], f["step"])
        body = oc.pack(codes)
        write_atomic(p, body)
        rec["read"] += n
        rec["fields"][name] = {"bytes": len(body), "clipped": clipped, "nodata": int((codes == NODATA).sum()),
                               "min": round(float(np.nanmin(v)), 3), "max": round(float(np.nanmax(v)), 3)}
    return rec


def is_done(out: Path, store: str, t: datetime, names: list[str] | None = None) -> bool:
    return all((out / oc.rel_path(store, k, t)).exists() for k in names or oc.STORES[store]["fields"])


def walk(args, store: str, ts: list[datetime], out: Path, work: Path) -> list[dict]:
    """Download, pack and write the missing times; returns their records."""
    work.mkdir(parents=True, exist_ok=True)
    names = names_of(args, store)
    todo = [t for t in ts if not is_done(out, store, t, names)]
    print(f"{store}: {len(ts)} times, {len(ts) - len(todo)} done, {len(todo)} to do", flush=True)
    limit = oc.RateLimit(args.max_mb_s)
    t_run, recs, read, failed = time.time(), [], 0, 0

    def job(t):
        try:
            return process_time(store, t, out, limit, names)
        except Exception as e:  # noqa: BLE001 — recorded, retried by the next run
            return {"time": f"{t:%Y%m%d%H}", "error": repr(e), "at": now_iso()}

    with ThreadPoolExecutor(args.conns) as ex, open(work / "stats.jsonl", "a") as fs, \
            open(work / "failed.jsonl", "a") as ff:
        for n, rec in enumerate(ex.map(job, todo), 1):
            if "error" in rec:
                failed += 1
                ff.write(json.dumps(rec) + "\n")
                ff.flush()
            else:
                recs.append(rec)
                read += rec["read"]
                fs.write(json.dumps(rec) + "\n")
            if n % args.log_every == 0 or n == len(todo):
                el = time.time() - t_run
                p = {"store": store, "times": len(ts), "done": len(ts) - len(todo) + n - failed,
                     "failed": failed, "left": len(todo) - n, "MB_s": round(read / el / 1e6, 1),
                     "eta_hours": round((len(todo) - n) * el / n / 3600, 2), "last_time": rec["time"],
                     "at": now_iso()}
                write_atomic(work / "progress.json", (json.dumps(p) + "\n").encode())
                print("progress " + json.dumps(p), flush=True)
    return recs


def verify_times(store: str, ts: list[datetime], out: Path, limit: oc.RateLimit, extra: float = 0.0,
                 names: list[str] | None = None) -> dict:
    """Read times again from the source; stored values must be within step/2 (+ ``extra``) of it."""
    g = oc.grid_meta(store)
    worst: dict[str, float] = {}
    missing, mask = [], 0
    fields = {k: f for k, f in oc.STORES[store]["fields"].items() if k in (names or oc.STORES[store]["fields"])}
    for t in ts:
        for name, f in fields.items():
            p = out / oc.rel_path(store, name, t)
            if not p.exists():
                missing.append(str(p.relative_to(out)))
                continue
            src = oc.cut(oc.read_domain(oc.STORES[store]["source"], f["var"], t, session(), limit)[0], store, name)
            got = oc.decode(oc.unpack(p.read_bytes(), g["rows"], g["cols"]), f["offset"], f["step"])
            mask += int((np.isnan(src) != np.isnan(got)).sum())
            worst[name] = max(worst.get(name, 0.0), float(np.nanmax(np.abs(src - got))))
    allowed = {k: f["step"] / 2 + extra for k, f in fields.items()}
    ok = bool(worst) and not missing and not mask and all(worst[k] <= allowed[k] + 1e-6 for k in worst)
    return {"pass": ok, "times": len(ts), "missing": missing[:20], "nodata_mismatch": mask,
            "max_abs_error": worst, "allowed": allowed, "at": now_iso()}


def save_check(args, store: str, key: str, res: dict) -> None:
    p = args.processed / "ocean_checks.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    d = json.loads(p.read_text()) if p.exists() else {}
    d.setdefault(store, {})[key] = res
    p.write_text(json.dumps(d, indent=1) + "\n")
    print(json.dumps(res, indent=1))
    if not res["pass"]:
        sys.exit(1)


# --------------------------------------------------------------------------- commands

def cmd_plan(args):
    t0, t1 = time_range(args)
    for s in stores(args):
        ts = oc.times(s, t0, t1)
        print(json.dumps({"store": s, "start": ts[0].isoformat(), "end": ts[-1].isoformat(), "times": len(ts),
                          "files": len(ts) * len(oc.STORES[s]["fields"])}))


def cmd_sample(args):
    """Times spread over the range, in a separate folder: rate, sizes, error, wave grid."""
    t0, t1 = time_range(args)
    out = args.processed / "ocean_sample"
    for s in stores(args):
        ts = oc.times(s, t0, t1)
        pick = [ts[i] for i in np.unique(np.linspace(0, len(ts) - 1, args.n_times).round().astype(int))]
        write_meta(out, s, ts)
        t_run = time.time()
        recs = walk(args, s, pick, out, out / "work" / s)
        el = time.time() - t_run
        if not recs:
            raise SystemExit("sample: nothing new was read (delete ocean_sample/ to repeat it)")
        n = len(recs)
        kb = {k: round(sum(r["fields"][k]["bytes"] for r in recs if k in r["fields"]) / n / 1e3, 1)
              for k in names_of(args, s)}
        read = sum(r["read"] for r in recs)
        res = {"store": s, "times": n, "MB_read_per_time": round(read / n / 1e6, 2),
               "MB_s": round(read / el / 1e6, 1), "kB_per_time": kb,
               "clipped": sum(f["clipped"] for r in recs for f in r["fields"].values()),
               "range": {k: [min(r["fields"][k]["min"] for r in recs), max(r["fields"][k]["max"] for r in recs)]
                         for k in kb},
               "projection": {"times": len(ts), "read_GB": round(read / n * len(ts) / 1e9, 1),
                              "store_GB": round(sum(kb.values()) * len(ts) / 1e6, 2),
                              "hours": round(el / n * len(ts) / 3600, 1)},
               "verify": verify_times(s, pick[:: max(1, len(pick) // 4)], out, oc.RateLimit(args.max_mb_s),
                                      names=names_of(args, s))}
        if s == "waves":
            src = oc.read_domain("1h", oc.STORES[s]["fields"]["hs"]["var"], pick[0], session())[0]
            res["odd_columns_interpolated_ratio"] = round(oc.interpolated_share(src), 4)
        (out / "work" / s / "sample.json").write_text(json.dumps(res, indent=1) + "\n")
        print(json.dumps(res, indent=1))


def cmd_run(args):
    t0, t1 = time_range(args)
    for s in stores(args):
        ts = oc.times(s, t0, t1)
        write_meta(args.processed, s, ts)
        walk(args, s, ts, args.processed, args.processed / "ocean_work" / s)


def cmd_static(args):
    """Fields that do not change with time, read at two times far apart that must be equal."""
    s = one_store(args)
    for name, f in oc.STORES[s].get("static", {}).items():
        a, b = (oc.cut(oc.read_domain(oc.STORES[s]["source"], f["var"], t, session())[0], s, name)
                for t in (datetime(1979, 1, 1), datetime(2020, 12, 31)))
        if not np.array_equal(a, b, equal_nan=True):
            raise SystemExit(f"static: {name} changes with time")
        codes, clipped = oc.encode(a, f["offset"], f["step"])
        write_atomic(args.processed / s / "static" / f"{name}.i16.gz", oc.pack(codes))
        print(json.dumps({"field": name, "min": float(np.nanmin(a)), "max": float(np.nanmax(a)), "clipped": clipped}))


def cmd_wind_local(args):
    """``wind025`` from monthly u10 and v10 files on disk; done months are skipped."""
    if not args.wind_files:
        raise SystemExit("wind-local: --wind-files is required")
    s, f = "wind025", oc.STORES["wind025"]["fields"]["ws10"]
    t0, t1 = time_range(args)
    ts = oc.times(s, t0, t1)
    if args.compare:
        compare_wind(args, [ts[i] for i in np.unique(np.linspace(0, len(ts) - 1, args.compare).round().astype(int))])
        return
    months: dict[tuple[int, int], list[datetime]] = {}
    for t in ts:
        if not is_done(args.processed, s, t):
            months.setdefault((t.year, t.month), []).append(t)
    absent = [str(p) for y, m in months for v in lw.NAMES if not (p := lw.month_file(args.wind_files, v, y, m)).exists()]
    if absent:
        raise SystemExit(f"wind-local: {len(absent)} files not found (first {absent[0]})")
    write_meta(args.processed, s, ts, {
        "store": "monthly u10 and v10 files on Swell (CDS reanalysis-era5-single-levels); speed = sqrt(u10^2 + v10^2)",
        "registry_key": "era5_cds_hourly_wind_swell"})
    work = args.processed / "ocean_work" / s
    work.mkdir(parents=True, exist_ok=True)
    t_run, left = time.time(), sum(map(len, months.values()))
    done = len(ts) - left
    print(f"{s}: {len(ts)} times, {done} done, {left} to do in {len(months)} months", flush=True)
    with open(work / "stats.jsonl", "a") as fs:
        for n, ((y, m), wanted) in enumerate(months.items(), 1):
            for t, v in lw.speeds(args.wind_files, y, m, wanted):
                codes, clipped = oc.encode(v, f["offset"], f["step"])
                body = oc.pack(codes)
                write_atomic(args.processed / oc.rel_path(s, "ws10", t), body)
                fs.write(json.dumps({"time": f"{t:%Y%m%d%H}", "read": 0, "fields": {"ws10": {
                    "bytes": len(body), "clipped": clipped, "nodata": int((codes == NODATA).sum()),
                    "min": round(float(np.nanmin(v)), 3), "max": round(float(np.nanmax(v)), 3)}}}) + "\n")
                done += 1
            fs.flush()
            p = {"store": s, "times": len(ts), "done": done, "failed": 0, "left": len(ts) - done, "month": f"{y}-{m:02d}",
                 "eta_hours": round((time.time() - t_run) / n * (len(months) - n) / 3600, 2), "at": now_iso()}
            write_atomic(work / "progress.json", (json.dumps(p) + "\n").encode())
            print("progress " + json.dumps(p), flush=True)


def compare_wind(args, pick: list[datetime]) -> None:
    """Speed of the local files against the public copy, before packing. Nothing is stored."""
    limit, rows = oc.RateLimit(args.max_mb_s), []
    for t in pick:
        local = next(lw.speeds(args.wind_files, t.year, t.month, [t]))[1]
        public = oc.cut(oc.read_domain("6h", "10m_wind_speed", t, session(), limit)[0], "wind025", "ws10")
        d = np.abs(local - public)
        rows.append({"time": f"{t:%Y%m%d%H}", "max": round(float(np.nanmax(d)), 5), "mean": round(float(np.nanmean(d)), 6),
                     "nodata_mismatch": int((np.isnan(local) != np.isnan(public)).sum())})
        print(json.dumps(rows[-1]), flush=True)
    worst = max(r["max"] for r in rows)
    save_check(args, "wind025", "compare_local", {
        "pass": worst <= args.tolerance and not any(r["nodata_mismatch"] for r in rows), "times": len(rows),
        "max_abs_difference": worst, "allowed": args.tolerance, "units": "m s-1", "by_time": rows, "at": now_iso()})


def cmd_progress(args):
    for s in stores(args):
        p = args.processed / "ocean_work" / s / "progress.json"
        print(p.read_text().strip() if p.exists() else f"{s}: not started")


def cmd_check(args):
    """Every file exists; a random part decodes to plausible values; nothing clipped."""
    s = one_store(args)
    t0, t1 = time_range(args)
    ts = oc.times(s, t0, t1)
    g = oc.grid_meta(s)
    deep = set(np.random.default_rng(args.seed).choice(len(ts), min(args.n_decode, len(ts)), replace=False).tolist())
    missing, bad, nbytes, files = [], [], 0, 0
    nodata: dict[str, list[int]] = {}
    names = names_of(args, s)
    for i, t in enumerate(ts):
        for name in names:
            f = oc.STORES[s]["fields"][name]
            p = args.processed / oc.rel_path(s, name, t)
            if not p.exists():
                missing.append(str(p.relative_to(args.processed)))
                continue
            files += 1
            nbytes += p.stat().st_size
            if i in deep:
                try:
                    c = oc.unpack(p.read_bytes(), g["rows"], g["cols"])
                    v = oc.decode(c, f["offset"], f["step"])
                    lo, hi = f["range"]
                    if np.isnan(v).all() or np.nanmin(v) < lo or np.nanmax(v) > hi:
                        bad.append(str(p.relative_to(args.processed)) + ": implausible")
                    nodata.setdefault(name, []).append(int((c == NODATA).sum()))
                except Exception as e:  # noqa: BLE001
                    bad.append(f"{p.relative_to(args.processed)}: {e!r}")
    clipped = 0
    stats = args.processed / "ocean_work" / s / "stats.jsonl"
    if stats.exists():
        clipped = sum(f["clipped"] for line in open(stats) for f in json.loads(line)["fields"].values())
    save_check(args, s, "check", {
        "pass": not missing and not bad and not clipped, "times": len(ts), "files": files,
        "GB": round(nbytes / 1e9, 2), "decoded_times": len(deep), "missing": len(missing),
        "missing_first": missing[:20], "bad": bad[:20], "clipped": clipped,
        "nodata_points_min_max": {k: [min(v), max(v)] for k, v in nodata.items()}, "at": now_iso()})


def cmd_verify(args):
    s = one_store(args)
    t0, t1 = time_range(args)
    ts = oc.times(s, t0, t1)
    pick = np.sort(np.random.default_rng(args.seed).choice(len(ts), min(args.n_times, len(ts)), replace=False))
    save_check(args, s, "verify", verify_times(s, [ts[i] for i in pick], args.processed, oc.RateLimit(args.max_mb_s),
                                               args.tolerance, names_of(args, s)))


def write_static(args, store: str, rel: str, codes: np.ndarray) -> None:
    write_atomic(args.processed / store / "climatology" / rel, oc.pack(codes))


def clim_percentiles(args, store: str, ts: list[datetime]) -> dict:
    """p90, p95 and p99 of every point: whole year (``00``) and each month (``01``–``12``)."""
    name = PERCENTILE_FIELD[store]
    f, g = oc.STORES[store]["fields"][name], oc.grid_meta(store)
    n_cell, cells = g["rows"] * g["cols"], np.arange(g["rows"] * g["cols"])
    n_code = int(round(f["range"][1] / f["step"])) + 1
    year = np.zeros((n_cell, n_code), "uint32")

    def save(hist, tag):
        for p, c in zip(PERCENTILES, oc.percentile_codes(hist, PERCENTILES)):
            write_static(args, store, f"{name}_p{p}_{tag}.i16.gz", c.reshape(g["rows"], g["cols"]))

    used = {}
    for m in range(1, 13):
        hist = np.zeros((n_cell, n_code), "uint16")
        sel = [t for t in ts if t.month == m]
        for t in sel:
            c = oc.unpack((args.processed / oc.rel_path(store, name, t)).read_bytes(), g["rows"], g["cols"]).ravel()
            ok = c != NODATA
            hist[cells[ok], c[ok]] += 1  # each cell appears once per time
        used[f"{m:02d}"] = len(sel)
        if sel:
            save(hist, f"{m:02d}")
        year += hist
        print(f"month {m:02d}: {len(sel)} times", flush=True)
    save(year, "00")
    return {"kind": "percentiles", "field": name, "percentiles": PERCENTILES,
            "path": f"{store}/climatology/{name}_p{{90|95|99}}_{{00 = whole year | 01..12 = month}}.i16.gz",
            "definition": "smallest stored value whose cumulative frequency reaches the percentile; "
                          "a value is beyond it when strictly greater",
            "times_per_month": used, "offset": f["offset"], "step": f["step"], "units": f["units"]}


def clim_daily(args, ts: list[datetime]) -> dict:
    """Mean SST per day of the year (366 files), from the times given."""
    f, g = oc.STORES["sst"]["fields"]["sst"], oc.grid_meta("sst")
    total = np.zeros((366, g["rows"], g["cols"]), "float64")
    count = np.zeros((366, g["rows"], g["cols"]), "uint16")
    for t in ts:
        c = oc.unpack((args.processed / oc.rel_path("sst", "sst", t)).read_bytes(), g["rows"], g["cols"])
        ok, d = c != NODATA, oc.day_index(t)
        total[d][ok] += oc.decode(c, f["offset"], f["step"])[ok]
        count[d] += ok
    clim = oc.daily_climatology(total, count)
    for d in range(366):
        write_static(args, "sst", f"sst_mean_{d + 1:03d}.i16.gz", oc.encode(clim[d], f["offset"], f["step"])[0])
    return {"kind": "daily_mean", "field": "sst", "path": "sst/climatology/sst_mean_{001..366}.i16.gz",
            "definition": "day of a leap year (060 = 29 Feb); mean of the 11 days centred on it over the "
                          "reference period, then a 31-day running mean; the warming trend is not removed",
            "offset": f["offset"], "step": f["step"], "units": f["units"]}


def cmd_climatology(args):
    s = one_store(args)
    t0, t1 = time_range(args)
    y0, y1 = args.years or ((1991, 2020) if s == "sst" else (t0.year, min(t1.year, 2020)))
    ts = [t for t in oc.times(s, t0, t1) if y0 <= t.year <= y1]
    if not ts or ts[0].year != y0 or ts[-1].year != y1:
        raise SystemExit(f"{s}: the store does not cover {y0}-{y1}")
    lost = [t for t in ts if not is_done(args.processed, s, t, ["sst" if s == "sst" else PERCENTILE_FIELD[s]])]
    if lost:
        raise SystemExit(f"{s}: {len(lost)} times of the period are missing (first {lost[0]})")
    res = clim_daily(args, ts) if s == "sst" else clim_percentiles(args, s, ts)
    res.update(years=[y0, y1], times=len(ts), grid=oc.grid_meta(s), nodata=NODATA, format=FORMAT,
               generated_by="scripts/era5/make_ocean_fields.py climatology", generated_at=now_iso())
    write_atomic(args.processed / s / "climatology" / "meta.json", (json.dumps(res, indent=1) + "\n").encode())
    print(json.dumps({k: res[k] for k in ("kind", "field", "years", "times")}))


def load_tracks(path: Path) -> tuple[dict[int, dict], dict[datetime, list]]:
    """Centres at the 6-hourly times: per cyclone, and per time with the cyclone's id."""
    import pandas as pd
    d = pd.read_parquet(path, columns=["track_id", "time", "lat", "lon"])
    d = d[(d.time.dt.hour % ps.STEP_HOURS == 0) & (d.time.dt.minute == 0) & (d.time.dt.second == 0)]
    tracks: dict[int, dict] = {}
    at: dict[datetime, list] = {}
    for i, t, la, lo in zip(d.track_id.tolist(), d.time.dt.to_pydatetime(), d.lat.tolist(), d.lon.tolist()):
        tracks.setdefault(i, {})[t] = (la, lo)
        at.setdefault(t, []).append((i, (la, lo)))
    return tracks, at


def passage_year(args, store: str, year: int, tracks: dict, at: dict) -> dict:
    """All cyclones with their first 6-hourly time in ``year``, in one file."""
    f, g = oc.STORES[store]["fields"], oc.grid_meta(store)
    field, shape = ps.FIELD[store], (g["rows"], g["cols"])
    lat, lon = np.meshgrid(g["lat_first"] + g["dlat"] * np.arange(shape[0]),
                           g["lon_first"] + g["dlon"] * np.arange(shape[1]), indexing="ij")
    p95 = oc.unpack((args.processed / store / "climatology" / f"{field}_p95_00.i16.gz").read_bytes(), *shape)
    limits = [int(np.ceil(x / f[field]["step"] - 1e-6)) for x in ps.LIMITS[store]]
    lost: set[str] = set()

    @lru_cache(maxsize=600 if store == "waves" else 150)
    def read(name, t):
        p = args.processed / oc.rel_path(store, name, t)
        if not p.exists():
            lost.add(f"{t:%Y%m%d%H}")
            return None
        c = oc.unpack(p.read_bytes(), *shape)
        return c if name == field else oc.decode(c, f[name]["offset"], f[name]["step"])

    mine = sorted((k for k, v in tracks.items() if min(v).year == year), key=lambda k: min(tracks[k]))
    parts = []
    for k in mine:
        others = {t: [c for i, c in at[t] if i != k] for t in tracks[k]}
        parts.append(ps.passage(store, tracks[k], others, read, p95, lat, lon, limits))
    names = ("cell", "max", "steps", "steps_p95", "steps_limits")
    arrays = {n: np.concatenate([p[n] for p in parts], axis=-1) for n in names} if parts else {}
    first = np.cumsum([0] + [len(p["cell"]) for p in parts])
    buf = io.BytesIO()
    np.savez_compressed(buf, track_id=np.array(mine, "int64"), first=first.astype("int64"),
                        limits=np.array(ps.LIMITS[store]), **arrays)
    write_atomic(args.processed / "passage" / store / f"{year}.npz", buf.getvalue())
    return {"year": year, "cyclones": len(mine), "without_any_place": int((np.diff(first) == 0).sum()),
            "places": int(first[-1]), "MB": round(len(buf.getvalue()) / 1e6, 1), "times_missing": sorted(lost)}


def cmd_passage(args):
    """Strongest wind or waves and durations of every cyclone (rules: ``era5/passage.py``)."""
    s = one_store(args)
    if s not in ps.FIELD:
        raise SystemExit("passage: only wind025 and waves")
    tracks, at = load_tracks(args.points or args.processed / "catalogue_points.parquet")
    y0, y1 = args.years or (min(min(v).year for v in tracks.values()), max(min(v).year for v in tracks.values()))
    res = []
    for y in range(y0, y1 + 1):
        res.append(passage_year(args, s, y, tracks, at))
        print(json.dumps(res[-1]), flush=True)
    f, field = oc.STORES[s]["fields"], ps.FIELD[s]
    meta = {"path": f"passage/{s}/{{YYYY}}.npz", "field": field, "units": f[field]["units"], "grid": oc.grid_meta(s),
            "max": f"code; value = {f[field]['offset']} + {f[field]['step']} * code",
            "layout": "cyclone i has the entries first[i] to first[i + 1] of cell, max, steps, steps_p95 and "
                      "steps_limits[limit]; cell = row * cols + column; one step = 6 h",
            "rules": "docs/ocean-fields.md, Passage of a cyclone", "years": res,
            "generated_by": "scripts/era5/make_ocean_fields.py passage", "generated_at": now_iso()}
    write_atomic(args.processed / "passage" / s / "meta.json", (json.dumps(meta, indent=1) + "\n").encode())


def main(argv=None):
    cmds = {"plan": cmd_plan, "sample": cmd_sample, "run": cmd_run, "static": cmd_static, "progress": cmd_progress,
            "check": cmd_check, "verify": cmd_verify, "climatology": cmd_climatology,
            "passage": cmd_passage, "wind-local": cmd_wind_local}
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=list(cmds))
    ap.add_argument("--store", choices=list(oc.STORES), help="default: all (plan, sample, run, progress)")
    ap.add_argument("--fields", nargs="+", help="run, sample, check, verify: only these fields of the store")
    ap.add_argument("--processed", type=Path, default=data_root() / "processed")
    ap.add_argument("--start", help="first day, YYYY-MM-DD (default: the catalogue's first point)")
    ap.add_argument("--end", help="last day, YYYY-MM-DD (default: the catalogue's last point)")
    ap.add_argument("--conns", type=int, default=2, help="times read in parallel (default 2)")
    ap.add_argument("--max-mb-s", type=float, default=10.0, help="limit of the mean read rate, MB/s (0 = none)")
    ap.add_argument("--n-times", type=int, default=30, help="sample, verify: times read")
    ap.add_argument("--n-decode", type=int, default=2000, help="check: random times decoded")
    ap.add_argument("--years", type=int, nargs=2, metavar=("Y0", "Y1"),
                    help="climatology: period (default: whole catalogue for wind and waves, 1991 2020 for sst); "
                         "passage: years of genesis (default: all)")
    ap.add_argument("--points", type=Path, help="passage: catalogue_points.parquet, when not in --processed")
    ap.add_argument("--wind-files", help="wind-local: path of the monthly files with {var} (u10, v10), {year}, {month:02d}")
    ap.add_argument("--compare", type=int, metavar="N", help="wind-local: only compare N times with the public copy")
    ap.add_argument("--tolerance", type=float, help="m/s allowed besides rounding: wind-local --compare "
                    "(default 0.01), verify (default 0; use 0.01 when wind025 came from wind-local)")
    ap.add_argument("--seed", type=int, default=20261222)
    ap.add_argument("--log-every", type=int, default=200)
    args = ap.parse_args(argv)
    if args.tolerance is None:
        args.tolerance = 0.01 if args.command == "wind-local" else 0.0
    cmds[args.command](args)


if __name__ == "__main__":
    main()
