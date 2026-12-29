#!/usr/bin/env python3
"""Regional ERA5 store for the site (front CM-11).

One store for the whole catalogue (not one crop per cyclone): 8 fields, every 6 hours
from the catalogue's first to its last point, band 90° S – 20° N, all longitudes, on
the 0.703125° grid of the public ARCO-ERA5 copy (WeatherBench 2 conservative regrid of
ERA5 0.25°). Format and fields: ``sacatalogue.era5.encoding`` and ``docs/era5.md``.
Source reader: ``sacatalogue.era5.arco`` (plain HTTPS, no key, no CDS).

The source chunks hold 8 times and the whole globe, so the run walks the store one
"group" of 8 times at a time: 6 chunks (≈ 134 MB) are read, the 8 fields are cut,
packed and written for the times inside the catalogue's range, and a marker
``{work}/done/{group}.json`` is written last. A restarted run skips groups with a
marker, so it resumes where it stopped.

Outputs (under ``--processed``, default ``data/processed``):

  era5/{field}/{YYYY}/{YYYYMMDDHH}.i16.gz    one file per field and time
  era5/meta.json                             grid, fields, encoding, time range, source
  era5_work/done/{group}.json                per-group record (bytes read, seconds, stats)
  era5_work/progress.json, failed.jsonl      restart state
  era5_checks.json                           result of ``check`` and ``verify``
  era5_sample/ , era5_sample_work/           ``sample`` only (kept apart from the run)

Usage (on Swell, env sacat312, numcodecs installed):
  python scripts/era5/make_era5_fields.py plan
  python scripts/era5/make_era5_fields.py sample --n-groups 12 --conns 2
  python scripts/era5/make_era5_fields.py run --conns 2          (in tmux; resumes)
  python scripts/era5/make_era5_fields.py progress
  python scripts/era5/make_era5_fields.py meta
  python scripts/era5/make_era5_fields.py check
  python scripts/era5/make_era5_fields.py verify --n-verify 30

``--start`` / ``--end`` (YYYY-MM-DDTHH) replace the range read from
``catalogue_points.parquet`` (for tests).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.era5 import arco, encoding as enc  # noqa: E402

WORK = "era5_work"
SAMPLE_OUT = "era5_sample"
SAMPLE_WORK = "era5_sample_work"
# Plausible ranges of the stored values (units of FIELDS); outside = check fails.
PLAUSIBLE = {"msl": (850.0, 1100.0), "z500": (4300.0, 6400.0)}
WIND_ABS_MAX = 150.0


def now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# --------------------------------------------------------------------------- range

def catalogue_range(processed: Path) -> tuple[datetime, datetime]:
    import pandas as pd
    pts = pd.read_parquet(processed / "catalogue_points.parquet", columns=["time"])
    t0 = pd.Timestamp(pts["time"].min()).floor("6h").to_pydatetime()
    t1 = pd.Timestamp(pts["time"].max()).ceil("6h").to_pydatetime()
    return t0, t1


def time_range(args) -> tuple[datetime, datetime]:
    if args.start and args.end:
        return datetime.fromisoformat(args.start), datetime.fromisoformat(args.end)
    return catalogue_range(args.processed)


def groups_of(t0: datetime, t1: datetime) -> list[int]:
    return list(range(arco.time_index(t0) // arco.CHUNK_T, arco.time_index(t1) // arco.CHUNK_T + 1))


def times_in_group(g: int, i0: int, i1: int) -> list[int]:
    return [i for i in range(g * arco.CHUNK_T, (g + 1) * arco.CHUNK_T) if i0 <= i <= i1]


# --------------------------------------------------------------------------- source

class Source:
    """Store metadata, the kept latitude rows and the level index of each field."""

    def __init__(self):
        self.meta = arco.metadata()
        for v in enc.source_vars():
            arco.check_layout(self.meta, v)
        lat = arco.read_coord(self.meta, "latitude").astype("float64")
        if lat.size != enc.NLAT_SRC or not np.all(np.diff(lat) > 0):
            raise SystemExit("latitude: expected 256 ascending values")
        lon = arco.read_coord(self.meta, "longitude").astype("float64")
        if lon.size != enc.NLON_SRC or abs(lon[0]) > 1e-6 or abs(lon[1] - lon[0] - enc.DLON) > 1e-6:
            raise SystemExit("longitude: expected 512 values from 0 by 0.703125")
        self.levels = [int(x) for x in arco.read_coord(self.meta, "level")]
        self.rows = np.where(lat <= enc.LAT_NORTH_LIMIT)[0][::-1]  # north first
        self.lat_kept = lat[self.rows]

    def read(self, g: int, conns: int) -> tuple[dict, int]:
        vars_ = enc.source_vars()
        with ThreadPoolExecutor(max_workers=max(1, conns)) as ex:
            res = list(ex.map(lambda v: arco.read_group(self.meta, v, g), vars_))
        return {v: a for v, (a, _) in zip(vars_, res)}, sum(n for _, n in res)

    def field(self, arrays: dict, name: str, k: int) -> np.ndarray:
        """Field ``name`` at time ``k`` of the group, stored units, (rows north→south, lon)."""
        f = enc.FIELDS[name]
        a = arrays[f["var"]][k]
        if f["level"] is not None:
            a = a[self.levels.index(f["level"])]
        return a.T[self.rows, :].astype("float64") * f["scale"]  # (lat, lon)


def process_group(src: Source, g: int, i0: int, i1: int, out: Path, conns: int) -> dict:
    t_start = time.time()
    arrays, nbytes = src.read(g, conns)
    t_read = time.time() - t_start
    stats: dict[str, dict] = {}
    written = 0
    out_bytes = 0
    for i in times_in_group(g, i0, i1):
        k = i - g * arco.CHUNK_T
        stamp = arco.index_time(i).strftime("%Y%m%d%H")
        for name in enc.FIELDS:
            codes, st = enc.encode(src.field(arrays, name, k), name)
            body = enc.file_body(codes)
            enc.write_atomic(out / enc.rel_path(name, stamp), body)
            written += 1
            out_bytes += len(body)
            s = stats.setdefault(name, {"vmin": np.inf, "vmax": -np.inf, "n_clip": 0, "n_nodata": 0, "bytes": 0})
            if st["vmin"] is not None:
                s["vmin"] = min(s["vmin"], st["vmin"])
                s["vmax"] = max(s["vmax"], st["vmax"])
            s["n_clip"] += st["n_clip"]
            s["n_nodata"] += codes.size - st["n_valid"]
            s["bytes"] += len(body)
    return {"group": g, "files": written, "bytes_read": nbytes, "bytes_written": out_bytes,
            "seconds_read": round(t_read, 2), "seconds": round(time.time() - t_start, 2),
            "stats": {k: {**v, "vmin": float(v["vmin"]), "vmax": float(v["vmax"])} for k, v in stats.items()},
            "at": now_iso()}


# --------------------------------------------------------------------------- commands

def cmd_plan(args):
    t0, t1 = time_range(args)
    gs = groups_of(t0, t1)
    n_t = arco.time_index(t1) - arco.time_index(t0) + 1
    print(json.dumps({"start": t0.isoformat(), "end": t1.isoformat(), "times": n_t, "groups": len(gs),
                      "files": n_t * len(enc.FIELDS), "read_estimate_TB": round(len(gs) * 134e6 / 1e12, 3)},
                     indent=1))


def write_meta(out: Path, src: Source, t0: datetime, t1: datetime) -> dict:
    meta = {
        "format": enc.FORMAT,
        "path": "era5/{field}/{YYYY}/{YYYYMMDDHH}.i16.gz",
        "time": {"start": t0.strftime("%Y-%m-%dT%H:%M:%S"), "end": t1.strftime("%Y-%m-%dT%H:%M:%S"),
                 "step_hours": arco.STEP_H},
        "grid": enc.grid_meta(src.lat_kept),
        "fields": enc.fields_meta(),
        "decode": "gzip; int16 little-endian rows x cols; per row cumulative sum modulo 2^16; "
                  "value = offset + step * code; code -32768 = no data",
        "source": {"store": f"gs://gcp-public-data-arco-era5/ar/{arco.STORE}",
                   "url": arco.url(""), "registry_key": "era5_arco_wb2_512x256",
                   "grid": "0.703125 deg, first-order conservative regrid of ERA5 0.25 deg (WeatherBench 2)"},
        "generated_by": "scripts/era5/make_era5_fields.py",
        "generated_at": now_iso(),
    }
    p = out / "era5" / "meta.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(meta, indent=1) + "\n")
    return meta


def walk(args, groups: list[int], out: Path, work: Path, i0: int, i1: int, src: Source, label: str):
    done_dir = work / "done"
    done_dir.mkdir(parents=True, exist_ok=True)
    todo = [g for g in groups if not (done_dir / f"{g}.json").exists()]
    n_done0 = len(groups) - len(todo)
    t_run = time.time()
    tot_read = 0
    print(f"{label}: {len(groups)} groups, {n_done0} already done, {len(todo)} to do", flush=True)
    for n, g in enumerate(todo, 1):
        try:
            rec = process_group(src, g, i0, i1, out, args.conns)
        except Exception as e:  # noqa: BLE001 — recorded, retried by the next run
            with open(work / "failed.jsonl", "a") as fh:
                fh.write(json.dumps({"group": g, "error": repr(e), "trace": traceback.format_exc(limit=3),
                                     "at": now_iso()}) + "\n")
            print(f"group {g}: FAILED {e!r}", flush=True)
            continue
        (done_dir / f"{g}.json").write_text(json.dumps(rec) + "\n")
        tot_read += rec["bytes_read"]
        el = time.time() - t_run
        rate = tot_read / el / 1e6 if el else 0.0
        left = (len(todo) - n) * (el / n)
        prog = {"label": label, "groups": len(groups), "done": n_done0 + n, "left": len(todo) - n,
                "MB_s": round(rate, 1), "eta_hours": round(left / 3600, 2), "last_group": g,
                "last_time": arco.index_time(g * arco.CHUNK_T).isoformat(), "at": now_iso()}
        (work / "progress.json").write_text(json.dumps(prog) + "\n")
        if n == 1 or n % args.log_every == 0 or n == len(todo):
            print("progress " + json.dumps(prog), flush=True)


def cmd_run(args):
    t0, t1 = time_range(args)
    out = args.processed
    work = out / WORK
    src = Source()
    write_meta(out, src, t0, t1)
    walk(args, groups_of(t0, t1), out, work, arco.time_index(t0), arco.time_index(t1), src, "run")


def cmd_sample(args):
    """A few groups spread over the range, into a separate folder: rate, sizes, error."""
    t0, t1 = time_range(args)
    gs = groups_of(t0, t1)
    pick = sorted(set(int(x) for x in np.linspace(gs[0], gs[-1], args.n_groups).round()))
    out = args.processed / SAMPLE_OUT
    work = args.processed / SAMPLE_WORK
    src = Source()
    write_meta(out, src, t0, t1)
    walk(args, pick, out, work, arco.time_index(t0), arco.time_index(t1), src, "sample")
    recs = [json.loads((work / "done" / f"{g}.json").read_text()) for g in pick
            if (work / "done" / f"{g}.json").exists()]
    if not recs:
        raise SystemExit("sample: no group done")
    n_times = sum(r["files"] for r in recs) / len(enc.FIELDS)
    per_field = {k: round(sum(r["stats"][k]["bytes"] for r in recs) / n_times / 1e3, 1) for k in enc.FIELDS}
    per_time_kB = sum(per_field.values())
    total_t = arco.time_index(t1) - arco.time_index(t0) + 1
    err = verify_groups(src, pick[: min(len(pick), 4)], out, arco.time_index(t0), arco.time_index(t1), args.conns)
    summary = {
        "groups": pick, "times": n_times,
        "bytes_read_per_group_MB": round(np.mean([r["bytes_read"] for r in recs]) / 1e6, 1),
        "read_MB_s_per_group": [round(r["bytes_read"] / r["seconds_read"] / 1e6, 1) for r in recs],
        "seconds_per_group_mean": round(float(np.mean([r["seconds"] for r in recs])), 2),
        "kB_per_time_by_field": per_field, "kB_per_time": round(per_time_kB, 1),
        "projection": {"times": total_t, "groups": len(gs),
                       "store_GB": round(per_time_kB * 1e3 * total_t / 1e9, 1),
                       "read_TB": round(len(gs) * np.mean([r["bytes_read"] for r in recs]) / 1e12, 3),
                       "run_hours_at_sample_rate": round(len(gs) * float(np.mean([r["seconds"] for r in recs])) / 3600, 1)},
        "clipped": {k: sum(r["stats"][k]["n_clip"] for r in recs) for k in enc.FIELDS},
        "observed_range": {k: [min(r["stats"][k]["vmin"] for r in recs), max(r["stats"][k]["vmax"] for r in recs)]
                           for k in enc.FIELDS},
        "verify": err, "at": now_iso(),
    }
    (work / "sample_run.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


def cmd_progress(args):
    work = args.processed / WORK
    p = work / "progress.json"
    print(p.read_text() if p.exists() else "no progress.json yet")
    f = work / "failed.jsonl"
    if f.exists():
        print(f"failed records: {sum(1 for _ in open(f))} (a later run retries them)")


def cmd_meta(args):
    t0, t1 = time_range(args)
    print(json.dumps(write_meta(args.processed, Source(), t0, t1)["time"]))


def verify_groups(src: Source, groups: list[int], out: Path, i0: int, i1: int, conns: int) -> dict:
    """Re-read groups from the source; stored values must be within step/2 of it."""
    worst: dict[str, float] = {}
    n_files = 0
    missing = []
    for g in groups:
        arrays, _ = src.read(g, conns)
        for i in times_in_group(g, i0, i1):
            k = i - g * arco.CHUNK_T
            stamp = arco.index_time(i).strftime("%Y%m%d%H")
            for name in enc.FIELDS:
                p = out / enc.rel_path(name, stamp)
                if not p.exists():
                    missing.append(str(p.relative_to(out)))
                    continue
                codes = enc.read_body(p.read_bytes(), src.rows.size, enc.NLON_SRC)
                d = np.abs(enc.decode(codes, name) - src.field(arrays, name, k))
                worst[name] = max(worst.get(name, 0.0), float(np.nanmax(d)))
                n_files += 1
    ok = not missing and all(worst[k] <= enc.FIELDS[k]["step"] / 2 * (1 + 1e-6) + 1e-9 for k in worst)
    return {"pass": bool(ok), "groups": groups, "files": n_files, "missing": missing[:20],
            "n_missing": len(missing), "max_abs_error": worst,
            "allowed": {k: enc.FIELDS[k]["step"] / 2 for k in enc.FIELDS}}


def update_checks(processed: Path, key: str, value: dict) -> None:
    p = processed / "era5_checks.json"
    d = json.loads(p.read_text()) if p.exists() else {}
    d[key] = value
    p.write_text(json.dumps(d, indent=1) + "\n")


def cmd_check(args):
    """Every field at every time exists and decodes; ranges plausible; nothing clipped."""
    t0, t1 = time_range(args)
    out = args.processed
    meta = json.loads((out / "era5" / "meta.json").read_text())
    rows, cols = meta["grid"]["rows"], meta["grid"]["cols"]
    i0, i1 = arco.time_index(t0), arco.time_index(t1)
    missing, bad, implausible = [], [], []
    n_files = 0
    nbytes = 0
    rng = np.random.default_rng(args.seed)
    deep = set(rng.choice(np.arange(i0, i1 + 1), size=min(args.n_decode, i1 - i0 + 1), replace=False).tolist())
    for i in range(i0, i1 + 1):
        stamp = arco.index_time(i).strftime("%Y%m%d%H")
        for name in enc.FIELDS:
            p = out / enc.rel_path(name, stamp)
            if not p.exists():
                missing.append(enc.rel_path(name, stamp))
                continue
            n_files += 1
            nbytes += p.stat().st_size
            if i in deep:
                try:
                    v = enc.decode(enc.read_body(p.read_bytes(), rows, cols), name)
                except Exception as e:  # noqa: BLE001
                    bad.append(f"{enc.rel_path(name, stamp)}: {e!r}")
                    continue
                lo, hi = PLAUSIBLE.get(name, (-WIND_ABS_MAX, WIND_ABS_MAX))
                if np.isnan(v).any() or np.nanmin(v) < lo or np.nanmax(v) > hi:
                    implausible.append(enc.rel_path(name, stamp))
    done = list((out / WORK / "done").glob("*.json"))
    clipped = {k: 0 for k in enc.FIELDS}
    for f in done:
        r = json.loads(f.read_text())
        for k in enc.FIELDS:
            clipped[k] += r["stats"].get(k, {}).get("n_clip", 0)
    res = {"pass": not missing and not bad and not implausible and not any(clipped.values()),
           "times": i1 - i0 + 1, "files": n_files, "GB": round(nbytes / 1e9, 2),
           "decoded_times": len(deep), "missing": len(missing), "missing_first": missing[:20],
           "bad": bad[:20], "implausible": implausible[:20], "clipped": clipped,
           "done_groups": len(done), "at": now_iso()}
    update_checks(out, "check", res)
    print(json.dumps(res, indent=1))
    if not res["pass"]:
        sys.exit(1)


def cmd_verify(args):
    t0, t1 = time_range(args)
    gs = groups_of(t0, t1)
    rng = np.random.default_rng(args.seed)
    pick = sorted(rng.choice(gs, size=min(args.n_verify, len(gs)), replace=False).tolist())
    res = verify_groups(Source(), pick, args.processed, arco.time_index(t0), arco.time_index(t1), args.conns)
    res["at"] = now_iso()
    update_checks(args.processed, "verify", res)
    print(json.dumps(res, indent=1))
    if not res["pass"]:
        sys.exit(1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["plan", "sample", "run", "progress", "meta", "check", "verify"])
    ap.add_argument("--processed", type=Path, default=data_root() / "processed")
    ap.add_argument("--start", help="first time, YYYY-MM-DDTHH (default: catalogue's first point, floored to 6 h)")
    ap.add_argument("--end", help="last time, YYYY-MM-DDTHH (default: catalogue's last point, rounded up to 6 h)")
    ap.add_argument("--conns", type=int, default=2, help="parallel downloads per group (default 2)")
    ap.add_argument("--n-groups", type=int, default=12, help="sample: groups spread over the range")
    ap.add_argument("--n-verify", type=int, default=30, help="verify: random groups re-read")
    ap.add_argument("--n-decode", type=int, default=2000, help="check: random times fully decoded")
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--log-every", type=int, default=50)
    args = ap.parse_args(argv)
    {"plan": cmd_plan, "sample": cmd_sample, "run": cmd_run, "progress": cmd_progress, "meta": cmd_meta,
     "check": cmd_check, "verify": cmd_verify}[args.command](args)


if __name__ == "__main__":
    main()
