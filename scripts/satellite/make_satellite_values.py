#!/usr/bin/env python3
"""Brightness-temperature crops (values, not colours) for every catalogue cyclone (CM-10).

Same plan, sources, times and crops as the CM-05 images
(``make_satellite_images.py``): every track point at 00 and 12 UTC, GOES-16 ABI L2
``MCMIPF`` for cyclones with genesis in 2018–2020, GridSat-B1 v02r01 for 1980–2017;
a 30° × 30° plate carrée crop centred on the track position, 512 × 512 pixels. Only
``ir`` (GOES band 13 / GridSat ``irwin_cdr``) and ``wv`` (GOES band 09 / GridSat
``irwvp``) are made here; true colour stays a CM-05 WebP image.

Each crop is stored as brightness temperature in an 8-bit linear code, gzip
compressed (format in ``sacatalogue.satellite.values`` and ``docs/satellite.md``).

Sampling (the same samples the CM-05 images were coloured from):

- GOES-16: nearest ABI pixel at 1024 × 1024 points, then the 2 × 2 mean to 512 × 512
  (the ABI pixels are finer than the 512 grid, so the mean avoids aliasing);
- GridSat-B1: nearest 0.07° grid point at 512 × 512 points (the grid is coarser than
  the 512 grid, so a mean would only mix duplicated points).

Physical conversion: none beyond the sources'. Both files store brightness temperature
in K as packed integers (``scale_factor``, ``add_offset``, ``_FillValue``); they are
unpacked by ``remote.read_chunks`` exactly as in CM-05 and converted to °C
(−273.15). Fill values and pixels outside the disk / grid are no data.

When the CM-05 index is given (``--cm05-index``, default
``satellite_index.parquet``), GOES times use the same full-disk scan as the CM-05
image (no listing), so a value crop and its CM-05 image come from the same file.

Outputs (under ``--processed``):

  satellite_values/{product}/{year}/{track_id}_{YYYYMMDDHH}.u8.gz
  satellite_values_index.parquet   track_id, time, product, file, source, source_file,
                                   lon_c, lat_c, west, east, south, north, bytes, status,
                                   n_valid, n_clip_lo, n_clip_hi, vmin_obs, vmax_obs
  satellite_legend.json            colour tables (CM-05) + the value encoding
  {work}/parts, metrics.jsonl, failed.jsonl, progress.json   (restart state, as CM-05)
  satellite_values_checks.json     result of ``check`` / ``verify``

Usage (on Swell, env sacat312):
  python scripts/satellite/make_satellite_values.py sample --workers 6
  nohup python scripts/satellite/make_satellite_values.py run --workers 6 > run.log 2>&1 &
  python scripts/satellite/make_satellite_values.py progress
  python scripts/satellite/make_satellite_values.py index
  python scripts/satellite/make_satellite_values.py check
  python scripts/satellite/make_satellite_values.py verify --n-verify 60
"""

from __future__ import annotations

import argparse
import importlib.util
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
from sacatalogue.satellite import colours, geometry, remote, values  # noqa: E402

_spec = importlib.util.spec_from_file_location("make_satellite_images", Path(__file__).with_name("make_satellite_images.py"))
msi = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(msi)

SIZE_DEG = msi.SIZE_DEG
N_OUT = values.N
PRODUCTS = ("ir", "wv")
BANDS = {"goes16": {"ir": "CMI_C13", "wv": "CMI_C09"}, "gridsat_b1": {"ir": "irwin_cdr", "wv": "irwvp"}}
OUT_DIR = "satellite_values"
WORK_DIR = "satellite_values_work"
SAMPLE_WORK_DIR = "satellite_values_sample_work"
STAT_COLUMNS = ["n_valid", "n_clip_lo", "n_clip_hi", "vmin_obs", "vmax_obs"]
INDEX_COLUMNS = msi.INDEX_COLUMNS + STAT_COLUMNS


def value_path(out_root: Path, product: str, track_id: int, tm: pd.Timestamp) -> Path:
    return out_root / OUT_DIR / product / f"{tm.year:04d}" / f"{track_id}_{tm:%Y%m%d%H}.u8.gz"


def goes_key_from_name(name: str) -> str:
    """S3 key of an ABI file name (``OR_ABI-L2-MCMIPF-M6_G16_sYYYYDDDHHMMSSS_…``)."""
    s = name.split("_s", 1)[1]
    return f"{msi.GOES_PRODUCT}/{s[0:4]}/{s[4:7]}/{s[7:9]}/{name}"


# --------------------------------------------------------------------------- sampling

def goes_grid_of(h) -> dict:
    gp = h["goes_imager_projection"].attrs
    return {"lon0": float(np.ravel(gp["longitude_of_projection_origin"])[0]),
            "x_scale": float(np.ravel(h["x"].attrs["scale_factor"])[0]),
            "x_offset": float(np.ravel(h["x"].attrs["add_offset"])[0]),
            "y_scale": float(np.ravel(h["y"].attrs["scale_factor"])[0]),
            "y_offset": float(np.ravel(h["y"].attrs["add_offset"])[0]),
            "nx": h["x"].shape[0], "ny": h["y"].shape[0]}


def goes_crop_index(lon_c: float, lat_c: float, grid: dict):
    lo, la = geometry.crop_grid(lon_c, lat_c, 2 * N_OUT, SIZE_DEG)
    return geometry.goes_pixel_index(lo, la, grid)


def goes_crop_values(field: np.ndarray, rc) -> np.ndarray:
    """°C at 512 × 512: 2 × 2 mean of the nearest ABI pixels at 1024 × 1024."""
    r, c, ok = rc
    v = np.where(ok, field[r, c], np.nan) - 273.15
    return values.box_mean(v, 2)


def gridsat_grid_of(h) -> dict:
    lat = h["lat"][:2]
    lon = h["lon"][:2]
    return {"lat0": float(lat[0]), "dlat": float(lat[1] - lat[0]), "nlat": h["lat"].shape[0],
            "lon0": float(lon[0]), "dlon": float(lon[1] - lon[0]), "nlon": h["lon"].shape[0]}


def gridsat_crop_values(field: np.ndarray, lon_c: float, lat_c: float, grid: dict) -> np.ndarray:
    """°C at 512 × 512: nearest 0.07° GridSat point."""
    lo, la = geometry.crop_grid(lon_c, lat_c, N_OUT, SIZE_DEG)
    r, c, ok = geometry.regular_grid_index(lo, la, grid)
    return np.where(ok, field[r, c], np.nan) - 273.15


def read_time(fetch: remote.Fetcher, src: str, tm: pd.Timestamp, crops, goes_name: str | None,
              mirror: str, m: dict | None = None):
    """Fields and per-crop sampling of one time.

    Returns ``(source_file, fields, sample)`` where ``sample(tid, product)`` gives the
    crop in °C (or None when the channel is not in the file) and ``outside(tid)`` tells
    whether a GOES crop has no pixel on the disk. Raises ``remote.NotFound``.
    """
    m = m if m is not None else {}
    ti = time.time()
    if src == "goes16":
        key = goes_key_from_name(goes_name) if goes_name else remote.goes_scan_key(fetch, msi.GOES_PRODUCT, tm)
        if key is None:
            raise remote.NotFound("no full-disk scan starting at the nominal hour")
        url = f"{remote.GOES_BUCKET}/{key}"
        rh = remote.RemoteH5(url)
        grid = goes_grid_of(rh.h5)
        vars_ = {p: rh.variable(BANDS[src][p]) for p in PRODUCTS}
        m["index_bytes"] = rh.index_bytes
        rh.close()
        cs = vars_["ir"]["chunk_shape"]
        rcs, wanted = {}, set()
        for tid, lon, lat in crops:
            rc = goes_crop_index(lon, lat, grid)
            rcs[tid] = rc
            r, c, ok = rc
            if ok.any():
                cc = np.unique((r[ok] // cs[0]) * 100000 + c[ok] // cs[1])
                wanted.update((int(k // 100000) * cs[0], int(k % 100000) * cs[1]) for k in cc)
        m["t_index"] = time.time() - ti
        td = time.time()
        fields = {p: remote.read_chunks(fetch, url, vars_[p], wanted) for p in PRODUCTS}
        m["n_chunks"] = len(wanted) * len(PRODUCTS)
        m["t_data"] = time.time() - td

        def sample(tid, p, _lon=None, _lat=None):
            return goes_crop_values(fields[p], rcs[tid])

        def outside(tid):
            return not rcs[tid][2].any()

        return key.rsplit("/", 1)[-1], sample, outside
    url = remote.GRIDSAT_URLS[mirror].format(y=tm.year, m=tm.month, d=tm.day, h=tm.hour)
    rh = remote.RemoteH5(url)
    grid = gridsat_grid_of(rh.h5)
    vars_ = {p: rh.variable(BANDS[src][p]) for p in PRODUCTS}
    m["index_bytes"] = rh.index_bytes
    rh.close()
    m["t_index"] = time.time() - ti
    td = time.time()
    fields = {}
    for p, var in vars_.items():
        # an empty variable means the channel is not in this file (early years' irwvp)
        empty = 0 in var["shape"] or not var["chunks"]
        fields[p] = None if empty else remote.read_chunks(fetch, url, var)[0]
    m["n_chunks"] = sum(len(v["chunks"]) for v in vars_.values())
    m["t_data"] = time.time() - td
    pos = {tid: (lon, lat) for tid, lon, lat in crops}

    def sample(tid, p):
        if fields[p] is None:
            return None
        lon, lat = pos[tid]
        return gridsat_crop_values(fields[p], lon, lat, grid)

    return url.rsplit("/", 1)[-1], sample, (lambda tid: False)


# --------------------------------------------------------------------------- worker

_STATE: dict = {}


def _init_worker(conns: int, gridsat_mirror: str):
    _STATE["fetcher"] = remote.Fetcher(conns=conns)
    _STATE["gridsat_mirror"] = gridsat_mirror


def _write(path: Path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".tmp{os.getpid()}")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def process_job(job: dict, out_root: str, work: str) -> dict:
    """Make every value crop of one time and write its index part. Returns metrics."""
    out_root, work = Path(out_root), Path(work)
    fetch: remote.Fetcher = _STATE["fetcher"]
    tm: pd.Timestamp = job["time"]
    src = job["source"]
    t0, c0 = time.time(), time.process_time()
    b0, r0 = fetch.bytes, fetch.requests
    m = {"key": msi.job_key(job), "source": src, "time": f"{tm:%Y-%m-%d %H}", "n_crops": len(job["crops"]),
         "index_bytes": 0, "t_index": 0.0, "t_data": 0.0, "t_encode": 0.0, "n_chunks": 0,
         "files": {p: [0, 0] for p in PRODUCTS}, "clip": 0}
    boxes = {tid: geometry.crop_box(lon, lat, SIZE_DEG) for tid, lon, lat in job["crops"]}
    rows = []

    def row(tid, lon, lat, p, status, source_file, nbytes=0, stats=None):
        f = value_path(out_root, p, tid, tm)
        st = stats or {}
        return {"track_id": tid, "time": tm, "product": p,
                "file": str(f.relative_to(out_root)) if status == "ok" else None,
                "source": src, "source_file": source_file, "lon_c": lon, "lat_c": lat,
                **boxes[tid], "bytes": int(nbytes), "status": status,
                **{k: st.get(k) for k in STAT_COLUMNS}}

    source_file = None
    try:
        source_file, sample, outside = read_time(fetch, src, tm, job["crops"], job.get("goes_name"),
                                                 _STATE["gridsat_mirror"], m)
    except remote.NotFound as exc:
        status = "missing_scan" if src == "goes16" else "missing_file"
        for tid, lon, lat in job["crops"]:
            for p in PRODUCTS:
                rows.append(row(tid, lon, lat, p, status, job.get("goes_name")))
        m["missing"] = str(exc)[:200]
        sample = None
    te = time.time()
    if sample is not None:
        for tid, lon, lat in job["crops"]:
            for p in PRODUCTS:
                v = sample(tid, p)
                if v is None:
                    rows.append(row(tid, lon, lat, p, "not_in_file", source_file))
                    continue
                if not np.isfinite(v).any():
                    rows.append(row(tid, lon, lat, p, "outside_disk" if outside(tid) else "no_data", source_file))
                    continue
                codes, stats = values.encode(v, p)
                data = values.to_bytes(codes)
                _write(value_path(out_root, p, tid, tm), data)
                m["files"][p][0] += 1
                m["files"][p][1] += len(data)
                m["clip"] += stats["n_clip_lo"] + stats["n_clip_hi"]
                rows.append(row(tid, lon, lat, p, "ok", source_file, len(data), stats))
    m["t_encode"] = time.time() - te
    m["data_bytes"] = fetch.bytes - b0
    m["requests"] = fetch.requests - r0
    m["source_file"] = source_file
    m["seconds"] = round(time.time() - t0, 2)
    m["cpu"] = round(time.process_time() - c0, 2)
    part = pd.DataFrame(rows, columns=INDEX_COLUMNS)
    parts = work / "parts"
    parts.mkdir(parents=True, exist_ok=True)
    tmp = parts / f".{m['key']}.tmp{os.getpid()}"
    part.to_parquet(tmp, index=False)
    os.replace(tmp, parts / f"{m['key']}.parquet")
    return m


# --------------------------------------------------------------------------- driver

def load_cm05_index(args) -> pd.DataFrame | None:
    p = args.cm05_index if args.cm05_index is not None else args.processed / "satellite_index.parquet"
    if not Path(p).exists():
        print(f"no CM-05 index at {p}: GOES scans are listed again", flush=True)
        return None
    return pd.read_parquet(p)


def make_jobs(plan: pd.DataFrame, cm05: pd.DataFrame | None) -> list[dict]:
    jobs = msi.jobs_from_plan(plan)
    if cm05 is not None:
        g = cm05[(cm05["source"] == "goes16") & cm05["source_file"].notna()]
        names = g.groupby("time")["source_file"].first()
        names.index = pd.to_datetime(names.index)
        for j in jobs:
            if j["source"] == "goes16" and j["time"] in names.index:
                j["goes_name"] = names.loc[j["time"]]
    return jobs


def run_jobs(jobs: list[dict], args, work: Path) -> dict:
    parts = work / "parts"
    done = {p.stem for p in parts.glob("*.parquet")} if parts.exists() else set()
    todo = [j for j in jobs if msi.job_key(j) not in done]
    print(f"{len(jobs):,} times, {len(done):,} already done, {len(todo):,} to do "
          f"(workers {args.workers}, connections per worker {args.conns})", flush=True)
    t0 = time.time()
    counts = {"times_total": len(jobs), "times_done_before": len(done), "times_done": 0, "failed": 0,
              "files": 0, "file_bytes": 0, "download_bytes": 0, "clipped_pixels": 0}
    with ProcessPoolExecutor(args.workers, initializer=_init_worker,
                             initargs=(args.conns, args.gridsat_mirror)) as ex, \
            open(work / "metrics.jsonl", "a") as mlog, open(work / "failed.jsonl", "a") as flog:
        futs = {ex.submit(process_job, j, str(args.processed), str(work)): j for j in todo}
        for k, fut in enumerate(as_completed(futs), 1):
            j = futs[fut]
            try:
                m = fut.result()
                mlog.write(json.dumps(m) + "\n")
                mlog.flush()
                counts["times_done"] += 1
                counts["files"] += sum(v[0] for v in m["files"].values())
                counts["file_bytes"] += sum(v[1] for v in m["files"].values())
                counts["download_bytes"] += m["data_bytes"] + m["index_bytes"]
                counts["clipped_pixels"] += m["clip"]
            except Exception as exc:
                counts["failed"] += 1
                flog.write(json.dumps({"key": msi.job_key(j), "error": f"{type(exc).__name__}: {exc}"[:500],
                                       "trace": traceback.format_exc()[-1500:],
                                       "at": datetime.now(timezone.utc).isoformat(timespec="seconds")}) + "\n")
                flog.flush()
            if k % 10 == 0 or k == len(todo):
                el = time.time() - t0
                counts.update({"elapsed_s": round(el), "updated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                               "last_time": f"{j['time']:%Y-%m-%d %H} {j['source']}",
                               "eta_h": round(el / k * (len(todo) - k) / 3600, 1)})
                (work / "progress.json").write_text(json.dumps(counts, indent=1))
                print(json.dumps(counts), flush=True)
    return counts


def consolidate(works: list[Path]) -> pd.DataFrame:
    parts = [p for w in works for p in sorted((w / "parts").glob("*.parquet"))]
    if not parts:
        return pd.DataFrame(columns=INDEX_COLUMNS)
    idx = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
    idx = idx.drop_duplicates(subset=["track_id", "time", "product"], keep="last")
    return idx.sort_values(["track_id", "time", "product"], kind="stable").reset_index(drop=True)[INDEX_COLUMNS]


def cmd_legend(args):
    out = args.processed / "satellite_legend.json"
    leg = colours.legend()
    leg["encoding"] = values.legend_encoding()
    out.write_text(json.dumps(leg, indent=1, ensure_ascii=False))
    print(f"wrote {out}")


def cmd_sample(args):
    """The CM-05 sample cyclones, with sizes compared with their CM-05 images."""
    pts, cyc = msi.load_inputs(args.processed)
    plan = msi.build_plan(pts, cyc)
    ids = msi.pick_sample(plan, cyc, args.n_goes, args.n_grid)
    work = args.processed / SAMPLE_WORK_DIR
    work.mkdir(parents=True, exist_ok=True)
    cm05 = load_cm05_index(args)
    jobs = make_jobs(plan[plan["track_id"].isin(ids)], cm05)
    print(f"sample: {len(ids)} cyclones, {len(jobs)} times")
    cmd_legend(args)
    t0 = time.time()
    counts = run_jobs(jobs, args, work)
    counts["wall_s"] = round(time.time() - t0, 1)
    idx = consolidate([work])
    report = {"counts": counts, "cyclones": ids, "by_product": compare_sizes(idx, cm05)}
    (work / "sample_run.json").write_text(json.dumps(report, indent=1, default=str))
    print(json.dumps(report["by_product"], indent=1))


def compare_sizes(idx: pd.DataFrame, cm05: pd.DataFrame | None) -> dict:
    out = {}
    ok = idx[idx["status"] == "ok"]
    for (src, p), g in ok.groupby(["source", "product"]):
        d = {"files": len(g), "mean_kB": round(g["bytes"].mean() / 1e3, 1),
             "clipped_pixels": int(g["n_clip_lo"].sum() + g["n_clip_hi"].sum()),
             "min_C": round(float(g["vmin_obs"].min()), 2), "max_C": round(float(g["vmax_obs"].max()), 2)}
        if cm05 is not None:
            c = cm05[(cm05["status"] == "ok") & (cm05["product"] == p) & (cm05["source"] == src)]
            j = g.merge(c[["track_id", "time", "product", "bytes"]], on=["track_id", "time", "product"],
                        suffixes=("", "_cm05"))
            if len(j):
                d["cm05_webp_mean_kB"] = round(j["bytes_cm05"].mean() / 1e3, 1)
                d["ratio_to_cm05"] = round(j["bytes"].sum() / j["bytes_cm05"].sum(), 2)
        out[f"{src}/{p}"] = d
    return out


def cmd_run(args):
    pts, cyc = msi.load_inputs(args.processed)
    plan = msi.build_plan(pts, cyc)
    jobs = make_jobs(plan, load_cm05_index(args))
    if args.source:
        jobs = [j for j in jobs if j["source"] == args.source]
    work = args.processed / WORK_DIR
    work.mkdir(parents=True, exist_ok=True)
    cmd_legend(args)
    counts = run_jobs(jobs, args, work)
    cmd_index(args)
    print(json.dumps(counts))


def cmd_progress(args):
    work = args.processed / WORK_DIR
    p = work / "progress.json"
    print(p.read_text() if p.exists() else "no progress yet")
    n_parts = len(list((work / "parts").glob("*.parquet"))) if (work / "parts").exists() else 0
    n_fail = len((work / "failed.jsonl").read_text().splitlines()) if (work / "failed.jsonl").exists() else 0
    print(f"index parts: {n_parts:,}; failure lines: {n_fail:,}")


def cmd_index(args):
    idx = consolidate([args.processed / SAMPLE_WORK_DIR, args.processed / WORK_DIR])
    out = args.processed / "satellite_values_index.parquet"
    idx.to_parquet(out, index=False)
    print(f"wrote {out}: {len(idx):,} rows")
    if len(idx):
        print(idx.groupby(["source", "product", "status"]).size().to_string())


def _checks_path(args) -> Path:
    return args.processed / "satellite_values_checks.json"


def _update_checks(args, key: str, result: dict):
    p = _checks_path(args)
    d = json.loads(p.read_text()) if p.exists() else {}
    d[key] = result
    p.write_text(json.dumps(d, indent=1, default=str))


def cmd_check(args):
    """Counts against the plan and the CM-05 index; files on disk; range and clipping."""
    idx = pd.read_parquet(args.processed / "satellite_values_index.parquet")
    pts, cyc = msi.load_inputs(args.processed)
    plan = msi.build_plan(pts, cyc)
    expected = len(plan) * len(PRODUCTS)
    res = {"at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
           "rows": len(idx), "rows_expected": expected,
           "duplicates": int(idx.duplicated(["track_id", "time", "product"]).sum()),
           "by_status": idx.groupby(["source", "product", "status"]).size().rename("n").reset_index().to_dict("records")}
    ok = idx[idx["status"] == "ok"]
    missing_files, size_mismatch = 0, 0
    for r in ok.itertuples():
        f = args.processed / r.file
        if not f.exists():
            missing_files += 1
        elif f.stat().st_size != r.bytes:
            size_mismatch += 1
    on_disk = sum(1 for _ in (args.processed / OUT_DIR).rglob("*.u8.gz")) if (args.processed / OUT_DIR).exists() else 0
    res.update({"files_ok": len(ok), "files_on_disk": on_disk, "missing_files": missing_files,
                "size_mismatch": size_mismatch, "bytes_total": int(ok["bytes"].sum()),
                "clipped_pixels": int(ok["n_clip_lo"].sum() + ok["n_clip_hi"].sum()),
                "crops_with_clipping": int(((ok["n_clip_lo"] + ok["n_clip_hi"]) > 0).sum()),
                "min_C": float(ok["vmin_obs"].min()) if len(ok) else None,
                "max_C": float(ok["vmax_obs"].max()) if len(ok) else None})
    cm05 = load_cm05_index(args)
    if cm05 is not None:
        c = cm05[cm05["product"].isin(PRODUCTS)]
        j = idx.merge(c[["track_id", "time", "product", "status"]], on=["track_id", "time", "product"],
                      how="outer", suffixes=("", "_cm05"), indicator=True)
        diff = j[(j["_merge"] != "both") | (j["status"] != j["status_cm05"])]
        res["vs_cm05"] = {"rows_cm05": len(c), "status_differences": len(diff),
                          "examples": diff.head(20)[["track_id", "time", "product", "status", "status_cm05"]]
                          .astype(str).to_dict("records")}
    res["pass"] = (res["rows"] == expected and res["duplicates"] == 0 and missing_files == 0
                   and size_mismatch == 0 and on_disk == len(ok))
    _update_checks(args, "check", res)
    print(json.dumps(res, indent=1, default=str))


def cmd_verify(args):
    """Re-read random crops from the archives and compare with the stored values."""
    idx = pd.read_parquet(args.processed / "satellite_values_index.parquet")
    ok = idx[idx["status"] == "ok"]
    rng = np.random.default_rng(args.seed)
    picks = []
    for src in ("goes16", "gridsat_b1"):
        g = ok[ok["source"] == src]
        if len(g):
            picks.append(g.iloc[rng.choice(len(g), min(args.n_verify // 2, len(g)), replace=False)])
    sel = pd.concat(picks) if picks else ok.head(0)
    fetch = remote.Fetcher(conns=1)
    out, worst = [], 0.0
    for r in sel.itertuples():
        tm = pd.Timestamp(r.time)
        name = r.source_file if r.source == "goes16" else None
        _, sample, _ = read_time(fetch, r.source, tm, [(int(r.track_id), r.lon_c, r.lat_c)], name, args.gridsat_mirror)
        src_v = sample(int(r.track_id), r.product)
        stored = values.read(args.processed / r.file, r.product)
        e = values.ENCODING[r.product]
        a, b = np.isfinite(src_v), np.isfinite(stored)
        both = a & b
        err = np.abs(np.clip(src_v[both], e["vmin"], e["vmax"]) - stored[both])
        d = {"track_id": int(r.track_id), "time": str(tm), "product": r.product, "source": r.source,
             "same_nodata_mask": bool((a == b).all()), "max_abs_err_K": round(float(err.max()), 4) if err.size else None,
             "mean_abs_err_K": round(float(err.mean()), 4) if err.size else None}
        worst = max(worst, d["max_abs_err_K"] or 0.0)
        out.append(d)
        print(json.dumps(d), flush=True)
    half = max(values.step(p) for p in PRODUCTS) / 2 + 1e-6
    res = {"at": datetime.now(timezone.utc).isoformat(timespec="seconds"), "n": len(out),
           "max_abs_err_K": worst, "limit_K": round(half, 4),
           "pass": bool(out) and worst <= half and all(d["same_nodata_mask"] for d in out), "crops": out}
    _update_checks(args, "verify", res)
    print(json.dumps({k: v for k, v in res.items() if k != "crops"}))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("command", choices=["legend", "sample", "run", "progress", "index", "check", "verify"])
    ap.add_argument("--processed", type=Path, default=data_root() / "processed")
    ap.add_argument("--cm05-index", type=Path, default=None, help="CM-05 satellite_index.parquet")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--conns", type=int, default=1, help="connections per worker")
    ap.add_argument("--gridsat-mirror", choices=sorted(remote.GRIDSAT_URLS), default="aws")
    ap.add_argument("--n-goes", type=int, default=20)
    ap.add_argument("--n-grid", type=int, default=20)
    ap.add_argument("--n-verify", type=int, default=60)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--source", choices=["goes16", "gridsat_b1"], help="run: only this source")
    args = ap.parse_args()
    if args.workers * args.conns > msi.MAX_PARALLEL:
        ap.error(f"workers × conns must be ≤ {msi.MAX_PARALLEL} parallel downloads")
    {"legend": cmd_legend, "sample": cmd_sample, "run": cmd_run, "progress": cmd_progress,
     "index": cmd_index, "check": cmd_check, "verify": cmd_verify}[args.command](args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
