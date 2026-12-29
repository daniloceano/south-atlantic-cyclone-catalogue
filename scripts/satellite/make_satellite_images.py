#!/usr/bin/env python3
"""Satellite images centred on every catalogue cyclone at 00 and 12 UTC (front CM-05).

Products (``docs/satellite.md``): ``ir`` and ``wv`` at 00 and 12 UTC, ``tc`` (true
colour) at 12 UTC for GOES-16 only. Cyclones with genesis in 2018–2020 use GOES-16 ABI
L2 ``MCMIPF`` (full-disk scan starting at the nominal hour); 1980–2017 use GridSat-B1
v02r01; 1979 gets none. One 30° × 30° plate carrée crop centred on the track position,
512 × 512 px WebP, coastlines and a 10° grid, no title, no colour bar.

Work is done **time by time**: for each 00/12 UTC time, the chunks of the satellite
file that the crops of every cyclone present at that time need are read with HTTP
range requests (nothing raw is written to disk), every crop is made, then the next
time. Restartable: a time whose index part exists is skipped, and an image that exists
is not made again.

Outputs (under ``--processed``):

  satellite/{product}/{year}/{track_id}_{YYYYMMDDHH}.webp
  satellite_index.parquet       track_id, time, product, file, source, source_file,
                                lon_c, lat_c, west, east, south, north, bytes, status
                                (status: ok | outside_disk | no_data | not_in_file |
                                missing_scan | missing_file)
  satellite_legend.json         colour tables the site draws as colour bars
  {work}/parts/*.parquet        index part per time (restart state)
  {work}/metrics.jsonl          one line per time: bytes, requests, seconds, CPU
  {work}/failed.jsonl           times that failed after retries (retried on rerun)
  {work}/progress.json          counts, updated as the run goes

Usage (on Swell, env sacat312):
  python scripts/satellite/make_satellite_images.py legend
  python scripts/satellite/make_satellite_images.py sample --workers 6
  python scripts/satellite/make_satellite_images.py project
  nohup python scripts/satellite/make_satellite_images.py run --workers 6 > run.log 2>&1 &
  python scripts/satellite/make_satellite_images.py progress
  python scripts/satellite/make_satellite_images.py index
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
sys.path.insert(0, str(ROOT / "scripts"))
from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.satellite import colours, geometry, remote, render  # noqa: E402

SIZE_DEG = 30.0
N_OUT = 512
N_DRAW = 2 * N_OUT          # drawn at 2x, reduced to N_OUT
GOES_PRODUCT = "ABI-L2-MCMIPF"
GOES_FIRST_YEAR, GRIDSAT_FIRST_YEAR = 2018, 1980
MAX_PARALLEL = 6            # mandate: up to 6 parallel downloads
INDEX_COLUMNS = ["track_id", "time", "product", "file", "source", "source_file", "lon_c", "lat_c",
                 "west", "east", "south", "north", "bytes", "status"]
SAMPLE_SEED = 20261218


# --------------------------------------------------------------------------- plan

def source_for_year(year: int) -> str | None:
    if year >= GOES_FIRST_YEAR:
        return "goes16"
    if year >= GRIDSAT_FIRST_YEAR:
        return "gridsat_b1"
    return None


def products_for(source: str, hour: int) -> list[str]:
    if source == "goes16":
        return ["ir", "wv", "tc"] if hour == 12 else ["ir", "wv"]
    return ["ir", "wv"]


def build_plan(points: pd.DataFrame, cyclones: pd.DataFrame) -> pd.DataFrame:
    """Every (track, 00/12 UTC point) that gets images, with its source.

    The source follows the cyclone's genesis year, so a cyclone keeps one look.
    """
    t = pd.to_datetime(points["time"])
    sel = points[(t.dt.hour.isin([0, 12])) & (t.dt.minute == 0) & (t.dt.second == 0)].copy()
    year = cyclones.set_index("track_id")["genesis_time"].dt.year
    sel["source"] = sel["track_id"].map(year).map(source_for_year)
    sel = sel.dropna(subset=["source"])
    return sel[["track_id", "time", "lon", "lat", "source"]].reset_index(drop=True)


def pick_sample(plan: pd.DataFrame, cyclones: pd.DataFrame, n_goes: int = 20, n_grid: int = 20) -> list[int]:
    """Cyclones for the sample: n_goes of 2018–2020, n_grid of 1980–2017 over the decades."""
    rng = np.random.default_rng(SAMPLE_SEED)
    year = cyclones.set_index("track_id")["genesis_time"].dt.year
    ids = pd.Series(pd.unique(plan["track_id"]))
    yrs = ids.map(year)
    pick = list(rng.choice(ids[yrs >= GOES_FIRST_YEAR], n_goes, replace=False))
    bins = [(1980, 1989), (1990, 1999), (2000, 2009), (2010, 2017)]
    per = [n_grid // len(bins) + (1 if i < n_grid % len(bins) else 0) for i in range(len(bins))]
    for (a, b), k in zip(bins, per):
        pick += list(rng.choice(ids[(yrs >= a) & (yrs <= b)], k, replace=False))
    return sorted(int(i) for i in pick)


def jobs_from_plan(plan: pd.DataFrame) -> list[dict]:
    """One job per (source, time): GOES first (in time order), then GridSat backwards."""
    jobs = []
    for (src, tm), g in plan.groupby(["source", "time"], sort=False):
        jobs.append({"source": src, "time": pd.Timestamp(tm),
                     "crops": [(int(r.track_id), float(r.lon), float(r.lat)) for r in g.itertuples()]})
    goes = sorted((j for j in jobs if j["source"] == "goes16"), key=lambda j: j["time"])
    grid = sorted((j for j in jobs if j["source"] == "gridsat_b1"), key=lambda j: j["time"], reverse=True)
    return goes + grid


def job_key(job: dict) -> str:
    return f"{job['source']}_{job['time']:%Y%m%d%H}"


# --------------------------------------------------------------------------- worker

_STATE: dict = {}


def _init_worker(coast_path: str, conns: int, gridsat_mirror: str):
    _STATE["rings"] = render.load_coastlines(coast_path)
    _STATE["fetcher"] = remote.Fetcher(conns=conns)
    _STATE["gridsat_mirror"] = gridsat_mirror


def image_path(out_root: Path, product: str, track_id: int, tm: pd.Timestamp) -> Path:
    return out_root / "satellite" / product / f"{tm.year:04d}" / f"{track_id}_{tm:%Y%m%d%H}.webp"


def _write(path: Path, data: bytes):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(f".tmp{os.getpid()}")
    tmp.write_bytes(data)
    os.replace(tmp, path)


def _sample_goes(arr, rc):
    row, col, ok = rc
    v = arr[row, col]
    return np.where(ok, v, np.nan)


def process_job(job: dict, out_root: str, work: str) -> dict:
    """Make every image of one time and write its index part. Returns the metrics."""
    out_root, work = Path(out_root), Path(work)
    fetch: remote.Fetcher = _STATE["fetcher"]
    rings = _STATE["rings"]
    tm: pd.Timestamp = job["time"]
    src = job["source"]
    prods = products_for(src, tm.hour)
    t0, c0 = time.time(), time.process_time()
    b0, r0 = fetch.bytes, fetch.requests
    m = {"key": job_key(job), "source": src, "time": f"{tm:%Y-%m-%d %H}", "n_crops": len(job["crops"]),
         "index_bytes": 0, "t_index": 0.0, "t_data": 0.0, "t_render": 0.0, "n_chunks": 0,
         "images": {p: [0, 0] for p in prods}}
    rows = []
    boxes = {tid: geometry.crop_box(lon, lat, SIZE_DEG) for tid, lon, lat in job["crops"]}
    todo = [(tid, lon, lat) for tid, lon, lat in job["crops"]
            if any(not image_path(out_root, p, tid, tm).exists() for p in prods)]

    def row(tid, lon, lat, prod, status, source_file, nbytes=0):
        f = image_path(out_root, prod, tid, tm)
        return {"track_id": tid, "time": tm, "product": prod,
                "file": str(f.relative_to(out_root)) if status == "ok" else None,
                "source": src, "source_file": source_file, "lon_c": lon, "lat_c": lat,
                **boxes[tid], "bytes": int(nbytes), "status": status}

    source_file = None
    fields = {}
    grids = {}
    if todo:
        ti = time.time()
        try:
            if src == "goes16":
                key = remote.goes_scan_key(fetch, GOES_PRODUCT, tm)
                if key is None:
                    raise remote.NotFound("no full-disk scan starting at the nominal hour")
                url = f"{remote.GOES_BUCKET}/{key}"
                source_file = key.rsplit("/", 1)[-1]
                rh = remote.RemoteH5(url)
                h = rh.h5
                gp = h["goes_imager_projection"].attrs
                grid = {"lon0": float(np.ravel(gp["longitude_of_projection_origin"])[0]),
                        "x_scale": float(np.ravel(h["x"].attrs["scale_factor"])[0]),
                        "x_offset": float(np.ravel(h["x"].attrs["add_offset"])[0]),
                        "y_scale": float(np.ravel(h["y"].attrs["scale_factor"])[0]),
                        "y_offset": float(np.ravel(h["y"].attrs["add_offset"])[0]),
                        "nx": h["x"].shape[0], "ny": h["y"].shape[0]}
                bands = {"wv": ["CMI_C09"], "ir": ["CMI_C13"], "tc": ["CMI_C01", "CMI_C02", "CMI_C03"]}
                names = sorted({b for p in prods for b in bands[p]})
                vars_ = {b: rh.variable(b) for b in names}
                m["index_bytes"] = rh.index_bytes
                rh.close()
                cs = vars_["CMI_C13"]["chunk_shape"]
                wanted = set()
                for tid, lon, lat in todo:
                    lo, la = geometry.crop_grid(lon, lat, N_DRAW, SIZE_DEG)
                    rc = geometry.goes_pixel_index(lo, la, grid)
                    grids[tid] = rc
                    r, c, ok = rc
                    if ok.any():
                        cc = np.unique((r[ok] // cs[0]) * 100000 + c[ok] // cs[1])
                        wanted.update((int(k // 100000) * cs[0], int(k % 100000) * cs[1]) for k in cc)
                m["t_index"] = time.time() - ti
                td = time.time()
                for b in names:
                    fields[b] = remote.read_chunks(fetch, url, vars_[b], wanted)
                m["n_chunks"] = len(wanted) * len(names)
                m["t_data"] = time.time() - td
            else:
                y, mo, d, hh = tm.year, tm.month, tm.day, tm.hour
                url = remote.GRIDSAT_URLS[_STATE["gridsat_mirror"]].format(y=y, m=mo, d=d, h=hh)
                source_file = url.rsplit("/", 1)[-1]
                rh = remote.RemoteH5(url)
                lat = rh.h5["lat"][:2]
                lon = rh.h5["lon"][:2]
                grid = {"lat0": float(lat[0]), "dlat": float(lat[1] - lat[0]), "nlat": rh.h5["lat"].shape[0],
                        "lon0": float(lon[0]), "dlon": float(lon[1] - lon[0]), "nlon": rh.h5["lon"].shape[0]}
                vars_ = {b: rh.variable(b) for b in ("irwin_cdr", "irwvp")}
                m["index_bytes"] = rh.index_bytes
                rh.close()
                for tid, lon_c, lat_c in todo:
                    lo, la = geometry.crop_grid(lon_c, lat_c, N_DRAW, SIZE_DEG)
                    grids[tid] = geometry.regular_grid_index(lo, la, grid)
                m["t_index"] = time.time() - ti
                td = time.time()
                for b, var in vars_.items():
                    # an empty variable (time dimension 0) means the channel is not in
                    # this file (e.g. no water-vapour satellite in early years)
                    empty = 0 in var["shape"] or not var["chunks"]
                    fields[b] = None if empty else remote.read_chunks(fetch, url, var)[0]
                m["n_chunks"] = sum(len(v["chunks"]) for v in vars_.values())
                m["t_data"] = time.time() - td
        except remote.NotFound as exc:
            status = "missing_scan" if src == "goes16" else "missing_file"
            for tid, lon, lat in job["crops"]:
                for p in prods:
                    rows.append(row(tid, lon, lat, p, status, source_file))
            m["missing"] = str(exc)[:200]
            todo = []
            fields = None
    tr = time.time()
    done_ids = {t for t, _, _ in todo}
    for tid, lon, lat in job["crops"]:
        if fields is None:
            break
        for p in prods:
            path = image_path(out_root, p, tid, tm)
            if path.exists() or tid not in done_ids:  # made by an earlier run
                rows.append(row(tid, lon, lat, p, "ok", source_file, path.stat().st_size))
                continue
            if src == "goes16":
                rc = grids[tid]
                if p == "tc":
                    c1, c2, c3 = (_sample_goes(fields[b], rc) for b in ("CMI_C01", "CMI_C02", "CMI_C03"))
                    rgba = colours.true_colour(c1, c2, c3)
                    valid = np.isfinite(c1) & np.isfinite(c2) & np.isfinite(c3)
                else:
                    v = _sample_goes(fields["CMI_C13" if p == "ir" else "CMI_C09"], rc) - 273.15
                    valid = np.isfinite(v)
                    rgba = colours.apply_lut(v, _lut(p))
                empty_status = "outside_disk" if not rc[2].any() else "no_data"
            else:
                r, c, ok = grids[tid]
                arr = fields["irwin_cdr" if p == "ir" else "irwvp"]
                if arr is None:
                    rows.append(row(tid, lon, lat, p, "not_in_file", source_file))
                    continue
                v = np.where(ok, arr[r, c], np.nan) - 273.15
                valid = np.isfinite(v)
                rgba = colours.apply_lut(v, _lut(p))
                empty_status = "no_data"
            if not valid.any():
                rows.append(row(tid, lon, lat, p, empty_status, source_file))
                continue
            data = render.make_image(rgba, boxes[tid], rings, SIZE_DEG)
            _write(path, data)
            m["images"][p][0] += 1
            m["images"][p][1] += len(data)
            rows.append(row(tid, lon, lat, p, "ok", source_file, len(data)))
    m["t_render"] = time.time() - tr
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


_LUTS: dict = {}


def _lut(product: str):
    if product not in _LUTS:
        _LUTS[product] = colours.build_lut(colours.PRODUCTS[product]["stops"])
    return _LUTS[product]


# --------------------------------------------------------------------------- driver

def load_inputs(processed: Path):
    pts = pd.read_parquet(processed / "catalogue_points.parquet", columns=["track_id", "time", "lon", "lat"])
    cyc = pd.read_parquet(processed / "catalogue_cyclones.parquet", columns=["track_id", "genesis_time"])
    return pts, cyc


def run_jobs(jobs: list[dict], args, work: Path) -> dict:
    parts = work / "parts"
    done = {p.stem for p in parts.glob("*.parquet")} if parts.exists() else set()
    todo = [j for j in jobs if job_key(j) not in done]
    print(f"{len(jobs):,} times, {len(done):,} already done, {len(todo):,} to do "
          f"(workers {args.workers}, connections per worker {args.conns})", flush=True)
    coast = Path(args.natural_earth) / "ne_50m_land.geojson"
    t0 = time.time()
    counts = {"times_total": len(jobs), "times_done_before": len(done), "times_done": 0, "failed": 0,
              "images": 0, "image_bytes": 0, "download_bytes": 0}
    with ProcessPoolExecutor(args.workers, initializer=_init_worker,
                             initargs=(str(coast), args.conns, args.gridsat_mirror)) as ex, \
            open(work / "metrics.jsonl", "a") as mlog, open(work / "failed.jsonl", "a") as flog:
        futs = {ex.submit(process_job, j, str(args.processed), str(work)): j for j in todo}
        for k, fut in enumerate(as_completed(futs), 1):
            j = futs[fut]
            try:
                m = fut.result()
                mlog.write(json.dumps(m) + "\n")
                mlog.flush()
                counts["times_done"] += 1
                counts["images"] += sum(v[0] for v in m["images"].values())
                counts["image_bytes"] += sum(v[1] for v in m["images"].values())
                counts["download_bytes"] += m["data_bytes"] + m["index_bytes"]
            except Exception as exc:
                counts["failed"] += 1
                flog.write(json.dumps({"key": job_key(j), "error": f"{type(exc).__name__}: {exc}"[:500],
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


def consolidate(processed: Path, works: list[Path]) -> pd.DataFrame:
    """Index of every image (and of every missing one, with the reason)."""
    parts = [p for w in works for p in sorted((w / "parts").glob("*.parquet"))]
    if not parts:
        return pd.DataFrame(columns=INDEX_COLUMNS)
    idx = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
    # one row per image: a later part supersedes an earlier one, but a row that names
    # its source file wins over one that does not (an image made by an earlier run)
    idx["_named"] = idx["source_file"].notna()
    idx = idx.sort_values("_named", kind="stable").drop_duplicates(
        subset=["track_id", "time", "product"], keep="last").drop(columns="_named")
    idx = idx.sort_values(["track_id", "time", "product"], kind="stable").reset_index(drop=True)
    return idx[INDEX_COLUMNS]


def cmd_legend(args):
    out = args.processed / "satellite_legend.json"
    out.write_text(json.dumps(colours.legend(), indent=1, ensure_ascii=False))
    print(f"wrote {out}")


def cmd_sample(args):
    pts, cyc = load_inputs(args.processed)
    plan = build_plan(pts, cyc)
    ids = pick_sample(plan, cyc, args.n_goes, args.n_grid)
    work = args.processed / "satellite_sample_work"
    work.mkdir(parents=True, exist_ok=True)
    (work / "sample_tracks.json").write_text(json.dumps(ids))
    jobs = jobs_from_plan(plan[plan["track_id"].isin(ids)])
    print(f"sample: {len(ids)} cyclones, {len(jobs)} times")
    cmd_legend(args)
    t0 = time.time()
    counts = run_jobs(jobs, args, work)
    counts["wall_s"] = round(time.time() - t0, 1)
    (work / "sample_run.json").write_text(json.dumps({"counts": counts, "workers": args.workers,
                                                      "conns": args.conns, "mirror": args.gridsat_mirror}, indent=1))


def _goes_chunks_for_job(job, cs=(226, 226), n=128):
    """Chunks of the GOES full disk a job's crops need (geometry only, no download)."""
    grid = {"lon0": -75.0, "x_scale": 5.6e-05, "x_offset": -0.151844, "y_scale": -5.6e-05,
            "y_offset": 0.151844, "nx": 5424, "ny": 5424}
    wanted = set()
    for _tid, lon, lat in job["crops"]:
        lo, la = geometry.crop_grid(lon, lat, n, SIZE_DEG)
        r, c, ok = geometry.goes_pixel_index(lo, la, grid)
        if ok.any():
            wanted.update(zip((r[ok] // cs[0]).tolist(), (c[ok] // cs[1]).tolist()))
    return len(wanted)


def cmd_project(args):
    """Projection for the whole catalogue from the sample measurements."""
    work = args.processed / "satellite_sample_work"
    ms = [json.loads(line) for line in (work / "metrics.jsonl").read_text().splitlines() if line.strip()]
    run = json.loads((work / "sample_run.json").read_text())
    ms = [m for m in ms if not m.get("missing")]
    pts, cyc = load_inputs(args.processed)
    plan = build_plan(pts, cyc)
    jobs = jobs_from_plan(plan)
    out = {"sample": {"cyclones": len(json.loads((work / "sample_tracks.json").read_text())),
                      "times": len(ms), "workers": run["workers"], "conns": run["conns"],
                      "wall_s": run["counts"].get("wall_s")}}
    per_src = {}
    for src in ("goes16", "gridsat_b1"):
        s = [m for m in ms if m["source"] == src]
        if not s:
            continue
        img = {}
        for p in ("ir", "wv", "tc"):
            n = sum(m["images"].get(p, [0, 0])[0] for m in s)
            b = sum(m["images"].get(p, [0, 0])[1] for m in s)
            if n:
                img[p] = {"images": n, "mean_kB": round(b / n / 1e3, 1)}
        dl = sum(m["data_bytes"] + m["index_bytes"] for m in s)
        tdl = sum(m["t_index"] + m["t_data"] for m in s)
        crops = sum(m["n_crops"] for m in s)
        per_src[src] = {
            "times": len(s), "crops": crops, "images": img,
            "download_MB_per_time": round(dl / len(s) / 1e6, 2),
            "index_MB_per_time": round(sum(m["index_bytes"] for m in s) / len(s) / 1e6, 2),
            "download_s_per_time": round(tdl / len(s), 2),
            "MB_per_s_per_worker": round(dl / 1e6 / max(tdl, 1e-9), 2),
            "render_cpu_s_per_crop": round(sum(m["t_render"] for m in s) / max(crops, 1), 3),
            "wall_s_per_time": round(sum(m["seconds"] for m in s) / len(s), 2),
            "cpu_s_per_time": round(sum(m["cpu"] for m in s) / len(s), 2),
        }
        if src == "goes16":
            nch = sum(m["n_chunks"] for m in s)
            per_src[src]["data_bytes_per_band_chunk"] = round(sum(m["data_bytes"] - 0 for m in s) / max(nch, 1))
            per_src[src]["chunks_per_time"] = round(nch / len(s), 1)
    out["measured"] = per_src
    # projection
    proj = {}
    W = run["workers"]
    for src, meas in per_src.items():
        jj = [j for j in jobs if j["source"] == src]
        n_times = len(jj)
        n_crops = sum(len(j["crops"]) for j in jj)
        n_img = {p: 0 for p in ("ir", "wv", "tc")}
        for j in jj:
            for p in products_for(src, j["time"].hour):
                n_img[p] += len(j["crops"])
        ok_frac = {}
        for p, d in meas["images"].items():
            planned_sample = sum(m["n_crops"] for m in ms if m["source"] == src
                                 and p in products_for(src, int(m["time"][-2:])))
            ok_frac[p] = d["images"] / max(planned_sample, 1)
        gb = sum(n_img[p] * ok_frac.get(p, 0) * meas["images"].get(p, {}).get("mean_kB", 0) / 1e6 for p in n_img)
        if src == "goes16":
            band_chunks = 0
            for j in jj:
                nb = 5 if j["time"].hour == 12 else 2
                band_chunks += _goes_chunks_for_job(j) * nb
            raw = band_chunks * meas["data_bytes_per_band_chunk"] + n_times * meas["index_MB_per_time"] * 1e6
        else:
            raw = n_times * meas["download_MB_per_time"] * 1e6
        dl_s = raw / 1e6 / meas["MB_per_s_per_worker"] + n_times * 0  # index time is inside the rate
        render_s = n_crops * meas["render_cpu_s_per_crop"]
        proj[src] = {"times": n_times, "crops": n_crops,
                     "images_planned": n_img, "ok_fraction_in_sample": {k: round(v, 3) for k, v in ok_frac.items()},
                     "images_expected": int(sum(n_img[p] * ok_frac.get(p, 0) for p in n_img)),
                     "image_GB": round(gb, 2), "download_GB": round(raw / 1e9, 1),
                     "days_with_workers": round((dl_s + render_s) / W / 86400, 2)}
    tot = {"images_expected": sum(p["images_expected"] for p in proj.values()),
           "image_GB": round(sum(p["image_GB"] for p in proj.values()), 2),
           "download_TB": round(sum(p["download_GB"] for p in proj.values()) / 1e3, 3),
           "days": round(sum(p["days_with_workers"] for p in proj.values()), 2), "workers": W}
    st = os.statvfs(args.processed)
    tot["free_GB_target_fs"] = round(st.f_bavail * st.f_frsize / 1e9, 1)
    tot["limits"] = {"image_GB<=30": tot["image_GB"] <= 30,
                     "free>=3x_images+scratch": tot["free_GB_target_fs"] >= 3 * tot["image_GB"] + 1,
                     "days<=7": tot["days"] <= 7}
    out["projection"] = proj
    out["total"] = tot
    (work / "projection.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def cmd_run(args):
    pts, cyc = load_inputs(args.processed)
    plan = build_plan(pts, cyc)
    jobs = jobs_from_plan(plan)
    if args.source:
        jobs = [j for j in jobs if j["source"] == args.source]
    work = args.processed / "satellite_work"
    work.mkdir(parents=True, exist_ok=True)
    cmd_legend(args)
    counts = run_jobs(jobs, args, work)
    cmd_index(args)
    print(json.dumps(counts))


def cmd_progress(args):
    work = args.processed / "satellite_work"
    p = work / "progress.json"
    print(p.read_text() if p.exists() else "no progress yet")
    n_parts = len(list((work / "parts").glob("*.parquet"))) if (work / "parts").exists() else 0
    n_fail = len((work / "failed.jsonl").read_text().splitlines()) if (work / "failed.jsonl").exists() else 0
    print(f"index parts: {n_parts:,}; failure lines: {n_fail:,}")


def cmd_index(args):
    idx = consolidate(args.processed, [args.processed / "satellite_sample_work", args.processed / "satellite_work"])
    out = args.processed / "satellite_index.parquet"
    idx.to_parquet(out, index=False)
    print(f"wrote {out}: {len(idx):,} rows")
    if len(idx):
        print(idx.groupby(["source", "product", "status"]).size().to_string())


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("command", choices=["legend", "sample", "project", "run", "progress", "index"])
    ap.add_argument("--processed", type=Path, default=data_root() / "processed")
    ap.add_argument("--natural-earth", type=Path, default=data_root() / "external" / "natural_earth")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--conns", type=int, default=1, help="connections per worker")
    ap.add_argument("--gridsat-mirror", choices=sorted(remote.GRIDSAT_URLS), default="aws")
    ap.add_argument("--n-goes", type=int, default=20)
    ap.add_argument("--n-grid", type=int, default=20)
    ap.add_argument("--source", choices=["goes16", "gridsat_b1"], help="run: only this source")
    args = ap.parse_args()
    if args.workers * args.conns > MAX_PARALLEL:
        ap.error(f"workers × conns must be ≤ {MAX_PARALLEL} parallel downloads")
    {"legend": cmd_legend, "sample": cmd_sample, "project": cmd_project, "run": cmd_run,
     "progress": cmd_progress, "index": cmd_index}[args.command](args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
