#!/usr/bin/env python3
"""Build the catalogue tables from the Gramcianinov et al. ERA5 tracks.

Input (``--format``): ``update`` (default since 2026-12-16), the updated database sent by
C. B. Gramcianinov (``data/raw/gramcianinov_update_2026-12-16``), or ``v4``, Mendeley
Data V4 (``data/raw/gramcianinov_v4``). The selection rule is the same for both.

Steps: read every ERA5 South Atlantic (``ExSAt``) monthly file and validate it
(``sacatalogue.read_gramcianinov``; for ``update``: month-wrap repair, then the per-file
time offset of ``--time-offsets``, default ``config/time_offsets_update_2026-12-16.yaml``,
decision of 2026-12-16) -> flag every point and select tracks with the
rule of ``config/selection.yaml`` (``sacatalogue.select``) -> label the genesis region
(``config/genesis_regions.yaml``) -> write the tables and a JSON build log.

Outputs (in ``--out``):
  catalogue_points.parquet    all points of the selected tracks, with on_continent and
                              in_south_atlantic
  catalogue_cyclones.parquet  one row per selected track
  build_log.json              inputs (sha256), code commit, counts, dropped tracks, timing

Usage (on Swell, from the repository root):
  python scripts/build_catalogue.py --format update --out data/processed
  python scripts/build_catalogue.py --format v4 --out data/processed/v4
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue import __version__  # noqa: E402
from sacatalogue.masks import Masks  # noqa: E402
from sacatalogue.read_gramcianinov import FORMATS, read_gramcianinov, track_files  # noqa: E402
from sacatalogue.regions import boundary_cases, genesis_region  # noqa: E402
from sacatalogue.select import flag_points, select_tracks  # noqa: E402


DEFAULT_RAW = {"update": "raw/gramcianinov_update_2026-12-16", "v4": "raw/gramcianinov_v4"}
DEFAULT_OFFSETS = "config/time_offsets_update_2026-12-16.yaml"


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git_state() -> dict:
    def run(*args):
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    return {"commit": run("rev-parse", "HEAD"), "branch": run("rev-parse", "--abbrev-ref", "HEAD"),
            "dirty": bool(run("status", "--porcelain", "--untracked-files=no"))}


def check_manifest(raw: Path, files: list[Path], hashes: dict) -> str:
    """Compare input hashes with the download manifest, if there is one."""
    manifest = raw / "MANIFEST.sha256.txt"
    if not manifest.exists():
        return "no manifest found"
    listed = {}
    for line in manifest.read_text().splitlines():
        digest, _size, rel = line.split("  ", 2)
        listed[rel] = digest
    for f in files:
        rel = f.relative_to(raw).as_posix()
        if listed.get(rel) != hashes[rel]:
            raise SystemExit(f"input {rel} does not match {manifest}")
    return f"all {len(files)} inputs match {manifest.name} (sha256 {sha256_of(manifest)})"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--format", choices=sorted(FORMATS), default="update",
                    help="version of the track database (see module doc)")
    ap.add_argument("--raw", default=None,
                    help=f"dataset folder (default, under the data root: {DEFAULT_RAW})")
    ap.add_argument("--source", default="ERA5")
    ap.add_argument("--area", default="ExSAt")
    ap.add_argument("--selection", default=str(ROOT / "config" / "selection.yaml"))
    ap.add_argument("--regions", default=str(ROOT / "config" / "genesis_regions.yaml"))
    ap.add_argument("--natural-earth", default=str(data_root() / "external" / "natural_earth"))
    ap.add_argument("--time-offsets", default=None,
                    help=f"per-file time offsets for --format update (default: {DEFAULT_OFFSETS}; "
                         "'none' = no offset correction)")
    ap.add_argument("--out", default=str(data_root() / "processed"))
    args = ap.parse_args()

    t0 = time.perf_counter()
    timing = {}
    if args.raw is None:
        args.raw = str(data_root() / DEFAULT_RAW[args.format])
    fmt = FORMATS[args.format]
    if args.format == "update" and args.time_offsets is None:
        args.time_offsets = str(ROOT / DEFAULT_OFFSETS)
    if args.time_offsets in ("none", "") or args.format != "update":
        args.time_offsets = None
    raw, out = Path(args.raw), Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    selection_cfg = yaml.safe_load(Path(args.selection).read_text())
    regions_cfg = yaml.safe_load(Path(args.regions).read_text())
    ne_dir = Path(args.natural_earth)
    ne_files = [ne_dir / selection_cfg["natural_earth"]["land"],
                ne_dir / selection_cfg["natural_earth"]["countries"]]

    files = track_files(raw, args.source, args.area, fmt)
    hashes = {f.relative_to(raw).as_posix(): sha256_of(f) for f in files}
    manifest_check = check_manifest(raw, files, hashes)
    timing["hash_inputs_s"] = round(time.perf_counter() - t0, 2)

    t = time.perf_counter()
    points, report = read_gramcianinov(raw, args.source, args.area, files=files, fmt=fmt,
                                       time_offsets=args.time_offsets)
    timing["read_s"] = round(time.perf_counter() - t, 2)

    t = time.perf_counter()
    masks = Masks.from_config(selection_cfg, ne_dir)
    flagged = flag_points(points, masks)
    summary = select_tracks(points, masks)
    timing["select_s"] = round(time.perf_counter() - t, 2)

    # Consistency: the per-track flags must agree with the per-point flags.
    g = flagged.groupby("track_id")
    first_on_cont = flagged.sort_values(["track_id", "time"]).groupby("track_id")["on_continent"].first()
    s = summary.set_index("track_id")
    assert (s["touches_south_atlantic"] == g["in_south_atlantic"].any().loc[s.index]).all()
    assert (s["genesis_on_continent"] == first_on_cont.loc[s.index]).all()

    selected_ids = summary.loc[summary["selected"], "track_id"]
    pts = flagged[flagged["track_id"].isin(selected_ids)].sort_values(["track_id", "time"]).reset_index(drop=True)

    cyc = summary[summary["selected"]].drop(columns=["selected"]).copy()
    span = pts.groupby("track_id")["time"].agg(first_time="min", last_time="max")
    files_of = pts.groupby("track_id")["source_file"].first()
    cyc = cyc.join(span, on="track_id").join(files_of, on="track_id")
    cyc["lifetime_hours"] = (cyc["last_time"] - cyc["first_time"]) / pd.Timedelta(hours=1)
    extra_cols = []
    if "time_repaired" in pts:
        cyc = cyc.join(pts.groupby("track_id")["time_repaired"].any().rename("has_repaired_time"),
                       on="track_id")
        cyc = cyc.join(pts.groupby("track_id")["time_shifted"].any().rename("has_shifted_time"),
                       on="track_id")
        extra_cols = ["has_repaired_time", "has_shifted_time"]
    regions = regions_cfg["regions"]
    cyc["genesis_region"] = genesis_region(cyc["genesis_lon"], cyc["genesis_lat"], regions).to_numpy()
    edge = boundary_cases(cyc["genesis_lon"], cyc["genesis_lat"], regions)
    edge_ids = [int(cyc["track_id"].iloc[i]) for i in edge]
    cyc = cyc[["track_id", "genesis_time", "genesis_lon", "genesis_lat", "genesis_on_continent",
               "touches_south_atlantic", "genesis_region", "n_points", "n_points_south_atlantic",
               "first_time", "last_time", "lifetime_hours", *extra_cols, "source_file"]]
    cyc = cyc.sort_values("track_id").reset_index(drop=True)
    assert (cyc["genesis_time"] == cyc["first_time"]).all()

    t = time.perf_counter()
    points_path, cyclones_path = out / "catalogue_points.parquet", out / "catalogue_cyclones.parquet"
    pts.to_parquet(points_path, index=False)
    cyc.to_parquet(cyclones_path, index=False)
    timing["write_s"] = round(time.perf_counter() - t, 2)

    # Counts (measured, never typed by hand).
    a, b = cyc["genesis_on_continent"], cyc["touches_south_atlantic"]
    all_years = summary["genesis_time"].dt.year
    sel = cyc["genesis_time"]
    counts = {
        "files": len(files),
        "points_read": report.points_read,
        "tracks_read": report.tracks_read,
        "tracks_dropped": len(report.dropped),
        "tracks_after_validation": int(len(summary)),
        "points_after_validation": int(len(points)),
        "selected_tracks": int(len(cyc)),
        "selected_points": int(len(pts)),
        "by_criterion": {
            "continent_only": int((a & ~b).sum()),
            "south_atlantic_only": int((~a & b).sum()),
            "both": int((a & b).sum()),
        },
        "genesis_region": {str(k): int(v) for k, v in
                           cyc["genesis_region"].fillna("none").value_counts().sort_index().items()},
        "genesis_region_boundary_cases": edge_ids,
        "years_read": [int(all_years.min()), int(all_years.max())],
        "years_selected": [int(sel.dt.year.min()), int(sel.dt.year.max())],
        "time_range_points": [str(points["time"].min()), str(points["time"].max())],
        "per_year_read": {int(k): int(v) for k, v in all_years.value_counts().sort_index().items()},
        "per_year_selected": {int(k): int(v) for k, v in sel.dt.year.value_counts().sort_index().items()},
        "per_month_selected": {int(k): int(v) for k, v in sel.dt.month.value_counts().sort_index().items()},
        "time_step_hours": {str(k): int(v) for k, v in
                            (points.groupby("track_id")["time"].diff().dropna() / pd.Timedelta(hours=1))
                            .value_counts().sort_index().items()},
        "points_per_track_read": {k: float(v) for k, v in
                                  points.groupby("track_id").size().describe()[["min", "50%", "max"]].items()},
        "lat_range_read": [float(points["lat"].min()), float(points["lat"].max())],
        "lon_source_range_read": [float(points["lon_source"].min()), float(points["lon_source"].max())],
        "vor42_range_read": [float(points["vor42"].min()), float(points["vor42"].max())],
        "vor42_negative_points_read": int((points["vor42"] < 0).sum()),
    }
    if "time_repaired" in points:
        rep = points[points["time_repaired"]]
        counts["month_wrap_repair"] = {
            "tracks_read": int(rep["track_id"].nunique()), "points_read": int(len(rep)),
            "tracks_selected": int(pts.loc[pts["time_repaired"], "track_id"].nunique()),
            "points_selected": int(pts["time_repaired"].sum())}
        sh = points[points["time_shifted"]]
        counts["time_offset_correction"] = {
            "offsets_file": args.time_offsets,
            "files": int(sh["source_file"].nunique()),
            "tracks_read": int(sh["track_id"].nunique()), "points_read": int(len(sh)),
            "tracks_selected": int(pts.loc[pts["time_shifted"], "track_id"].nunique()),
            "points_selected": int(pts["time_shifted"].sum()),
            "offset_hours_tracks_read": {str(k): int(v) for k, v in
                                         sh.groupby("track_id")["time_offset_hours"].first()
                                         .value_counts().sort_index().items()}}
        counts["extra_fields_read"] = {
            c: {"min": float(points[c].min()), "max": float(points[c].max())}
            for c in ("mslp", "wind10", "mslp_lon_source", "mslp_lat_source",
                      "wind10_lon_source", "wind10_lat_source")}
        counts["mslp_position_missing_points_read"] = int((points["mslp_lon_source"] == -999).sum())

    log = {
        "built_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "host": platform.node(),
        "python": platform.python_version(),
        "package_version": __version__,
        "code": git_state(),
        "libraries": {"pandas": pd.__version__, "numpy": np.__version__,
                      "pyarrow": __import__("pyarrow").__version__,
                      "shapely": __import__("shapely").__version__},
        "arguments": vars(args),
        "inputs": {
            "dataset": fmt.dataset,
            "format": fmt.name,
            "raw_folder": str(raw.resolve()),
            "reanalysis": args.source, "area": args.area,
            "manifest_check": manifest_check,
            "track_files_sha256": hashes,
            "config": {Path(p).name: sha256_of(Path(p))
                       for p in (args.selection, args.regions, args.time_offsets) if p},
            "natural_earth": {p.name: sha256_of(p) for p in ne_files},
        },
        "outputs": {p.name: {"sha256": sha256_of(p), "bytes": p.stat().st_size}
                    for p in (points_path, cyclones_path)},
        "counts": counts,
        "read_report": report.as_dict(),
        "timing_s": {**timing, "total_s": round(time.perf_counter() - t0, 2)},
    }
    (out / "build_log.json").write_text(json.dumps(log, indent=1, default=str) + "\n")
    print(json.dumps({k: counts[k] for k in ("tracks_read", "tracks_dropped", "selected_tracks",
                                             "by_criterion", "genesis_region")}, indent=1))
    print(f"wrote {points_path}, {cyclones_path}, {out / 'build_log.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
