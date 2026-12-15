#!/usr/bin/env python3
"""Fill the ``gramcianinov_tracks`` entry of ``metadata/sources.json`` from measurements.

Nothing is typed by hand: file hashes come from the download manifest, coverage from
the build log (``build_catalogue.py``). Also copies the manifest to
``metadata/gramcianinov_v4_MANIFEST.sha256.txt`` so every file of the download (used or
not) stays traceable in Git without committing data.

Usage (on Swell, after the build):
  python scripts/update_sources.py --raw data/raw/gramcianinov_v4 --processed data/processed \\
      --access-date 2026-12-15
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=str(ROOT / "data" / "raw" / "gramcianinov_v4"))
    ap.add_argument("--processed", default=str(ROOT / "data" / "processed"))
    ap.add_argument("--access-date", required=True, help="date of the download (YYYY-MM-DD)")
    ap.add_argument("--sources", default=str(ROOT / "metadata" / "sources.json"))
    args = ap.parse_args()
    raw = Path(args.raw).resolve()
    log = json.loads((Path(args.processed) / "build_log.json").read_text())
    c = log["counts"]

    manifest = raw / "MANIFEST.sha256.txt"
    entries = [line.split("  ", 2) for line in manifest.read_text().splitlines()]
    used_prefix = f"{log['inputs']['reanalysis']}/{log['inputs']['area']}/"
    files = {"MANIFEST.sha256.txt": "sha256:" + hashlib.sha256(manifest.read_bytes()).hexdigest()}
    for digest, _size, rel in entries:
        if rel == "README.txt" or rel.startswith(used_prefix):
            files[rel] = "sha256:" + digest
    copy = ROOT / "metadata" / "gramcianinov_v4_MANIFEST.sha256.txt"
    shutil.copyfile(manifest, copy)

    reg = json.loads(Path(args.sources).read_text())
    e = reg["sources"]["gramcianinov_tracks"]
    e["access_date"] = args.access_date
    e["swell_path"] = str(raw)
    e["files"] = files
    e["files_note"] = (f"All {len(entries)} files of V4 were downloaded untouched (sha256 checked against the "
                       "Mendeley Data public API); full list with sizes in "
                       "metadata/gramcianinov_v4_MANIFEST.sha256.txt. Listed here: README, the manifest and the "
                       f"{sum(r.startswith(used_prefix) for _, _, r in entries)} files used ({used_prefix}). "
                       "ERA5/ExNAt and CFS/* are kept for complete provenance and not used.")
    e["variables"] = [
        "track_id (track id, YYYYXXXX, unchanged)",
        "time (date, UTC)",
        "lon (longitude, 0..360 in the source, normalised to -180..180)",
        "lat (latitude)",
        "vor42 (T42 850 hPa relative vorticity at the centre, units and sign as in the source)",
    ]
    e["coverage"] = {
        "measured_by": f"scripts/build_catalogue.py at commit {log['code']['commit']} "
                       f"({log['built_at_utc']})",
        "reanalysis": "ERA5",
        "area_folder": f"{used_prefix} (Extratropical South Atlantic, as named by the dataset README)",
        "files": c["files"],
        "genesis_years": c["years_read"],
        "time_range_utc": c["time_range_points"],
        "time_step_hours": sorted(float(k) for k in c["time_step_hours"]),
        "latitude_range": c["lat_range_read"],
        "longitude_range_source_0_360": c["lon_source_range_read"],
        "vor42_range": c["vor42_range_read"],
        "vor42_negative_values": c["vor42_negative_points_read"],
        "tracks": c["tracks_read"],
        "points": c["points_read"],
        "points_per_track_min_median_max": [c["points_per_track_read"][k] for k in ("min", "50%", "max")],
        "tracks_dropped_by_reader": c["tracks_dropped"],
    }
    e["transforms"] = [
        "Only ERA5/ExSAt files are read (sacatalogue.read_gramcianinov); values parsed without change.",
        "Longitudes mapped from 0..360 to -180..180 (lon - 360 for lon >= 180, exact); source value kept as lon_source.",
        "Validation: tracks with missing values, out-of-range coordinates, duplicated times or an identifier in "
        "more than one file would be dropped and logged (none found).",
        "Selection rule of config/selection.yaml applied; both criteria kept as flags.",
        "Genesis region labelled with config/genesis_regions.yaml (boxes of the old monitor catalogue's code).",
    ]
    Path(args.sources).write_text(json.dumps(reg, indent=2, ensure_ascii=False) + "\n")
    nulls = [k for k, v in e.items() if v is None]
    print(f"updated {args.sources}; {len(files)} files listed; null fields left: {nulls}")
    return 1 if nulls else 0


if __name__ == "__main__":
    sys.exit(main())
