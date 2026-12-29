#!/usr/bin/env python3
"""Fill the Gramcianinov entries of ``metadata/sources.json`` from measurements.

``--entry gramcianinov_tracks`` (default): Mendeley Data V4. ``--entry
gramcianinov_tracks_update``: the updated database sent by the author (DOI pending);
see :func:`fill_update`.

Nothing is typed by hand: file hashes come from the download manifest, coverage from
the build log (``build_catalogue.py``). Also copies the manifest to
``metadata/gramcianinov_v4_MANIFEST.sha256.txt`` so every file of the download (used or
not) stays traceable in Git without committing data.

Usage (on Swell, after the build):
  python scripts/update_sources.py --raw data/raw/gramcianinov_v4 --processed data/processed \\
      --access-date 2026-12-15
  python scripts/update_sources.py --entry gramcianinov_tracks_update \\
      --raw data/raw/gramcianinov_update_2026-12-16 --processed data/processed \\
      --access-date 2026-12-16 --original-folder /home/danilocs/received_data/2026-12-16_gramcianinov_ExSat
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from sacatalogue.paths import data_root  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=str(data_root() / "raw" / "gramcianinov_v4"))
    ap.add_argument("--processed", default=str(data_root() / "processed"))
    ap.add_argument("--access-date", required=True, help="date of the download (YYYY-MM-DD)")
    ap.add_argument("--sources", default=str(ROOT / "metadata" / "sources.json"))
    ap.add_argument("--entry", default="gramcianinov_tracks",
                    choices=["gramcianinov_tracks", "gramcianinov_tracks_update"])
    ap.add_argument("--original-folder", default=None,
                    help="update only: where the received file was first put on Swell")
    args = ap.parse_args()
    if args.entry == "gramcianinov_tracks_update":
        return fill_update(args)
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


UPDATE_VARIABLES = [
    "track_id (column 1: track id, YYYYXXXX, unchanged)",
    "frame (column 2: time-step number of the tracking run; date = file month start + (frame - 1) h)",
    "time (column 3: date, UTC; month-wrap repair documented in docs/data-format.md, original kept as time_source)",
    "lon (column 4: longitude, 0..360 in the source, normalised to -180..180)",
    "lat (column 5: latitude)",
    "vor42 (column 6: T42 850 hPa relative vorticity at the centre, units and sign as in the source)",
    "mslp_lon_source, mslp_lat_source, mslp (columns 7-9, INFERRED: position and value of the MSLP minimum, hPa; "
    "position -999 when none; stored unchanged, not used by the selection)",
    "wind10_lon_source, wind10_lat_source, wind10 (columns 10-12, INFERRED: position and value of the maximum 10 m "
    "wind speed, m s-1, 0.25 degree grid; stored unchanged, not used by the selection)",
]


def fill_update(args) -> int:
    """Create or refresh the ``gramcianinov_tracks_update`` entry (DOI pending)."""
    raw = Path(args.raw).resolve()
    log = json.loads((Path(args.processed) / "build_log.json").read_text())
    if log["inputs"].get("format") != "update":
        raise SystemExit("build_log.json is not a build of the updated database (--format update)")
    c = log["counts"]
    manifest = raw / "MANIFEST.sha256.txt"
    entries = [line.split("  ", 2) for line in manifest.read_text().splitlines()]
    files = {"MANIFEST.sha256.txt": "sha256:" + hashlib.sha256(manifest.read_bytes()).hexdigest()}
    files.update({rel: "sha256:" + digest for digest, _size, rel in entries})
    shutil.copyfile(manifest, ROOT / "metadata" / "gramcianinov_update_2026-12-16_MANIFEST.sha256.txt")
    zips = [(d, int(n), r) for d, n, r in entries if r.endswith(".zip")]

    reg = json.loads(Path(args.sources).read_text())
    v4 = reg["sources"]["gramcianinov_tracks"]
    e = {
        "kind": "data",
        "name": "Updated ERA5 extratropical cyclone tracks, South Atlantic (ExSAt), Gramcianinov et al. "
                "(unpublished update of the Mendeley Data V4 database)",
        "authors": ["Gramcianinov, Carolina B."],
        "year": None,
        "version": f"update received {args.access_date} (no version label given)",
        "published": None,
        "doi": None,
        "pending": True,
        "doi_note": "Not yet published. The author will publish it on Zenodo; the Zenodo DOI (and year, "
                    "version and full author list) will be added here then.",
        "url": None,
        "repository": None,
        "origin": "sent by C. B. Gramcianinov to D. Couto de Souza",
        "received_date": args.access_date,
        "access_date": args.access_date,
        "license": None,
        "license_note": "No licence was stated with the files. The published V4 is CC BY 4.0; the licence of "
                        "this update is to be set by its Zenodo publication.",
        "received_files": [{"name": r, "bytes": n, "sha256": d} for d, n, r in zips],
        "readme": "none came with the files",
        "files": files,
        "files_note": (f"{len(entries)} files: the zip as received and its {len(entries) - len(zips)} unpacked "
                       "monthly files, copied untouched; full list with sizes in "
                       "metadata/gramcianinov_update_2026-12-16_MANIFEST.sha256.txt."),
        "swell_path": str(raw),
        "swell_original_folder": args.original_folder,
        "role": "Every cyclone track in the catalogue since 2026-12-16 (decision of D. Couto de Souza, "
                "2026-12-15): ERA5 feature tracking (TRACK, Hodges) of 850 hPa relative vorticity, spectrally "
                "filtered to T42, as in V4.",
        "variables": UPDATE_VARIABLES,
        "coverage": {
            "measured_by": f"scripts/build_catalogue.py --format update at commit {log['code']['commit']} "
                           f"({log['built_at_utc']})",
            "reanalysis": "ERA5",
            "area_folder": "ExSAt/ (name as in V4: Extratropical South Atlantic)",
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
            "month_wrap_repaired_tracks_points": [c["month_wrap_repair"]["tracks_read"],
                                                  c["month_wrap_repair"]["points_read"]],
            **({"time_offset_corrected_files_tracks_points": [
                c["time_offset_correction"]["files"], c["time_offset_correction"]["tracks_read"],
                c["time_offset_correction"]["points_read"]]} if "time_offset_correction" in c else {}),
            "added_fields_range": c["extra_fields_read"],
            "mslp_position_missing_points": c["mslp_position_missing_points_read"],
        },
        "transforms": [
            "Only ExSAt ERA5 files are read (sacatalogue.read_gramcianinov, format 'update'); values parsed "
            "without change.",
            "Month-wrap repair of the date: where the time-step number restarts at 1 inside a track, the date "
            "written is one month too early and is moved one month later (documented in docs/data-format.md and "
            "checked against V4 in docs/build-report.md section 6); the date as written is kept as time_source.",
            *([f"Per-file time-offset correction (decision of D. Couto de Souza, 2026-12-16; C. B. Gramcianinov "
               f"informed): after the month-wrap repair, the dates of the {oc['files']} files listed in "
               f"{Path(oc['offsets_file']).relative_to(ROOT) if Path(oc['offsets_file']).is_relative_to(ROOT) else oc['offsets_file']} "
               f"({oc['tracks_read']:,} tracks) are moved later by the file's offset (one offset per file, measured "
               "against V4 by scripts/measure_time_offsets.py: every track of the file equals a V4 track, unique "
               "partner, at times shifted by that constant offset; supported by the wind10 check). Date as "
               "written kept as time_source; flags time_shifted / time_offset_hours (points), has_shifted_time "
               "(tracks). Documented in docs/data-format.md, checked in docs/build-report.md section 6."]
              if (oc := c.get("time_offset_correction")) and oc["files"] else []),
            *v4["transforms"][1:],
        ],
    }
    reg["sources"]["gramcianinov_tracks_update"] = e
    Path(args.sources).write_text(json.dumps(reg, indent=2, ensure_ascii=False) + "\n")
    allowed_null = {"year", "published", "doi", "url", "repository", "license"}
    nulls = [k for k, v in e.items() if v is None and k not in allowed_null]
    print(f"updated {args.sources} -> gramcianinov_tracks_update; {len(files)} files listed; "
          f"unexpected null fields: {nulls}")
    return 1 if nulls else 0


if __name__ == "__main__":
    sys.exit(main())
