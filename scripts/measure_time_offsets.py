#!/usr/bin/env python3
"""Measure the per-file time offset of the updated database against Mendeley Data V4.

Background: in some monthly files of the updated ERA5 database (received 2026-12-16)
every track has exactly the positions and T42 vorticity of a V4 track, but all its dates
are earlier than V4's by the same number of hours for the whole file. The update's own
``wind10`` field agrees with the old monitor's ERA5 10 m winds only at V4's times
(``scripts/diagnostics/check_time_offset_with_old_wind.py``). Decision of D. Couto de
Souza, 2026-12-16: correct those dates by the offset measured against V4, visibly and
reversibly (C. B. Gramcianinov informed; revisited if she brings new information).

What this script does (both versions read with ``sacatalogue.read_gramcianinov``; the
update with the month-wrap repair and **without** any offset correction):

1. For every update track, find the V4 tracks with exactly the same sequence of source
   longitude, latitude and T42 vorticity. The pair is accepted only if the V4 partner is
   unique and no other update track has the same sequence.
2. For an accepted pair with the same number of points, the offset is
   ``V4 time - update time`` at every point; the track is ``identical`` if it is 0 at
   every point, ``shifted`` if it is the same non-zero whole number of hours at every
   point, ``irregular`` otherwise.
3. A file is listed in the output YAML **only if 100 % of its tracks are ``shifted`` by
   one and the same offset**. Files with mixed offsets, or where some tracks are
   identical, without a partner, ambiguous or irregular, are reported and **not**
   listed (not corrected).

Outputs:
  config/time_offsets_update_2026-12-16.yaml   file name -> offset_hours, tracks (read by
                                               build_catalogue.py)
  <out>/time_offsets_measure.json              per-file status, counts, unlisted files
                                               with shifted tracks and why

Usage (on Swell, from the repository root):
  python scripts/measure_time_offsets.py --v4 data/raw/gramcianinov_v4 \\
      --update data/raw/gramcianinov_update_2026-12-16 \\
      --wind-check data/processed/update_uncorrected/time_offset_wind_check.json \\
      --out data/processed
"""

from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.read_gramcianinov import read_gramcianinov  # noqa: E402

V4_DOI = "10.17632/kwcvfr52hp.4"
DEFAULT_YAML = ROOT / "config" / "time_offsets_update_2026-12-16.yaml"


def value_keys(points: pd.DataFrame) -> dict:
    """track_id -> (digest of the exact lon_source, lat, vor42 sequence in time order, times)."""
    points = points.sort_values(["track_id", "time"], kind="stable")
    out = {}
    for tid, g in points.groupby("track_id", sort=False):
        h = hashlib.sha1()
        for c in ("lon_source", "lat", "vor42"):
            h.update(np.ascontiguousarray(g[c].to_numpy()).tobytes())
        out[int(tid)] = (h.hexdigest(), g["time"].to_numpy())
    return out


def sha256_of(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--v4", default=str(data_root() / "raw" / "gramcianinov_v4"))
    ap.add_argument("--update", default=str(data_root() / "raw" / "gramcianinov_update_2026-12-16"))
    ap.add_argument("--wind-check", default=str(data_root() / "processed" / "update_uncorrected"
                                                / "time_offset_wind_check.json"))
    ap.add_argument("--yaml", default=str(DEFAULT_YAML))
    ap.add_argument("--out", default=str(data_root() / "processed"))
    args = ap.parse_args()

    v4, _ = read_gramcianinov(Path(args.v4), fmt="v4")
    up, _ = read_gramcianinov(Path(args.update), fmt="update", time_offsets=None)
    kv, ku = value_keys(v4), value_keys(up)
    v4_by_key: dict = {}
    for tid, (k, _t) in kv.items():
        v4_by_key.setdefault(k, []).append(tid)
    up_key_count = Counter(k for k, _t in ku.values())
    file_of = up.groupby("track_id")["source_file"].first()

    rows = []
    for tid, (k, t_up) in ku.items():
        partners = v4_by_key.get(k, [])
        row = {"track_id": tid, "file": file_of[tid], "v4_track_id": None, "offset_h": None}
        if not partners:
            row["status"] = "no V4 partner"
        elif len(partners) > 1 or up_key_count[k] > 1:
            row["status"] = "ambiguous partner"
        else:
            t_v4 = kv[partners[0]][1]
            row["v4_track_id"] = int(partners[0])
            if len(t_v4) != len(t_up):
                row["status"] = "irregular"
            else:
                d = np.unique((t_v4 - t_up) / np.timedelta64(1, "h"))
                if len(d) != 1 or d[0] != int(d[0]):
                    row["status"] = "irregular"
                else:
                    row["offset_h"] = int(d[0])
                    row["status"] = "identical" if d[0] == 0 else "shifted"
        rows.append(row)
    tr = pd.DataFrame(rows)

    listed, unlisted = {}, {}
    for f, g in tr.groupby("file"):
        st = g["status"].value_counts().to_dict()
        if not st.get("shifted"):
            continue
        offs = sorted(g.loc[g["status"] == "shifted", "offset_h"].unique().tolist())
        if st.get("shifted") == len(g) and len(offs) == 1:
            listed[f] = {"offset_hours": int(offs[0]), "tracks": int(len(g))}
        else:
            unlisted[f] = {"tracks": int(len(g)), "status": {k: int(v) for k, v in st.items()},
                           "offsets_h": [int(o) for o in offs],
                           "reason": "mixed offsets" if len(offs) > 1 else "not every track shifted"}

    wc = json.loads(Path(args.wind_check).read_text()) if Path(args.wind_check).exists() else None
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")

    # ---- YAML (hand-formatted, so the header comments stay readable) -------------------
    H = [
        "# Per-file time offsets of the updated Gramcianinov ERA5 database (received 2026-12-16).",
        "#",
        "# GENERATED by scripts/measure_time_offsets.py - do not edit by hand.",
        f"# Generated {now} at commit {commit}.",
        "#",
        "# offset_hours = V4 time - update time (hours), the same for every point of every track",
        "# of the file. A file is listed only if 100 % of its tracks equal a V4 track",
        f"# (Mendeley Data V4, doi:{V4_DOI}) exactly in source longitude, latitude and T42",
        "# vorticity, with a unique partner, at times shifted by that one constant offset.",
        "# Times compared after the month-wrap repair. Files with mixed offsets or partial",
        "# matches are not listed (see time_offsets_measure.json in the build folder).",
        "#",
        "# Which dates are right: the update's own wind10 field matches the old monitor's ERA5",
        "# 10 m wind maxima (computed at V4's times) only when aligned on V4's dates",
    ]
    if wc:
        for r in wc["table"]:
            H.append(f"#   {r['group']:<12} aligned on {r['alignment']:<38} mean |dwind10| "
                     f"{r['mean_abs_diff_m_s']} m/s ({r['tracks']} tracks)")
        H.append(f"#   (scripts/diagnostics/check_time_offset_with_old_wind.py, seed {wc['seed']})")
    H += [
        "#",
        "# Decision (D. Couto de Souza, 2026-12-16): correct these dates by the offset measured",
        "# against V4; C. B. Gramcianinov informed; revisited if she brings new information.",
        "# The reader adds offset_hours to `time` after the month-wrap repair, keeps the date as",
        "# written in `time_source`, and flags `time_shifted` / `time_offset_hours` (points) and",
        "# `has_shifted_time` (tracks). Remove this file (or a line) to undo the correction.",
        "",
        "dataset: gramcianinov_tracks_update",
        f"reference: gramcianinov_tracks (Mendeley Data V4, doi:{V4_DOI})",
        "decision: D. Couto de Souza, 2026-12-16",
        "generated_by: scripts/measure_time_offsets.py",
        f"files_listed: {len(listed)}",
        f"tracks_listed: {sum(d['tracks'] for d in listed.values())}",
        "offsets:" + ("" if listed else " {}"),
    ]
    for f in sorted(listed):
        H.append(f"  {f}: {{offset_hours: {listed[f]['offset_hours']}, tracks: {listed[f]['tracks']}}}")
    yaml_path = Path(args.yaml)
    yaml_path.write_text("\n".join(H) + "\n")

    # ---- JSON report ------------------------------------------------------------------
    status_tracks = {k: int(v) for k, v in tr["status"].value_counts().items()}
    res = {
        "generated_at_utc": now, "code_commit": commit,
        "v4": str(Path(args.v4).resolve()), "update": str(Path(args.update).resolve()),
        "yaml": str(yaml_path), "yaml_sha256": sha256_of(yaml_path),
        "update_tracks": int(len(tr)), "tracks_by_status": status_tracks,
        "files_listed": len(listed), "tracks_listed": sum(d["tracks"] for d in listed.values()),
        "offsets_hours_tracks": {str(k): int(v) for k, v in sorted(Counter(
            d["offset_hours"] for d in listed.values() for _ in range(d["tracks"])).items())},
        "listed": listed,
        "files_with_shifted_tracks_not_listed": unlisted,
        "wind_check": wc,
    }
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    (out / "time_offsets_measure.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    print(json.dumps({k: res[k] for k in ("update_tracks", "tracks_by_status", "files_listed", "tracks_listed",
                                          "offsets_hours_tracks")}, indent=1))
    print(f"files with shifted tracks NOT listed: {len(unlisted)}")
    for f, d in unlisted.items():
        print(f"  {f}: {d}")
    print(f"wrote {yaml_path} and {out / 'time_offsets_measure.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
