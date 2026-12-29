#!/usr/bin/env python3
"""Life-cycle phases (CycloPhaser) for every track of the catalogue build.

Front CM-05. Reads ``catalogue_points.parquet`` and writes, next to it:

  catalogue_phases.parquet   track_id, time, phase (one row per catalogue point)
  phases_log.json            CycloPhaser version, configuration file and sha256, code
                             commit, input sha256, counts per phase, failures, timing

The configuration is ``config/cyclophaser_params-track.yaml`` (verbatim copy of the
CycloPhaser calibration preset ``params-track``; see src/sacatalogue/phases.py and
docs/phases.md). Nothing in the catalogue tables is changed.

Usage (on Swell):
  python scripts/run_cyclophaser.py --processed data/processed --workers 16
  python scripts/run_cyclophaser.py --processed data/processed --limit 200   # trial
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_catalogue import git_state, sha256_of  # noqa: E402
from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.phases import load_params, phases_for_points  # noqa: E402

DEFAULT_PARAMS = ROOT / "config" / "cyclophaser_params-track.yaml"


def _work(args):
    chunk, params = args
    import warnings
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        table, failures = phases_for_points(chunk, params)
    msgs = Counter(f"{w.category.__name__}: {str(w.message)[:160]}" for w in caught)
    return table, failures, msgs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--processed", type=Path, default=data_root() / "processed")
    ap.add_argument("--params", type=Path, default=DEFAULT_PARAMS)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--limit", type=int, default=0, help="only the first N tracks (trial run)")
    ap.add_argument("--out-name", default="catalogue_phases.parquet")
    ap.add_argument("--use-filter", choices=["preset", "false"], default="preset",
                    help="'preset': use the configuration file as is (default); 'false': "
                         "override use_filter=False (decision recorded in docs/phases.md)")
    args = ap.parse_args()

    import cyclophaser
    from importlib.metadata import version
    cp_version = version("cyclophaser")

    t0 = time.time()
    started = datetime.now(timezone.utc)
    points_path = args.processed / "catalogue_points.parquet"
    params = load_params(args.params)
    overrides = {}
    if args.use_filter == "false":
        overrides["use_filter"] = False
        params["use_filter"] = False
    pts = pd.read_parquet(points_path, columns=["track_id", "time", "vor42"])
    ids = pd.unique(pts["track_id"])
    if args.limit:
        ids = ids[: args.limit]
        pts = pts[pts["track_id"].isin(ids)]
    print(f"{len(ids):,} tracks, {len(pts):,} points; cyclophaser {cp_version}")

    groups = np.array_split(ids, max(1, args.workers * 8))
    by_id = pts.groupby("track_id", sort=False)
    jobs = [(pd.concat([by_id.get_group(i) for i in g]), params) for g in groups if len(g)]
    tables, failures, warn = [], [], Counter()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for k, (tab, fail, msgs) in enumerate(ex.map(_work, jobs), 1):
            tables.append(tab)
            failures += fail
            warn.update(msgs)
            if k % 20 == 0:
                print(f"  {k}/{len(jobs)} chunks, {time.time() - t0:.0f} s")
    table = pd.concat(tables, ignore_index=True).sort_values(["track_id", "time"], kind="stable")
    if len(table) != len(pts):
        print(f"row count {len(table)} != points {len(pts)}")
        return 1

    out = args.processed / args.out_name
    table.to_parquet(out, index=False)

    labelled = table.dropna(subset=["phase"])
    per_track = labelled.groupby("track_id")["phase"].apply(lambda s: list(pd.unique(s)))
    log = {
        "script": "scripts/run_cyclophaser.py",
        "code": git_state(),
        "started_utc": started.isoformat(timespec="seconds"),
        "seconds": round(time.time() - t0, 1),
        "cyclophaser": {"version": cp_version, "module": cyclophaser.__file__},
        "params_file": str(args.params.relative_to(ROOT) if args.params.is_relative_to(ROOT) else args.params),
        "params_sha256": sha256_of(args.params),
        "params": params,
        "overrides": overrides,
        "sign_convention": "series = -vor42, hemisphere='southern' (vor42 stored as positive magnitude)",
        "inputs": {str(points_path.name): sha256_of(points_path)},
        "output": {out.name: sha256_of(out)},
        "counts": {
            "tracks": int(len(ids)),
            "points": int(len(table)),
            "points_labelled": int(len(labelled)),
            "points_unlabelled": int(table["phase"].isna().sum()),
            "tracks_failed": len(failures),
            "tracks_without_any_label": int(len(ids) - per_track.size),
            "points_per_phase": {k: int(v) for k, v in labelled["phase"].value_counts().items()},
            "tracks_with_phase": {k: int(v) for k, v in
                                  Counter(p for seq in per_track for p in set(seq)).most_common()},
            "most_common_sequences": [[" > ".join(seq), int(n)] for seq, n in
                                      Counter(tuple(s) for s in per_track).most_common(15)],
        },
        "failures": failures[:500],
        "warnings": [[m, n] for m, n in warn.most_common(30)],
    }
    (args.processed / "phases_log.json").write_text(json.dumps(log, indent=2, default=str))
    print(json.dumps(log["counts"], indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
