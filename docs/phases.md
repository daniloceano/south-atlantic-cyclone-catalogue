# Life-cycle phases (CycloPhaser)

Front CM-05. Every catalogue track gets a life-cycle phase per hourly point from
[CycloPhaser](https://doi.org/10.21105/joss.07363) (de Souza et al., 2025, JOSS), applied
to its T42 850 hPa vorticity (`vor42`).

## Configuration

Decision of D. Couto de Souza (2026-12-17): use the existing configuration for TRACK,
calibrated for the Gramcianinov database. That is the CycloPhaser calibration preset
**`params-track`** (`research/labels/configs/cyclophaser_params-track.yaml` in the
CycloPhaser repository). CycloPhaser 2.1.3 documents that its defaults equal
`params-track` except `boundary_padding` (`"reflect"` by default, `"edge"` in the
preset), and that the preset is the only configuration with measured scores, calibrated
on hourly 850 hPa relative vorticity along South Atlantic TRACK tracks: the same kind
of series as the catalogue's `vor42`.

The preset is copied **verbatim** to `config/cyclophaser_params-track.yaml`; its origin
commit and sha256 are recorded in `metadata/sources.json` → `cyclophaser.configuration`
and in `phases_log.json`. `src/sacatalogue/phases.py` loads it unchanged, refuses any key
that is not an argument of `cyclophaser.determine_periods`, and switches plots and
exports off. Package version pinned: `cyclophaser==2.1.3` (`pip install -e ".[phases]"`,
Python ≥ 3.12).

## Sign

`vor42` is stored as in the source, a positive magnitude for these Southern Hemisphere
cyclones. CycloPhaser's `hemisphere="southern"` expects cyclones as negative vorticity, so
the series passed is `-vor42`. Passing the magnitude unchanged would read the cyclone as
an anticyclone and reverse the phases (`tests/test_phases.py` checks this on a synthetic
track). Only the labels are stored; `vor42` is not changed anywhere.

## Output

`data/processed/catalogue_phases.parquet` (built by `scripts/run_cyclophaser.py`):

| Column | Type | Meaning |
|---|---|---|
| `track_id` | int64 | Catalogue identifier, unchanged. |
| `time` | datetime64 (UTC, naive) | Same times as `catalogue_points.parquet`. |
| `phase` | str or null | CycloPhaser label (`incipient`, `intensification`, `mature`, `decay`, `residual`, …, as the package names them); null where it gives none or fails. |

One row per catalogue point. `phases_log.json` records the package version, the
configuration and its sha256, the code commit, the input sha256, counts per phase, the
most common phase sequences and every failure.

## Results of the first run

The preset was copied verbatim (`config/cyclophaser_params-track.yaml`,
sha256 `5aa61f2d…0ccf04`, from tag `v2.1.3`, commit `b1c2df7`; identical on CycloPhaser
`master`). It has three sections, `metadata` (calibration timestamp,
`cyclophaser_version: 2.0.0`, the 51 calibration cyclone ids), `filter_params` and
`phase_params`. Since 2026-12-18 `load_params` merges `filter_params` and `phase_params`
(a key in both is an error) and ignores `metadata`; every key is an argument of
`determine_periods` in 2.1.3 and the preset sets no `hemisphere` (tests:
`test_load_params_preset_sections`, `test_real_params_track_preset_runs`).

**Decision (D. Couto de Souza, 2026-12-18): run the preset as CycloPhaser 2.1.3 reads
it**, i.e. `use_filter: true` = `'auto'` (Lanczos window = half the series length), which
the 2.1.3 documentation describes as the params-track configuration with measured scores.
The preset file is used unchanged (`scripts/run_cyclophaser.py --use-filter preset`, the
default); the `UserWarning` about `use_filter=True` is expected and counted in
`phases_log.json`.

### Run of 2026-12-18 (Swell)

- **What ran:** `python scripts/run_cyclophaser.py --processed data/processed --workers 32`
  (default `--use-filter preset`, i.e. the preset unchanged; `overrides` empty in the log),
  catalogue code `main` at `a8db16a` (clean), CycloPhaser 2.1.3, Python 3.12 (conda env
  `sacat312`), on Swell in `/home/danilocs/south-atlantic-cyclone-catalogue/`. Started
  2026-12-18 12:47:54 UTC, **51.6 s**. Tests before the run: `pytest -q` → 47 passed.
- **Input:** `data/processed/catalogue_points.parquet`, sha256 `ee6fa812…26d82118`.
- **Output:** `data/processed/catalogue_phases.parquet` (6.4 MB), sha256
  `8403e1e2ae4a8af4a3747178d964397c1df9bce396e2f36b74884a1a133133cf`;
  `data/processed/phases_log.json`, sha256
  `85624c9a08744d4d2346929eee1f5b17db437672a2cb0cac2bee662d1e10d116`.
- **Counts:** 25,508 tracks, 2,468,485 points, **all labelled** (0 unlabelled points,
  **0 failed tracks**, 0 tracks without any label).

| Phase | Points | % of points | Tracks with the phase | % of tracks |
|---|---:|---:|---:|---:|
| incipient | 159,667 | 6.5 | 13,496 | 52.9 |
| intensification | 823,179 | 33.3 | 24,560 | 96.3 |
| mature | 256,650 | 10.4 | 22,066 | 86.5 |
| decay | 1,017,146 | 41.2 | 24,814 | 97.3 |
| residual | 211,843 | 8.6 | 4,071 | 16.0 |

The 15 most common sequences (phases in order of **first appearance** along the track,
so a phase that returns later is not repeated: `intensification > decay > mature` means a
first intensification, a decay, then a mature stage, which may be preceded by a second
intensification):

| # | Sequence | Tracks |
|---:|---|---:|
| 1 | incipient > intensification > mature > decay | 7,653 |
| 2 | intensification > mature > decay | 7,542 |
| 3 | intensification > mature > decay > residual | 1,567 |
| 4 | incipient > intensification > mature > decay > residual | 1,495 |
| 5 | intensification > decay > mature | 895 |
| 6 | incipient > intensification > decay > mature | 889 |
| 7 | incipient > decay > intensification > mature | 871 |
| 8 | incipient > decay | 661 |
| 9 | incipient > intensification > decay | 497 |
| 10 | incipient > decay > intensification | 487 |
| 11 | decay > intensification > mature | 452 |
| 12 | intensification > decay | 415 |
| 13 | incipient > intensification | 362 |
| 14 | decay > intensification | 264 |
| 15 | decay | 224 |

The full cycle (with or without `incipient`/`residual`) is the four most common
sequences: 18,257 tracks (71.6 %).

**Warnings.** The only warning is the expected `UserWarning` that `use_filter=True` is
read as `'auto'` (one per track; the message carries the Lanczos window, so it comes in
many variants). `phases_log.json` keeps the 30 most frequent variants: 13,310
occurrences. No other warning.

**Check of 5 tracks** (`vor42` coloured by phase; plots kept on Swell in
`/home/danilocs/cm05_tmp/trial/`, not in Git): a trial of 300 tracks (`--limit 300`, 4.8 s,
0 failures) and 5 tracks of the full run, one per decade (19850328, 19950464, 20050262,
20120733, 20190266). In every one the labels follow time: intensification where `vor42`
grows, mature around the peak, decay where it falls, incipient at the start and residual
at the end. Nothing is reversed, so the sign convention (`-vor42`, `hemisphere="southern"`)
holds. 19850328 is a single `intensification` (its `vor42` grows to the last point).

No label was edited by hand.
