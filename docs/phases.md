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

**Not run yet (2026-12-18, CM-05 mandate 01).** The preset was copied verbatim
(`config/cyclophaser_params-track.yaml`, sha256 `5aa61f2d…0ccf04`, from tag `v2.1.3`,
commit `b1c2df7`; identical on CycloPhaser `master`). Its layout is not a flat mapping of
`determine_periods` arguments: it has three top-level keys,

- `metadata` (calibration timestamp, `cyclophaser_version: 2.0.0`, the 51 calibration
  cyclone ids),
- `filter_params` (`use_filter`, `cutoff_low`, `cutoff_high`, `boundary_padding: edge`, …),
- `phase_params` (thresholds and method choices),

so `load_params` refuses it (`not arguments of cyclophaser.determine_periods:
['filter_params', 'metadata', 'phase_params']`). The mandate forbids editing the preset
and stops the run here. Every key inside `filter_params` and `phase_params` is an argument
of `determine_periods` in 2.1.3; the preset sets no `hemisphere`. Teaching the loader this
layout (merge the two sections, ignore `metadata`) is a code change left to the front.

## What is not done

- No phase is edited by hand.
- The old monitor's phases (6,059 linked cyclones) are **not** compared or shown:
  Danilo decided on 2026-12-17 to show only the new phases and set the old ones aside.
