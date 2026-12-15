# Provenance and build

Every input has an entry in [`metadata/sources.json`](../metadata/sources.json).
Fields left `null` there are filled by the import on Swell **before** the data are used.

## Inputs

| Input | Version | Where |
|---|---|---|
| Gramcianinov et al. (2020) ERA5 tracks | V4, `10.17632/kwcvfr52hp.4` | Swell (path in `sources.json`) |
| Natural Earth 1:50m land and countries | v5.1.2 (sha256 pinned) | `scripts/download_natural_earth.py` |

## Build (on Swell)

Documented step by step once the import is done: download → checksum manifest →
read the source files → normalise → apply the selection → write the canonical tables
(`data/processed/`) → checks (counts by year and criterion, coverage, samples compared
with the original files). Counts are reported, never hard-coded.
