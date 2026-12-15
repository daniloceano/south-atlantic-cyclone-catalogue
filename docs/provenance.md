# Provenance and build

Every input has an entry in [`metadata/sources.json`](../metadata/sources.json).
Fields left `null` there are filled by the import on Swell **before** the data are used.

## Inputs

| Input | Version | Where |
|---|---|---|
| Gramcianinov et al. (2020) ERA5 tracks | V4, `10.17632/kwcvfr52hp.4` | Swell (path in `sources.json`) |
| Natural Earth 1:50m land and countries | v5.1.2 (sha256 pinned) | `scripts/download_natural_earth.py` |

## Build (on Swell)

Working copy: `/home/danilocs/south-atlantic-cyclone-catalogue` on Swell (Python venv in
`.venv/`, not in Git). From the repository root:

```bash
pip install -e ".[test,build]"
python scripts/download_natural_earth.py          # masks, sha256-pinned
python scripts/download_gramcianinov.py           # V4, all files, sha256 checked against the Mendeley API
                                                  #   -> data/raw/gramcianinov_v4/ (+ MANIFEST.sha256.txt)
python scripts/build_catalogue.py                 # read -> validate -> select -> genesis region
                                                  #   -> data/processed/catalogue_{points,cyclones}.parquet, build_log.json
python scripts/match_old_catalogue.py --old <old monitor tracks_SAt_source.csv>
                                                  #   -> data/processed/old_to_new_ids.csv, match_summary.json
python scripts/make_build_report.py               # -> docs/build-report.md, docs/figures/genesis_map.png
python scripts/update_sources.py --access-date YYYY-MM-DD
                                                  # -> metadata/sources.json (measured coverage, hashes)
pytest -q
```

Every script takes its inputs and outputs as arguments (defaults shown above). The build
log records the sha256 of every input, the code commit (and whether the tree was clean),
library versions, all counts, dropped tracks and timing. Counts are reported, never
hard-coded. Results of the current build: [build-report.md](build-report.md).
