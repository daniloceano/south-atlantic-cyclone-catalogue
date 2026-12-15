# data/

Nothing under this folder is committed except this file. Layout used by the scripts:

- `external/natural_earth/` — Natural Earth polygons (`scripts/download_natural_earth.py`).
- `raw/gramcianinov_v4/` — the untouched source download (on Swell).
- `processed/` — the canonical catalogue tables produced by the build (on Swell;
  published as release assets).

The working copy on Swell is the reference; its path is recorded in
`metadata/sources.json`.
