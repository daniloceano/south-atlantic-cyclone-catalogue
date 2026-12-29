# data/

Nothing under this folder is committed except this file. **Where the data are** is set in one place,
[`config/paths.yaml`](../config/paths.yaml) (`data_root`; the environment variable `SACAT_DATA` wins over it).
Layout used by the scripts under that root:

- `external/natural_earth/` — Natural Earth polygons (`scripts/download_natural_earth.py`).
- `raw/gramcianinov_v4/` — the untouched source download (on Swell).
- `processed/` — the canonical catalogue tables produced by the build (on Swell;
  published as release assets).

The working copy on Swell is the reference; its path is recorded in
`metadata/sources.json`.

Moving the data to another disk: `scripts/storage/storage.py` (inventory, speed test, copy that can be
resumed, check by sha256). It never deletes or changes a source.
