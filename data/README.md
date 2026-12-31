# data/

Nothing under this folder is committed except this file. **Where the data are** is set in one place,
[`config/paths.yaml`](../config/paths.yaml) (`data_root`; the environment variable `SACAT_DATA` wins over it).
On Swell that is the storage area, `/p1-sto-swell/danilocs/south-atlantic-cyclone-catalogue`;
on any other machine set `SACAT_DATA=data` to use this folder. Layout used by the scripts under that root:

- `external/natural_earth/` — Natural Earth polygons (`scripts/download_natural_earth.py`).
- `raw/gramcianinov_v4/` — the untouched source download (on Swell).
- `processed/` — the canonical catalogue tables produced by the build (on Swell;
  published as release assets).

The working copy on Swell is the reference; its path is recorded in
`metadata/sources.json`.

The data were copied from `/home` to the storage area on 2026-12-30 and checked file by file by sha256
(front CM-15 of the monitor, `docs/live/CM-15/`). Older documents and build logs keep the paths of their time:
`data/` of the clone in `/home/danilocs/south-atlantic-cyclone-catalogue` is now `/p1-sto-swell/danilocs/south-atlantic-cyclone-catalogue`.

Moving the data to another disk: `scripts/storage/storage.py` (inventory, speed test, copy that can be
resumed, check by sha256). It never deletes or changes a source.
