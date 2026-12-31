# South Atlantic Cyclone Catalogue

A versioned, citable catalogue of the cyclones that matter for the South Atlantic,
built from the ERA5 cyclone-track database of Gramcianinov et al. Since 2026-12-16 the
input is the **updated database** sent by C. B. Gramcianinov (to be published on Zenodo;
DOI pending, see `metadata/sources.json` → `gramcianinov_tracks_update`); the earlier
build used Mendeley Data V4 (2020,
[10.17632/kwcvfr52hp.4](https://doi.org/10.17632/kwcvfr52hp.4)), which stays supported
(`--format v4`).

It is the data product behind the
[South Atlantic Cyclone Monitor](https://master.iag.usp.br/monitor/)
([site repository](https://github.com/daniloceano/cyclone_monitor_south_atlantic)),
which reads a **published release** of this catalogue.

## Selection rule

A cyclone enters the catalogue if **either**:

1. its genesis (first track point) is over the **South American continent**, or
2. at least one track point is over the **South Atlantic**: ocean from the Equator to
   60°S, between the South American coast and 20°E, closed at 67.27°W (Cape Horn) in
   the south-west.

Both criteria are kept as per-cyclone flags (`genesis_on_continent`,
`touches_south_atlantic`) so users can filter on each. Exact definitions, edge cases
and the masks' sources: [docs/selection.md](docs/selection.md) and
[config/selection.yaml](config/selection.yaml).

## Layout

| Path | Content |
|---|---|
| `config/selection.yaml` | Parameters of the selection rule |
| `config/genesis_regions.yaml` | Genesis-region boxes (copied from the old monitor catalogue's code) |
| `src/sacatalogue/` | Reader of the source files, masks, selection and genesis-region code |
| `scripts/` | Download and build scripts (run on Swell) |
| `tests/` | Unit tests (`pytest`) |
| `metadata/sources.json` | Provenance registry: every input, its version, licence and transforms |
| `docs/` | Selection, provenance, data format, [life-cycle phases](docs/phases.md), [satellite images](docs/satellite.md), [cyclone phase space](docs/cps.md), [explosive deepening](docs/explosive.md) (in progress), [build report](docs/build-report.md) and mirror documentation |
| `data/` | Not in Git (data live on Swell and in releases) |

## Quick start

```bash
pip install -e ".[test]"
export SACAT_DATA=data                     # outside Swell: keep the data in data/ of the clone
python scripts/download_natural_earth.py   # masks (public domain, sha256-checked)
pytest -q
```

The full build needs the Gramcianinov database and runs on Swell
(see [docs/provenance.md](docs/provenance.md)).

## Versions and citation

Releases follow `MAJOR.MINOR.PATCH`; each release lists the input versions it was built
from. A DOI is minted when a release is published. Cite the catalogue release **and**
the original database ([CITATION.cff](CITATION.cff)).

## Licence

Code: MIT ([LICENSE](LICENSE)). Data: CC BY 4.0 ([LICENSE-DATA.md](LICENSE-DATA.md)).
