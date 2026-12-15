# Data format

## Source: Gramcianinov et al. (2020), Mendeley Data V4

Dataset: *Atlantic extratropical cyclone tracks in 41 years of ERA5 and CFSR/CFSv2
databases*, Mendeley Data, V4, [10.17632/kwcvfr52hp.4](https://doi.org/10.17632/kwcvfr52hp.4),
CC BY 4.0. Downloaded untouched by `scripts/download_gramcianinov.py` (sha256 of every
file checked against the Mendeley Data public API; manifest
`data/raw/gramcianinov_v4/MANIFEST.sha256.txt` on Swell).

Layout on Mendeley Data (kept as is): `README.txt`, `ERA5/ExSAt/`, `ERA5/ExNAt/`,
`CFS/ExSAt/`, `CFS/ExNAt/`. The catalogue uses **only `ERA5/ExSAt/`**; the other
folders are kept for complete provenance.

### What the dataset README says

Quoted from **`README.txt`** of V4 (2,931 bytes, sha256 `c0e45161…73dbe2d`), verbatim:

> **Method:** "The method applied is for extratropical cyclones, following the method
> described in Gramcianinov, C.B., Campos, R.M., de Camargo, R., Hodges, K.I., Guedes
> Soares, C., da Silva Dias, P.L., 2020. "Analysis of Atlantic extratropical storm tracks
> characteristics in 41 years of ERA5 and CFSR/CFSv2 databases", Ocean Engineering 216C,
> 108111. https://doi.org/10.1016/j.oceaneng.2020.108111 [we kindly ask you to cite this
> article when using the track data]" — "TRACK program (Hodges, 1994; 1995; 1999; Hoskins
> and Hodges 2002; 2005)."

> **Data source / time step:** "ERA5 (ECMWF) - 1 hourly - from 1979 to 2019;" —
> "CFSR (NCEP) - 1 hourly - from 1979 to May/2011" — "CFSv2 (NCEP) - 1 hourly - from
> April/2011 to 2019"

> **Domain:** "path: "DATA_SOURCE"/"area"/ where: --> "DATA SOURCE" can be ERA5 or CFS -
> CFS path contains both CFSR and CFSv2 as they are complementary; --> "area" is the
> region (Extratropical South Atlantic "ExSAt" or Extratropical North Atlantic "ExNAt")."

> **File format:** "Data format (csv) and names" — "filenames:
> ff_cyc_"area"_"data_source"_YYYYMM.csv, e.g., ff_cyc_ExSAt_era5_200108.csv." —
> "columns: track id, date (UTC), longitude (0 - 360º), latitude, T42 vorticity"

> **Identifier:** "track id: the tracks are numbered by year, following the format of
> YYYYXXXX. E.g., 19790001 is the first track of 1979. In this way, each cyclone/track
> has a unique ID in the database."

> **Monthly files:** "the tracks are organized in monthly files, which contains all
> tracks that start in the selected month, even if it ends in the next one."

> **Vorticity:** "the T42 vorticity is the central minimum vorticity used to the cyclone
> detection. It is not the "real" vorticity, but the filtered vorticity used during the
> identification process and tracking (see Hoskins and Hodges 2002)."

> **Updates:** "the cyclone base can be updated to correct errors and to include
> improvement in cyclone detection" — "for more up-to-date tracks go to
> ftp://masterftp.iag.usp.br/EXWAV"

**Not stated in the README:** the exact geographic limits of `ExSAt`, the tracking
filters (minimum lifetime, minimum displacement, intensity threshold) and the units of
the T42 vorticity. These are given in the reference article (Gramcianinov et al. 2020,
Ocean Engineering) and are **not** re-stated here from memory. What the files show is
measured in [`build-report.md`](build-report.md) (latitude/longitude range, time step,
vorticity range and sign) and recorded in `metadata/sources.json` → `coverage`.

### File format as read

No header line; five comma-separated fields per line, e.g. (first line of
`ERA5/ExSAt/ff_cyc_ExSAt_era5_197901.csv`, see the test excerpt):

```text
track_id,YYYY-MM-DD HH:MM:SS,lon(0..360),lat,vor42
```

Numbers are written with 6 decimals. `src/sacatalogue/read_gramcianinov.py` reads the
values without changing them (round-trip float parsing).

## Catalogue tables (`data/processed/`, built by `scripts/build_catalogue.py`)

### `catalogue_points.parquet` — every point of the selected tracks

| Column | Type | Meaning |
|---|---|---|
| `track_id` | int64 | Source identifier, unchanged (`YYYYXXXX`). Unique in the ERA5 database (checked: each identifier occurs in one file only). |
| `time` | datetime64 (UTC, naive) | As written in the source. |
| `lon` | float64 | Longitude, degrees east, −180..180: `lon_source − 360` when `lon_source ≥ 180`, else `lon_source` (exact in floating point). The only change to any value. |
| `lat` | float64 | Latitude, degrees north (negative = south), unchanged. |
| `vor42` | float64 | T42 850 hPa relative vorticity at the centre, **as in the source**: no change of units or sign. Units not stated in the README; TRACK writes it scaled by 1e-5 s⁻¹, and for these Southern Hemisphere cyclones the stored values are positive (magnitude; see the build report). |
| `lon_source` | float64 | Longitude as stored in the source (0..360). |
| `source_file`, `source_line` | str, int64 | Source file name and 1-based line number. |
| `on_continent` | bool | Point over the South American continent ([selection.md](selection.md)). |
| `in_south_atlantic` | bool | Point over the South Atlantic ([selection.md](selection.md)). |

### `catalogue_cyclones.parquet` — one row per selected track

| Column | Type | Meaning |
|---|---|---|
| `track_id` | int64 | Source identifier, unchanged. |
| `genesis_time`, `genesis_lon`, `genesis_lat` | | First point of the track (earliest time). |
| `genesis_on_continent` | bool | Selection criterion 1. |
| `touches_south_atlantic` | bool | Selection criterion 2. |
| `genesis_region` | str or null | Hotspot box containing the genesis point (`config/genesis_regions.yaml`, copied from the code of the old monitor catalogue); null when in no box. |
| `n_points`, `n_points_south_atlantic` | int | Points of the track; points over the South Atlantic. |
| `first_time`, `last_time` | datetime64 | First and last time of the track. |
| `lifetime_hours` | float | `last_time − first_time`, hours. |
| `source_file` | str | Monthly file holding the track. |

### `build_log.json`

Inputs with sha256 (every track file, configs, Natural Earth files), code commit and
whether the working tree was clean, library versions, all counts, dropped tracks with
reasons, timing.

### `old_to_new_ids.csv` (built by `scripts/match_old_catalogue.py`)

One row per track of the old monitor catalogue: `old_track_id`, `new_track_id` (empty
unless matched), `status` (`matched`, `unmatched`, `ambiguous`), number of candidates,
largest |Δlon|, |Δlat| and |Δvor42| over the track, and diagnostics. Rule and tolerance:
[`build-report.md`](build-report.md) § 5.
