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

## Source: updated database sent by C. B. Gramcianinov (received 2026-12-16) — current input

**Provenance.** Sent by C. B. Gramcianinov to D. Couto de Souza as one file, `ExSat.zip`
(365,153,394 bytes, sha256 `6f7db7ecbb0a2187b67e6062806c35fbd3aaa98cd0d5e19fdf8612c102235cf2`),
received 2026-12-16. Not yet published: the author will publish it on Zenodo, and its
DOI will be added to `metadata/sources.json` → `gramcianinov_tracks_update` (now
`doi: null`, `pending: true`). On Swell: the zip and its unpacked contents, untouched,
read-only, with `MANIFEST.sha256.txt`, in
`raw/gramcianinov_update_2026-12-16/` of the data root (`config/paths.yaml`; the first copy, where
the zip was unpacked, is `/p1-sto-swell/danilocs/cyclone_monitor_archive/received_data/2026-12-16_gramcianinov_ExSat/`).
Copy of the manifest in Git: `metadata/gramcianinov_update_2026-12-16_MANIFEST.sha256.txt`.

**No README came with the files**, so nothing can be quoted; what follows is measured
from the files. Where a meaning is inferred it is marked so, and it must be confirmed with
the author.

**Layout.** `ExSAt/ff_cyc_ExSAt_era5_YYYYMM_mslp_10spd.csv`, 504 monthly files
(1979-01 to 2020-12), ERA5 only, South Atlantic area only (`ExSAt`, as in V4). As in V4,
a file holds the tracks that start in its month.

**Columns** (no header, comma-separated, 6 decimals), e.g. the first line of
`ff_cyc_ExSAt_era5_197901_mslp_10spd.csv`:

```text
19790001,1,1979-01-01 00:00:00,317.876404,-33.331707,3.627460,318.788900,-34.388910,1002.062000,318.750000,-34.000000,13.883950
```

| # | Catalogue column | Meaning |
|---|---|---|
| 1 | `track_id` | Track id `YYYYXXXX`, as in V4. Kept unchanged. |
| 2 | `frame` | Time-step number of the tracking run. Measured: date (column 3) = file month start + (`frame` − 1) h for every point. |
| 3 | `time` / `time_source` | Date, UTC (see the month-wrap repair and the per-file time-offset correction below). |
| 4 | `lon_source` → `lon` | Longitude of the vorticity centre, 0..360 (normalised to −180..180 as for V4). |
| 5 | `lat` | Latitude of the vorticity centre. |
| 6 | `vor42` | T42 850 hPa relative vorticity, same convention and range as V4 (values of tracks present in both versions are identical). |
| 7–9 | `mslp_lon_source`, `mslp_lat_source`, `mslp` | **Inferred** (file-name suffix `mslp`, values 914–1038): longitude (0..360), latitude and value (hPa) of the mean-sea-level-pressure minimum associated with the centre. Position = −999 where no minimum was found; the value is then the pressure at the vorticity centre (checked against ERA5 on 214 points, [explosive.md](explosive.md)). Stored unchanged. |
| 10–12 | `wind10_lon_source`, `wind10_lat_source`, `wind10` | **Inferred** (suffix `10spd`, values on the 0.25° ERA5 grid, 2.9–43.8): longitude (0..360), latitude and value (m s⁻¹) of the maximum 10 m wind speed within 6° of the centre (same check). Stored unchanged. |

Columns 7–12 are kept in `catalogue_points.parquet` for later use; the selection uses
only columns 1–6, exactly as for V4. They are **not** used by the site in this stage.

### Month-wrap repair of the dates

In 262 of the 504 files, the `frame` of a track that goes on into the next month
restarts at 1 after the last hour of the month, and the date written (computed from it)
jumps back to the first hours of the **same** month, while the position continues
smoothly. Example, `ff_cyc_ExSAt_era5_197902_mslp_10spd.csv`, track 19790110 (test
excerpt):

```text
line 3293: 19790110,672,1979-02-28 23:00:00,27.132223,-38.505482,...  <- last hour of February
line 3294: 19790110,1,1979-02-01 00:00:00,27.639776,... <- should be 1979-03-01 00 UTC
```

In the other files the frame simply continues past the end of the month (e.g. 673,
674, …) and the dates are right. The reader (`read_gramcianinov(..., fmt="update")`)
therefore sets, in file order, `time = file month start + k months + (frame − 1) h`,
where *k* is the number of frame restarts so far in the track; keeps the date as
written in `time_source`; flags the changed points `time_repaired` (and the tracks
`has_repaired_time` in `catalogue_cyclones.parquet`); and drops any track whose steps are
not exactly 1 h afterwards. Section 6 of [`build-report.md`](build-report.md) checks the
repaired tracks against V4. This is the catalogue's reading of an undocumented defect,
to be confirmed with the author; filtering on `has_repaired_time` removes the affected
tracks.

### Per-file time-offset correction (decision of 2026-12-16)

In 85 files of 2001–2019 (5,027 tracks) **every** track equals a V4 track — same
positions and T42 vorticity, exactly, unique partner — but all its dates are **earlier**
than V4's by a constant number of hours per file (1 to 42 h; e.g.
`ff_cyc_ExSAt_era5_200105_mslp_10spd.csv` by 2 h). The update's `wind10`, sampled by
TRACK at the real time of each step, agrees with the old monitor's ERA5 winds (computed
at V4's times) only when aligned on V4's dates (mean |Δwind10| 0.43 m s⁻¹ against
1.47 m s⁻¹ on the dates as written; 0.46 m s⁻¹ for unshifted tracks), so the dates
written in these files are early.

**Decision (D. Couto de Souza, 2026-12-16):** correct those dates by the offset measured
against V4. C. B. Gramcianinov was informed; the decision is revisited if she brings new
information. Implementation, visible and reversible:

- `scripts/measure_time_offsets.py` reads V4 and the update (month-wrap repair applied,
  no offset correction) and writes
  [`config/time_offsets_update_2026-12-16.yaml`](../config/time_offsets_update_2026-12-16.yaml):
  file name → `offset_hours` (V4 − update) and `tracks`. A file is listed **only if 100 %
  of its tracks** equal a V4 track at times shifted by that one offset; files with mixed
  offsets or partial matches would be reported and not listed (there are none).
- The reader (`read_gramcianinov(..., fmt="update", time_offsets=...)`), **after** the
  month-wrap repair, adds the offset to `time` for every point of a listed file; keeps
  the date as written in `time_source`; flags the points `time_shifted` (bool) with the
  offset in `time_offset_hours` (int, 0 elsewhere), and the tracks `has_shifted_time` in
  `catalogue_cyclones.parquet`. Files not listed are untouched.
- `scripts/build_catalogue.py` uses that file by default for `--format update`;
  `--time-offsets none` builds without the correction. The build before the correction is
  kept on Swell in `data/processed/update_uncorrected/`.
- Section 6 of [`build-report.md`](build-report.md) lists the files and offsets and checks
  that every corrected track equals its V4 track, times included.

So, for the updated database, `time = time_source` + whole months (if `time_repaired`)
+ `time_offset_hours` hours.

## Catalogue tables (`data/processed/`, built by `scripts/build_catalogue.py`)

### `catalogue_points.parquet` — every point of the selected tracks

| Column | Type | Meaning |
|---|---|---|
| `track_id` | int64 | Source identifier, unchanged (`YYYYXXXX`). Unique in the ERA5 database (checked: each identifier occurs in one file only). |
| `time` | datetime64 (UTC, naive) | As written in the source; for the updated database, after the month-wrap repair and the per-file time-offset correction (above). |
| `lon` | float64 | Longitude, degrees east, −180..180: `lon_source − 360` when `lon_source ≥ 180`, else `lon_source` (exact in floating point). The only change to any value. |
| `lat` | float64 | Latitude, degrees north (negative = south), unchanged. |
| `vor42` | float64 | T42 850 hPa relative vorticity at the centre, **as in the source**: no change of units or sign. Units not stated in the README; TRACK writes it scaled by 1e-5 s⁻¹, and for these Southern Hemisphere cyclones the stored values are positive (magnitude; see the build report). |
| `lon_source` | float64 | Longitude as stored in the source (0..360). |
| `frame`, `time_source`, `time_repaired` | int64, datetime64, bool | Updated database only: column 2, the date as written, and whether the month-wrap repair moved the date. |
| `time_shifted`, `time_offset_hours` | bool, int64 | Updated database only: whether the per-file time offset was added, and that offset in hours (0 when not shifted). |
| `mslp_lon_source`, `mslp_lat_source`, `mslp`, `wind10_lon_source`, `wind10_lat_source`, `wind10` | float64 | Updated database only: columns 7–12, unchanged (meaning inferred, see above). |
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
| `has_repaired_time` | bool | Updated database only: the track has month-wrap-repaired dates. |
| `has_shifted_time` | bool | Updated database only: the track's dates were corrected by the per-file time offset. |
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
