# ERA5 fields for the site (front CM-11)

The site shows ERA5 fields around the cyclone that is open (mean sea level pressure and
10 m wind; 500 hPa geopotential height and wind; 250 hPa wind). The catalogue keeps
**one regional store** for its whole time range, not one crop per cyclone: the browser
reads only the times of the open cyclone, nothing is duplicated between overlapping
cyclones, and adding a field later is one more folder.

Code: [`scripts/era5/make_era5_fields.py`](../scripts/era5/make_era5_fields.py),
[`src/sacatalogue/era5/`](../src/sacatalogue/era5/). Provenance:
`metadata/sources.json` → `era5_arco_wb2_512x256`. Tests:
[`tests/test_era5_encoding.py`](../tests/test_era5_encoding.py).

## Source

ERA5 (Hersbach et al. 2020) from the public **ARCO-ERA5** copy on Google Cloud
(Carver & Merose 2023), store
`gs://gcp-public-data-arco-era5/ar/1959-2022-6h-512x256_equiangular_conservative.zarr`,
read over plain HTTPS (`storage.googleapis.com`): **no CDS key and no account**. It is
ERA5 6-hourly on 13 pressure levels, regridded from 0.25° to **0.703125°** (512 × 256)
by first-order conservative (area-weighted) regridding, as prepared for WeatherBench 2
(Rasp et al. 2024). Time 1959-01-01 to 2021-12-31 18 UTC.

### Why this store (measured 2026-12-21)

Every chunk of every ARCO store is **global**, so the cost of a regional store is set by
the bytes per chunk, not by the region:

| Store | Read per 6-hourly time (6 variables) | Catalogue range (1979-01-01 → 2021-01-07) |
|---|---|---|
| 0.25°, hourly, 37 levels per chunk | ≈ 250 MB | ≈ 15 TB |
| 0.25°, 6-hourly, 13 levels per chunk | ≈ 118 MB | ≈ 7.3 TB |
| **0.703°, 6-hourly, 13 levels, 8 times per chunk** | **≈ 16.7 MB** | **≈ 1.03 TB** (7,675 groups of 8 times) |

Cost of the coarser grid, against the 0.25° 6-hourly store on 8 times of June 2019:
cyclone central pressure (183 minima, 20–70° S, < 995 hPa) shallower by 0.25 hPa
(median), 0.74 hPa (90th percentile), 2.6 hPa (max); maximum 10 m wind in 10° boxes
(255 boxes > 15 m/s) lower by 0.5 m/s (median, 3 %), 1.4 m/s (p90), 6.6 m/s (max).
The fields are for seeing the cyclone's environment; the catalogue's own intensity
values are not taken from them.

## What is stored

- **Times:** every 6 h from the catalogue's first point (floored to 6 h) to its last
  (rounded up), read from `catalogue_points.parquet`. A site timestep is shown with the
  nearest 6-hourly field (at most 3 h away).
- **Grid:** the source's cell centres with latitude ≤ 20.5° N — 157 rows from 20.04° N
  to 89.65° S (row 0 north) — and all 512 longitudes (column *j* at *j* × 0.703125° E).
  Catalogue tracks reach every longitude and 86.5–6.7° S, so no cyclone leaves the band.
  No interpolation by us.
- **Fields** (unit conversions are the only change to the values):

| Field | Source variable | Stored as | Offset | Step |
|---|---|---|---|---|
| `msl` | mean sea level pressure (Pa) | hPa (÷ 100) | 1000 | 0.1 |
| `u10`, `v10` | 10 m wind components (m s⁻¹) | m s⁻¹ | 0 | 0.1 |
| `z500` | geopotential at 500 hPa (m² s⁻²) | geopotential height, m (÷ 9.80665) | 5500 | 1 |
| `u500`, `v500` | wind components at 500 hPa | m s⁻¹ | 0 | 0.1 |
| `u250`, `v250` | wind components at 250 hPa | m s⁻¹ | 0 | 0.1 |

## File format `i16-delta-gzip/1`

`era5/{field}/{YYYY}/{YYYYMMDDHH}.i16.gz`, one file per field and time:

1. code `n = round((value − offset) / step)` as int16; `−32768` = no data; codes beyond
   ±32767 are clipped (none expected: `check` counts them and fails if any);
2. each row (west → east) is written as its first code followed by the differences
   between neighbours, in int16 arithmetic (wrapping): `code[j] = code[j−1] + d[j]`
   modulo 2¹⁶;
3. little-endian, 157 × 512 values, no header, gzip (level 6, `mtime` 0).

Value = `offset + step × n`; error ≤ step / 2 (0.05 hPa, 0.5 m, 0.05 m s⁻¹). Grid, fields,
offsets, steps, units and the time range are in `era5/meta.json`, which the site reads.

Size measured on June 2019: ≈ 440 kB per time for the 8 fields (msl 42 kB, u10/v10
59 kB, z500 32 kB, 500/250 hPa winds ≈ 61 kB each) → **≈ 27 GB** for 61,389 times
(491,112 files). A 4-day cyclone needs ≈ 1–2 MB per field shown.

## Running (Swell)

```bash
pip install -e ".[era5]"                          # numcodecs, requests
python scripts/era5/make_era5_fields.py plan       # times, groups, read estimate
python scripts/era5/make_era5_fields.py sample --n-groups 12 --conns 2
python scripts/era5/make_era5_fields.py run --conns 2     # in tmux; resumes by itself
python scripts/era5/make_era5_fields.py progress
python scripts/era5/make_era5_fields.py check      # every file present, decodes, plausible, nothing clipped
python scripts/era5/make_era5_fields.py verify --n-verify 30   # re-read groups from the source
```

The run reads one group (8 times, 6 chunks, ≈ 134 MB) at a time with `--conns`
parallel downloads (default 2), writes the files atomically and then the marker
`era5_work/done/{group}.json`; a restarted run skips marked groups. Failed groups go to
`era5_work/failed.jsonl` and are retried by the next `run`. `sample` writes to
`era5_sample/` and reports the read rate, the size per field and the projection.

Tested in the cloud on 2026-12-21 (June 2019, 15 groups, 120 times): 25 MB/s with 2
connections, 81 s; `check` and `verify` pass (largest error = step / 2).

## Adding a field later

Add an entry to `FIELDS` in `src/sacatalogue/era5/encoding.py` (source variable, level,
unit conversion, offset, step) and run `run` again with a new work folder, or for that
field only. Fields from the 13 levels and the single-level variables of the same store
(e.g. 850 hPa temperature, specific humidity, vertical velocity, total column water
vapour, 6-hourly precipitation) cost ≈ 20–30 GB read per single-level variable or ≈ 0.35 TB per
pressure-level variable not read yet, and ≈ 2–4 GB of storage each.

## References

- Hersbach, H. et al. (2020). The ERA5 global reanalysis. *Q. J. R. Meteorol. Soc.* 146,
  1999–2049. doi:10.1002/qj.3803.
- Carver, R. W. and Merose, A. (2023). ARCO-ERA5: An Analysis-Ready Cloud-Optimized
  Reanalysis Dataset. 22nd Conf. on AI for Environmental Science, AMS, 4A.1.
- Rasp, S. et al. (2024). WeatherBench 2: A benchmark for the next generation of
  data-driven global weather models. *JAMES* 16, e2023MS004019. doi:10.1029/2023MS004019.
- Contains modified Copernicus Climate Change Service information. Neither the European
  Commission nor ECMWF is responsible for any use that may be made of the Copernicus
  information or data it contains.
