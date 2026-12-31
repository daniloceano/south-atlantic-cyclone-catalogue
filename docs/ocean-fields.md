# Wind, waves and sea surface temperature for the site (front CM-14)

Three stores that the site reads around the open cyclone, in the same file format as the
CM-11 store ([era5.md](era5.md)). Code: [`scripts/era5/make_ocean_fields.py`](../scripts/era5/make_ocean_fields.py),
[`src/sacatalogue/era5/ocean.py`](../src/sacatalogue/era5/ocean.py). Provenance:
`metadata/sources.json` → `era5_arco_0p25_ocean`. Tests: `tests/test_ocean_fields.py`.

| Store | Fields | Grid | Times | Read | Kept |
|---|---|---|---|---|---|
| `wind025` | 10 m wind speed | 0.25° | 6-hourly | 123 GB | 7.1 GB |
| `waves` | significant height, peak period, mean direction; energy period (CM-18) | 0.5° | 6-hourly | 222 GB; about 74 GB | 2.7 GB; 0.9 GB |
| `sst` | sea surface temperature | 0.25° | daily, 12 UTC | 15 GB | 1.1 GB |

Region: 20° N – 75° S, 100° W – 40° E. Read and kept are projections for 1979-01-01 to
2021-01-07 from a sample of 24 times per store (2026-12-22).

## Why these choices (measured 2026-12-22)

- **Wind speed only.** The source has the speed as a variable, equal to √(u² + v²) within
  2 × 10⁻⁶ m s⁻¹, so one field is read instead of two. Extremes need only the speed; the
  direction shown on the map comes from the 0.7° store.
- **Region.** 94 % of the 6-hourly positions of a 6,789-cyclone subset lie inside it. The
  remaining positions are far from South America, after the cyclone has left the basin.
- **Waves at 0.5°.** In the public copy the odd rows and columns are linear interpolations
  of the even ones, so a finer grid would hold no more information. ERA5's own wave model
  runs at about 0.36°.
- **Partial reads.** A source file is one global field in independently compressed blocks of
  91 rows. Asking only for the blocks of the region reads about 62 % of the bytes.
- **SST once a day.** It is constant within the day at more than 99 % of the points.

## Energy period and depth (front CM-18, 2026-12-31)

- `waves/te` is ERA5's `mean_wave_period`. ECMWF defines it as m₋₁/m₀ of the wave spectrum, "also commonly known as the energy
  mean wave period", and gives the energy flux per metre of crest in deep water as P = ρ g² Hs² Te / 64π (note "Wave parameters",
  ECMWF). The flux is not stored: it is computed from `hs` and `te`. Rounding to the stored steps changes it by 1 % (median) and
  by less than 3 % in 95 % of the points with Hs above 1 m.
- Te is not a fixed share of the peak period: over the sea of the region Te/Tp goes from 0.63 to 1.02 (5–95 %, 56 times), so it is
  read and not estimated.
- `waves/static/depth.i16.gz` is ERA5's `model_bathymetry` (999 = 999 m or more; one file, it does not change). Where the depth is less
  than half the deep-water wavelength g Te² / 2π the formula is off by up to about 17 %; elsewhere by less than 2 % (same 56 times).
- Made with `run --store waves --fields te` and `static --store waves`; on GitHub, workflow `ocean-fields.yml` with stores `waves` and
  fields `te`. Tests and numbers: site repository, `docs/live/CM-18/TASKS.md`.

## Wind from the files already on Swell (2026-12-23)

The storage area already holds the CDS monthly files of `u10` and `v10` for the whole period
(`metadata/sources.json` → `era5_cds_hourly_wind_swell`), so `wind025` is made from them with
`wind-local` instead of downloading 123 GB. The speed is √(u² + v²) before packing, and grid,
region, times and format do not change. Before the run, `--compare` measures the difference to the
public copy at times spread over the period; afterwards, `verify --tolerance 0.01` compares the
stored values with it, allowing 0.01 m s⁻¹ besides rounding.

## Climatologies

- **Percentiles** 90, 95 and 99 of wind speed and wave height at each grid point, for the
  whole year and for each month, from every 6-hourly time of the catalogue's years. The
  percentile is the smallest stored value whose cumulative frequency reaches it; a value is
  beyond the percentile when strictly greater. Grid and time step are those of the field.
- **Daily mean SST** for each day of the year over a reference period (default 1991–2020):
  mean of an 11-day window, then a 31-day running mean, as in Hobday et al. (2016). The
  warming trend is not removed. The anomaly is the field minus this mean.

Which percentile period the site uses, the reference period of the SST and the rule that
links wind or waves to a cyclone are decisions recorded in the site repository
(`docs/live/DECISIONS.md`).

## Passage of a cyclone

`passage/{wind025,waves}/{YYYY}.npz`, one file per year of the first 6-hourly position, made by
the `passage` command from the two stores, the whole-year p95 and `catalogue_points.parquet`
(code: [`src/sacatalogue/era5/passage.py`](../src/sacatalogue/era5/passage.py)). The rules were
decided by Danilo de Souza on 2026-12-22; the site applies the same ones in the browser.

- **Wind.** A place belongs to the cyclone at the 6-hourly times when it is within 1000 km of
  the centre and no other cyclone of the catalogue is nearer.
- **Waves (a first approximation).** Only waves beyond the place's p95. Each is traced back
  along a great circle, against the mean direction, at the deep-water group speed *g T* / 4π of
  the peak period *T*, 0 to 72 h in steps of 6 h. It belongs to the cyclone when one of these
  earlier places was within 1000 km of the centre at that earlier time and no other cyclone was
  nearer.

| Array | Meaning |
|---|---|
| `track_id`, `first` | cyclone *i* has the entries `first[i]` to `first[i+1]` of the arrays below |
| `cell` | `row * cols + column` on the store's grid |
| `max` | strongest value of the cyclone at the place (code of the store) |
| `steps` | times at which the wind or the waves of the place were the cyclone's |
| `steps_p95` | of these, times beyond the whole-year p95 |
| `steps_limits` | of these, times at or above each value of `limits` (m s⁻¹ or m) |

One step stands for 6 h. Limits of the method: the mean direction and the peak period describe
the whole sea, not one wave train; land in the way is ignored; waves of systems outside the
catalogue can be included; one wave can belong to two cyclones, traced to each at a different
time; and where the p95 of the waves is above a fixed limit, waves between the two are not
counted. `limits` come from public sources listed in the site repository
(`docs/live/CM-14/TASKS.md`, F8); 25 m s⁻¹ has no norm behind it.

Checked on 2009 with preliminary percentiles: equal at every grid point to the site's code (wind:
one cyclone; waves: eight). That year takes about half a minute per store and gives 8.2 MB for
the wind and 0.7 MB for the waves.

## Limits to state next to the maps

- ERA5 underestimates peak winds and small systems, also at 0.25°. The value is a mean
  wind, not a gust.
- With 6-hourly fields, a duration is known only in steps of 6 h and a short peak between
  two times is missed.
- **The sharpness of ERA5's SST changes with time**, because ERA5 takes it from external
  analyses (HadISST2, then OSTIA from September 2007; Hirahara et al. 2016). Root mean
  square of the grid-point Laplacian at 35–45° S, 57–45° W, from one day in five: about
  0.25 °C in 1979–1994, 0.34 in 1995–2006, 0.26 in 2008–2012, 0.54 in 2013–2017 and 0.85 in
  2019–2020. Small-scale anomalies near the Brazil–Malvinas confluence are therefore not
  comparable between periods. The cause of the steps other than 2007 was not looked up.
- The SST map shows coincidence, not cause.

## Running (Swell)

```bash
python scripts/era5/make_ocean_fields.py plan
python scripts/era5/make_ocean_fields.py sample --store wind025       # also waves, sst
python scripts/era5/make_ocean_fields.py run --store waves --conns 2 --max-mb-s 8  # also sst; in tmux; resumes
python scripts/era5/make_ocean_fields.py wind-local --wind-files 'DIR/{var}_{year}_{month:02d}.nc'  # first with --compare 24
python scripts/era5/make_ocean_fields.py check --store wind025        # then verify, climatology
python scripts/era5/make_ocean_fields.py passage --store wind025      # also waves; after climatology
```

`--max-mb-s` limits the mean read rate, to leave the network to other runs.

## References

- Hersbach, H. et al. (2020). *Q. J. R. Meteorol. Soc.* 146, 1999–2049. doi:10.1002/qj.3803.
- Hirahara, S. et al. (2016). Sea surface temperature and sea ice concentration for ERA5.
  ERA Report Series 26, ECMWF.
- Hobday, A. J. et al. (2016). A hierarchical approach to defining marine heatwaves.
  *Prog. Oceanogr.* 141, 227–238. doi:10.1016/j.pocean.2015.12.014.
- Contains modified Copernicus Climate Change Service information. Neither the European
  Commission nor ECMWF is responsible for any use that may be made of it.
