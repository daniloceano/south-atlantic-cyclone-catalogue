# Wind, waves and sea surface temperature for the site (front CM-14)

Three stores that the site reads around the open cyclone, in the same file format as the
CM-11 store ([era5.md](era5.md)). Code: [`scripts/era5/make_ocean_fields.py`](../scripts/era5/make_ocean_fields.py),
[`src/sacatalogue/era5/ocean.py`](../src/sacatalogue/era5/ocean.py). Provenance:
`metadata/sources.json` → `era5_arco_0p25_ocean`. Tests: `tests/test_ocean_fields.py`.

| Store | Fields | Grid | Times | Read | Kept |
|---|---|---|---|---|---|
| `wind025` | 10 m wind speed | 0.25° | 6-hourly | 123 GB | 7.1 GB |
| `waves` | significant height, peak period, mean direction | 0.5° | 6-hourly | 222 GB | 2.7 GB |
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
python scripts/era5/make_ocean_fields.py run --conns 2 --max-mb-s 10  # in tmux; resumes
python scripts/era5/make_ocean_fields.py check --store wind025        # then verify, climatology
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
