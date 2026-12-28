# Cyclone Phase Space (front CM-07)

Thermal structure of a cyclone at each time, by Hart (2003). **Status: method approved by Danilo
(2026-12-22) and used for the 19 notable cyclones; the run over the catalogue is ready and not started.**

Code: [`src/sacatalogue/cps/`](../src/sacatalogue/cps/), [`scripts/cps/`](../scripts/cps/). Tests:
[`tests/test_cps.py`](../tests/test_cps.py). Provenance: `metadata/sources.json` →
`era5_arco_025_hourly`, `cps_previous`, `akara_track_souza_2026`.

## Parameters

Geopotential height *Z* from ERA5 (0.25°, 37 levels), circle of 500 km around the centre:

- **B** (m): mean 900–600 hPa thickness on one side of the motion minus the other side; the sign is set
  so that B > 0 is a frontal cyclone (left minus right in the Southern Hemisphere).
- **−VTL**, **−VTU**: least-squares slope of ΔZ = Zmax − Zmin against ln *p*, every 50 hPa, in
  900–600 and 600–300 hPa. Positive = warm core. Stored as `VTL`, `VTU` with Hart's sign.
- **Motion:** from the previous position to the present one. Without it (first position, or a
  cyclone that did not move) B is missing and the time has no class.

This is the protocol of the calculator by **Andres Rodriguez (IAG-USP)**, used for the previous
monitor data, written again here. The gale radius (`SIZE`) of that calculator is not computed.

## Running mean

Decision of Danilo (2026-12-22): **centred mean of 3 times** of B, −VTL and −VTU, for every CPS, before the
class is given (`src/sacatalogue/cps/smooth.py`). It was chosen on 3-hourly series, so the window spans 6 h; an
hourly series (the catalogue tracks are hourly) must be computed every 3 h for the mean to have the same meaning.
Missing values are skipped: the ends of a track use a shorter window, and a time without B takes the mean of its
neighbours. Test against 5 times: see "Test of the running mean".

## Class of one time

Thresholds of the previous data (de Souza et al. 2026; Wood et al. 2023; Gozzo et al. 2014), in
order of precedence:

| Class | B (m) | −VTL | −VTU |
|---|---|---|---|
| tropical | < 10 | > 0 | > 0 |
| subtropical | −25 to 25 | > −50 | < −10 |
| extratropical | > 10 | < 0 | < 0 |

The class of one time is **not** the type of the cyclone: a class counts as a state only when held
for 36 h, and the previous protocol adds guards against warm seclusions (site repository,
`data/README.md`, Dataset 5). Neither is applied to the catalogue yet.

## Comparison with the previous CPS (2026-12-22)

`scripts/cps/compare_with_previous.py`: 72 times of 1979–2020 drawn with a fixed seed over latitude
bands and classes, positions and values as in the previous site JSON (rounded to 0.01).

| Result | Times |
|---|---|
| Same values with the field of the stated hour (within 0.03) | 50 |
| Same values with the field of **one hour before or after** | 21 (all 1979–1992) |
| B differs by 0.25 m, VTL and VTU equal: at 73° S the previous box (± 15° of longitude) cut the circle | 1 |

So the method is reproduced, and the previous data have a defect: in the sample, 21 of 29 times before
1994 used a field one hour off (none of 43 from 1994 on). The effect there reaches 68 in VTL, 33 in VTU
and 2.9 m in B. The cause was not looked for; the likely one is the previous calculator accepting the
nearest time of its input file. The new code reads the exact hour and stops if the box does not hold
the circle.

## The 19 notable cyclones (2026-12-22)

`scripts/cps/notable_cases.py`, 165 published times; no position interpolated. Results:
`docs/live/CM-07/` of the site repository. Sensitivity of the class (142 times with a class):

| Change | Same class |
|---|---|
| Centre moved to the ERA5 pressure minimum (median 73 km away, up to 295 km) | 87 % |
| Motion from the previous to the next position | 99 % |
| Radius of 300 km | 66 % (−VTU higher by 34, median: more tropical classes) |

These figures are without the running mean.

## Test of the running mean (2026-12-22)

**Akará, full 3-hourly track of de Souza et al. (2026)** (`scripts/cps/notable_series.py`, 65 times). The values
agree with the ones the authors computed (repository Victorrani/Cyclone_Analysis, `Akara/CPS/cps_completo.csv`): median
difference of 0.9 m in B, 0.9 in −VTL and 0.8 in −VTU, no bias above 0.3; the class after the 3-time mean is the same in 64 of 65.

| Mean | First to last tropical time in the main period | Interruption |
|---|---|---|
| Published text | 02-17 06Z to 02-21 06Z | not mentioned in the summary read |
| 3 times | 02-17 06Z to 02-21 06Z (also 02-16 18Z to 02-17 00Z, before one time without class) | 02-18 06Z to 15Z |
| 5 times | 02-16 21Z to 02-21 06Z | 02-18 06Z to 15Z |

In the interruption −VTU is between −3 and −13, in the authors' values too. Their plotting script in that repository
uses 5 times (`cria_cps.py`); Danilo states that the paper used 3, and the dates above fit 3 better.

**The 19 notable cyclones, every 3 h** (published positions interpolated linearly, for this test only):

| Mean | Times with a class (of 493) | Changes of class | Agreement with the published class |
|---|---|---|---|
| none | 458 | 66 | 82 of 123 |
| 3 times | 483 | 53 | 99 of 144 |
| 5 times | 490 | 42 | 100 of 144 |

With 3 and 5 times the class is the same in 92 % of the times; the differences are at the edges of each period.

**Previous 3-hourly CPS** (`scripts/cps/smoothing_previous.py`, 188,573 times, 6,761 cyclones; the figures from 1994 on
are the same within 0.1 points for the first column):

| Mean | Same class as without mean | Runs of one class per cyclone | Cyclones holding 36 h: subtropical / tropical |
|---|---|---|---|
| none | 100 % | 5.1 | 754 / 16 |
| 3 times | 93.1 % | 3.7 | 925 / 18 |
| 5 times | 89.9 % | 3.1 | 1,087 / 19 |

A longer mean makes it easier to hold a class for 36 h: the mean and the 36 h rule are not independent. No guard
against warm seclusions is applied in this table, so these are not counts of subtropical or tropical cyclones.

## The whole catalogue

`scripts/cps/make_cps.py` (`plan`, `sample`, `run`, `progress`, `assemble`, `check`) → `data/processed/catalogue_cps.parquet`.

- **Times:** 00, 03, … 21 UTC of every track, at the track position. The previous data started at the genesis hour of each
  cyclone; fixed hours share the ERA5 fields among cyclones. The motion comes from the position 3 h before, so B is missing at the
  first time, which then takes the mean of its neighbours.
- **Reading:** only the parts of each ERA5 file that hold the levels and latitudes in use, by byte range
  (`arco.read_rows`): 11 to 17 MB instead of about 80 MB per time, with identical values. About 1.6 TB for 1979–2021.
- **Gentle on the network (2026-12-28):** at most `--workers` × `--conns` connections, reused from day to day; `--max-mb-s` limits the
  mean rate of the run; after 8 failed days in a row (`--max-failures`) it stops by itself instead of trying every day left. The values do not change.
- **Everywhere on the globe:** cyclones that cross 180° and those near the pole are computed like the others (the box grows to
  the whole parallel).
- **Columns:** `track_id`, `time`, `lat`, `lon`; `B`, `VTL`, `VTU` as computed; `*_mean3` after the running mean; `cps_class`, the class of
  that time, **not** the type of the cyclone. The 36 h rule and the warm-seclusion guards are not applied here.
- **Caution:** over high ground (Andes, Antarctica) the 900 hPa level is below the surface, where ERA5 extrapolates.

Test (2026-12-22), 18 cyclones of 2003 and 2019 that began at a multiple of 3 h, and two artificial tracks (across 180° and at
86.5° S): in the 598 times shared with the previous CPS, VTL and VTU agree within 0.05 and B within 0.03 m, except two times (0.03 and
1.5 m; the test positions are rounded to 0.01°, which turns the direction of an almost stationary cyclone). A run killed half
way and restarted gives the same table.

## References

Hart, R. E. (2003), *Mon. Wea. Rev.* 131, 585–616. Gozzo, L. F. et al. (2014), *J. Climate* 27,
8543–8562. Wood et al. (2023) and de Souza et al. (2026): as cited in the previous protocol, not
checked again here. Contains modified Copernicus Climate Change Service information.
