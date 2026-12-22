# Explosive deepening

Work in progress (front CM-08): calculated for the catalogue on 2026-12-22, not on the site yet. The method uses the `mslp`
column as it is and flags the doubtful cyclones (D. Couto de Souza, 2026-12-22); whether to recalculate the pressure from ERA5 is to be
reviewed later.

## Method

Explosive: largest relative rate (Lim and Simmonds 2002, below) of 1 bergeron or more. Criterion chosen by D. Couto de Souza, 2026-12-22.
Code: `src/sacatalogue/explosive.py`; run: `scripts/explosive/make_explosive.py`.

- **Pressure and position:** `mslp`; position of the minimum or, where it is −999, the vorticity centre. No smoothing.
- **Windows:** 24 h, starting at 00, 06, 12 and 18 UTC. The log also gives the count with a start at every hour. A cyclone without a whole
  window has no class (null), which is not the same as "not explosive".
- **Latitude:** mean of the five 6-hourly positions of the window.
- **Climatology:** monthly mean of 1981–2020, one ERA5 field a day with the hour changing (14,610 fields), 1°, interpolated in space and
  to the day: `config/mslp_climatology_1981-2020.npz`, made by `scripts/explosive/make_climatology.py`. Its two halves differ by 0.5 hPa
  (median) and 1.8 hPa (95 %) between 20 and 70° S. Lim and Simmonds do not describe theirs.
- **Final class** (decision of D. Couto de Souza, 2026-12-22; `make_explosive.py final`): only windows with the pressure measured in one way at both
  ends count. A window of 1 or more with a minimum at one end only is measured again from ERA5, with the pressure at the vorticity centre at both ends;
  below 1 it is left out. A cyclone may then be explosive through another window. Output: `catalogue_explosive_final.parquet` (`explosive`, `rate`,
  window, `basis`: "low" or "centre"). Consequences: a rate at the vorticity centre is usually lower than one at the minimum (0.14 bergeron, median of the 995 below), and a
  cyclone whose windows all have a minimum at one end only and are below 1 is "not explosive" without a rate.
- **Kept for each cyclone by the first calculation** (`run`, `catalogue_explosive.parquet`): largest relative rate with its window, pressures and latitude; classic rate of the same window and its largest value;
  `pressure_changes_meaning`, true when only one end of the window has a pressure minimum (see the next section).

On the 638 cyclones of the test below, with 6-hourly pressures and this climatology, 81 are explosive (87 with the first, coarser
climatology), 9 of them with a change of meaning; 61 have a rate between 0.9 and 1.1, so the class of many cyclones is sensitive to small choices.

## Result for the catalogue (2026-12-22)

2,871 of 25,508 cyclones are explosive (11.3 %); 1,124 have no whole window. Most in July (351), fewest in January (149). Report: site
repository, `docs/live/CM-08/RUN_01_REPORT.md`.

- **995 of the 2,871 (35 %) have a change of meaning**, against 9 of 81 in the test. The database finds no closed low at about a quarter of its
  points (76 of 300 sampled), the simple search of the test at 12 %, so the test underestimated the problem.
- The flag alone says little about the class: many flagged cyclones are far above 1. `make_explosive.py doubtful` therefore measures the pressure
  **at the vorticity centre at both ends** for each flagged cyclone (`confirmed` when that rate is 1 or more too), and the lowest value within 5° as a
  second reading. On the catalogue (2026-12-22): 636 of the 995 confirmed, 359 not; report in the site repository, `docs/live/CM-08/RUN_02_REPORT.md`.
- **The number is high against published ones and is not validated yet.** Lim and Simmonds (2002) count 26 a year in the whole
  hemisphere, with 2.5° data and windows from 00 UTC only; here there are about 68 a year. Andrade et al. (2024) find 271 and 299 in 2010–2020 in their box with
  the classic criterion; 436 here with the relative one. With windows from 00 UTC only
  there are 1,631 (39 a year). With the classic criterion in the box of Andrade et al., 856 of 5,324 cyclones (16 %) against their 299 of 2,705 (11 %). Xu et al. (2024,
  *Geosci. Lett.* 11, 38), with the relative criterion on ERA5 at 100 km, count 51.7 a year at 50–70° S around the globe.
- With a window start at every hour there would be 3,475.

## What `mslp` and `wind10` hold

The updated track database has no README, so the two columns were compared with ERA5 at 0.25° (public ARCO-ERA5
copy) on the four tracks kept in `tests/data`: 214 hourly points, 1979 and 2001
(`scripts/explosive/check_pressure_wind_columns.py`, 2026-12-22).

| Column | Finding | Difference from ERA5 |
|---|---|---|
| `mslp`, position given (91 points) | Pressure at a minimum near the vorticity centre: 1.6° away (median), 4.8° at most | mean −0.03 hPa, at most 0.2 |
| `mslp`, position −999 (123 points) | Pressure **at the vorticity centre**: no central low was found | mean 0.01 hPa, at most 0.4 |
| `wind10` | Highest 10 m wind within 6° of the vorticity centre, as Gramcianinov et al. (2020) describe for that database | equal, except near the 6° edge (at most 1 m s⁻¹) |

So the pressure series changes meaning when the position appears or disappears. Where the minimum exists, it is 2.5 hPa
(median, 5.4 at most) below the value at the vorticity centre: a cyclone that gains a closed low during the 24 h
looks as if it had deepened that much more. Limits: four tracks only; the author has not confirmed the meaning; whether a
minimum can belong to a neighbouring cyclone was not tested.

## Published criteria

Rate in bergerons: fall of pressure in 24 h, divided by 24 hPa, times sin 60° / |sin φ|. Explosive: 1 or more.

- **Classic** (NDRc): central pressure. Sanders and Gyakum (1980, *Mon. Wea. Rev.* 108, 1589–1606). Used in the South Atlantic by
  Andrade et al. (2024, *An. Acad. Bras. Ciênc.* 96, e20231051): 271 cases in 2010–2020 with one method and 299 with another
  (11 % of the cyclones), 15–60° S, 75–10° W, most in winter.
- **Relative** (NDRr): central pressure minus the climatological pressure of the place and time of the year. Lim and Simmonds (2002,
  *Mon. Wea. Rev.* 130, 2188–2209), who find the classic one inappropriate in the Southern Hemisphere, because a
  cyclone that moves south loses pressure only by changing place. They count 26 a year in the whole hemisphere (2.5° data).
- **Combined**: Allen et al. (2010, *J. Climate* 23, 6468–6484). Only the abstract was read; the exact rule was not checked.

Read: Lim and Simmonds and Andrade et al., through a page reader that summarises. Sanders and Gyakum was **not** read
in the original; its definition comes from Lim and Simmonds and the AMS glossary. φ is the mean latitude of the 24 h here; Lim and
Simmonds do not say which latitude they use.

## Test on four years

`scripts/explosive/compare_criteria.py`, 2026-12-22: the 638 cyclones of 1985, 1995, 2005 and 2015 in the previous
monitor catalogue (genesis near South America), every 6 h, any 24 h window, no smoothing. Climatology: monthly mean of 1981–2020 from
three fields a month, interpolated to the day. Cyclones under 24 h are never explosive.

| Central pressure | Classic | Relative | Both |
|---|---|---|---|
| Closed low within 5°, else vorticity centre (like the column) | 162 (25.4 %) | 87 (13.6 %) | 81 |
| Closed lows only | 140 (21.9 %) | 79 (12.4 %) | 73 |
| Lowest value within 5° | 133 (20.8 %) | 73 (11.4 %) | 66 |
| Vorticity centre | 140 (21.9 %) | 71 (11.1 %) | 64 |

The criterion matters more than the pressure used. The percentages hold for these cyclones, not for the 25 thousand of the
catalogue, most of which form elsewhere. The closed low is found here with a simple search on the 0.25° grid, not with the
method of the database.
