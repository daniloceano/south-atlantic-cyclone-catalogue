# Explosive deepening

Work in progress (front CM-08). This page holds what the pressure and wind columns of the track database mean
and the test of the published criteria. **The criterion is not chosen yet**, and nothing here is in the catalogue.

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
