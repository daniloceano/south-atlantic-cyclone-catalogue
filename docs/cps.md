# Cyclone Phase Space (front CM-07)

Thermal structure of a cyclone at each time, by Hart (2003). **Status: method compared with the
previous data and tested on the 19 notable cyclones; not yet applied to the catalogue.**

Code: [`src/sacatalogue/cps/`](../src/sacatalogue/cps/), [`scripts/cps/`](../scripts/cps/). Tests:
[`tests/test_cps.py`](../tests/test_cps.py). Provenance: `metadata/sources.json` →
`era5_arco_025_hourly`, `cps_previous`.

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

## References

Hart, R. E. (2003), *Mon. Wea. Rev.* 131, 585–616. Gozzo, L. F. et al. (2014), *J. Climate* 27,
8543–8562. Wood et al. (2023) and de Souza et al. (2026): as cited in the previous protocol, not
checked again here. Contains modified Copernicus Climate Change Service information.
