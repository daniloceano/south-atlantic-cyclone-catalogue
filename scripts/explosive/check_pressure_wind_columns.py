"""What do `mslp` and `wind10` of the updated track database hold? Check against ERA5 at 0.25 deg.

Reads the four tracks of the update kept in tests/data (214 hourly points) and, for each point, the
mean-sea-level pressure and 10 m wind of the public ARCO-ERA5 copy (HTTPS, no key, about 3 GB).
Result and interpretation: docs/explosive.md. Usage: python check_pressure_wind_columns.py --cache DIR
"""
import argparse
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from era5_surface import angular_distance, read_field
from sacatalogue.read_gramcianinov import read_gramcianinov

ROOT = Path(__file__).resolve().parents[2]
NAMES = ("mean_sea_level_pressure", "10m_u_component_of_wind", "10m_v_component_of_wind")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, required=True)
    a = ap.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    files = []
    for f in sorted((ROOT / "tests/data").glob("*_mslp_10spd_excerpt.csv")):
        # The reader takes the month and the time offset from the original file name.
        files.append(Path(shutil.copy(f, a.cache / f.name.replace("_excerpt", ""))))
    points, _ = read_gramcianinov(None, files=files, fmt="update",
                                  time_offsets=ROOT / "config/time_offsets_update_2026-12-16.yaml")

    def one_time(item):
        t, group = item
        p, u, v = (read_field(n, t) for n in NAMES)
        p, w = p / 100, np.hypot(u, v)
        rows = []
        for r in group.itertuples():
            d = angular_distance(r.lat, r.lon)
            iy, ix = np.unravel_index(d.argmin(), d.shape)
            closed = r.mslp_lon_source != -999
            row = {"track_id": r.track_id, "closed": closed,
                   "mslp - ERA5 at the vorticity centre": r.mslp - p[iy, ix],
                   "wind10 - ERA5 maximum within 6 deg": r.wind10 - w[d <= 6].max(),
                   "wind10 - ERA5 at its position": r.wind10 - w[round((90 - r.wind10_lat_source) * 4),
                                                                round(r.wind10_lon_source * 4) % 1440]}
            if closed:
                row["mslp - ERA5 at its position"] = r.mslp - p[round((90 - r.mslp_lat_source) * 4),
                                                                round(r.mslp_lon_source * 4) % 1440]
                row["distance of the minimum (deg)"] = angular_distance(r.mslp_lat_source, r.mslp_lon_source)[iy, ix]
            rows.append(row)
        return rows

    with ThreadPoolExecutor(6) as ex:
        rows = [r for part in ex.map(one_time, points.groupby("time")) for r in part]
    table = pd.DataFrame(rows)
    pd.set_option("display.width", 200)
    for closed, g in table.groupby("closed"):
        print(f"\npressure-minimum position {'given' if closed else '= -999'}: {len(g)} points")
        print(g.drop(columns=["track_id", "closed"]).dropna(axis=1, how="all").describe(
            percentiles=[0.05, 0.5, 0.95]).T.round(3).to_string())


if __name__ == "__main__":
    main()
