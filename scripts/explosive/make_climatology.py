"""Monthly mean sea-level pressure of the Southern Hemisphere, 1981-2020, for the relative criterion.

One field a day (hour 00, 06, 12, 18 UTC in turn) of the public ARCO-ERA5 copy: 14,610 fields, about 32 GB
read over HTTPS without a key, nothing stored but the sums. The mean is taken at 0.25 deg and written every
1 deg (equator to 90 S) in config/mslp_climatology_1981-2020.npz. Method: docs/explosive.md.

  python make_climatology.py part --part 0..3 --work DIR    (four parts, may run together)
  python make_climatology.py join --work DIR
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from era5_surface import read_field

OUT = Path(__file__).resolve().parents[2] / "config/mslp_climatology_1981-2020.npz"


def part(k: int, work: Path) -> None:
    days = pd.date_range("1981-01-01", "2020-12-31", freq="D")
    times = [d + pd.Timedelta(hours=6 * (i % 4)) for i, d in enumerate(days)][k::4]
    # Every fourth day has the same hour, so each part holds one hour of the day.
    total, n = np.zeros((12, 361, 1440)), np.zeros(12, int)
    with ThreadPoolExecutor(8) as ex:
        for i in range(0, len(times), 64):
            block = times[i:i + 64]
            for t, p in zip(block, ex.map(lambda t: read_field("mean_sea_level_pressure", t)[360:] / 100, block)):
                if not np.isfinite(p).all():
                    raise ValueError(f"missing values at {t}")
                total[t.month - 1] += p
                n[t.month - 1] += 1
    np.savez(work / f"part_{k}.npz", total=total, n=n)


def join(work: Path) -> None:
    parts = [np.load(work / f"part_{k}.npz") for k in range(4)]
    n = sum(p["n"] for p in parts)
    mean = sum(p["total"] for p in parts) / n[:, None, None]
    # Difference between two halves (hours 00+12 and 06+18): size of the sampling and time-of-day error.
    half = [sum(parts[k]["total"] for k in ks) / sum(parts[k]["n"] for k in ks)[:, None, None] for ks in ((0, 2), (1, 3))]
    diff = np.abs(half[0] - half[1])[:, 80:281]
    np.savez_compressed(OUT, mslp=mean[:, ::4, ::4].round(2).astype("f4"), fields=n,
                        lat=-np.arange(91.0), lon=np.arange(360.0))
    print(f"{n.sum()} fields; halves differ (20-70 S): median {np.median(diff):.2f}, "
          f"95 % {np.quantile(diff, .95):.2f}, max {diff.max():.2f} hPa; {OUT.stat().st_size / 1e6:.2f} MB")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["part", "join"])
    ap.add_argument("--part", type=int, choices=range(4))
    ap.add_argument("--work", type=Path, required=True)
    a = ap.parse_args()
    a.work.mkdir(parents=True, exist_ok=True)
    part(a.part, a.work) if a.step == "part" else join(a.work)
