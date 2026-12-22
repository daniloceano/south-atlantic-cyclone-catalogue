"""Running mean of the CPS parameters along a cyclone, applied before the class is given.

Decision of the project owner (2026-12-22): centred mean of SMOOTH_TIMES times for every
CPS. The mean uses the times that exist in the window: at the ends of the track the window
is shorter, and a time without B (first or stationary position) takes the mean of its
neighbours. The window is a number of times, so its length in hours follows the time step
of the series: 3 times of a 3-hourly series span 6 h.
"""

from __future__ import annotations

import math

SMOOTH_TIMES = 3
STEP_HOURS = 3.0  # the time step for which SMOOTH_TIMES was chosen


def running_mean(values: list[float], n: int = SMOOTH_TIMES) -> list[float]:
    """Centred mean of n (odd) consecutive values of one cyclone, skipping missing ones."""
    if n < 1 or n % 2 == 0:
        raise ValueError(f"the window must be an odd number of times, not {n}")
    half = n // 2
    out = []
    for i in range(len(values)):
        w = [v for v in values[max(i - half, 0):i + half + 1] if math.isfinite(v)]
        out.append(sum(w) / len(w) if w else math.nan)
    return out
