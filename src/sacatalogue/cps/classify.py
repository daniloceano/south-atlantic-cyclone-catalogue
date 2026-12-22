"""Label of one time in the Cyclone Phase Space, and how long a label lasts.

Thresholds: de Souza et al. (2026), with extratropical and tropical from Wood et al.
(2023) and subtropical from Gozzo et al. (2014), as used by the paper_energy_patterns
project and the previous monitor data. Changing them is Danilo's decision. The label of
one time is not the type of the cyclone.
"""

from __future__ import annotations

import math

# class: parameter -> open interval (low, high); listed in order of precedence.
INF = math.inf
THRESHOLDS = {
    "tropical": {"B": (-INF, 10.0), "VTL": (0.0, INF), "VTU": (0.0, INF)},
    "subtropical": {"B": (-25.0, 25.0), "VTL": (-50.0, INF), "VTU": (-INF, -10.0)},
    "extratropical": {"B": (10.0, INF), "VTL": (-INF, 0.0), "VTU": (-INF, 0.0)},
}
MIN_HOURS = 36.0  # a class counts as a state of the cyclone only when held this long


def label(p: dict[str, float]) -> str | None:
    """Class of one time; None when a parameter is missing."""
    if not all(math.isfinite(p[k]) for k in ("B", "VTL", "VTU")):
        return None
    for name, spec in THRESHOLDS.items():
        if all(lo < p[k] < hi for k, (lo, hi) in spec.items()):
            return name
    return "unclassified"


def longest_run(hours: list[float], labels: list[str | None], name: str, max_gap_h: float) -> float:
    """Longest time (h) between the first and last of consecutive times with one label."""
    best, start, last = 0.0, None, None
    for h, x in zip(hours, labels):
        if x != name or (last is not None and h - last > max_gap_h):
            start = None
        if x == name:
            start = h if start is None else start
            best = max(best, h - start)
        last = h
    return best
