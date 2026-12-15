"""Genesis-region labels (cyclogenesis hotspots), see ``config/genesis_regions.yaml``.

The boxes and the rule are copied from the code that built the old monitor catalogue;
nothing here is a new scientific definition.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def regions_containing(lon, lat, regions: dict) -> list[list[str]]:
    """For each point, the names of the boxes that contain it (bounds inclusive)."""
    lon = np.atleast_1d(np.asarray(lon, dtype=float))
    lat = np.atleast_1d(np.asarray(lat, dtype=float))
    hits = [[] for _ in range(lon.size)]
    for name, (lon_min, lat_min, lon_max, lat_max) in regions.items():
        inside = (lon >= lon_min) & (lon <= lon_max) & (lat >= lat_min) & (lat <= lat_max)
        for i in np.flatnonzero(inside):
            hits[i].append(name)
    return hits


def genesis_region(lon, lat, regions: dict) -> pd.Series:
    """Label of the box containing each genesis point; null when in none.

    A point on a shared edge of two boxes (possible only on lon = -52 between SE-BR
    and LA-PLATA) has no unique label in the original definition, whose result
    depended on the order in which parallel jobs finished. Such points are labelled
    null here and must be reported by the caller (see :func:`boundary_cases`).
    """
    hits = regions_containing(lon, lat, regions)
    return pd.Series([h[0] if len(h) == 1 else None for h in hits], dtype="object")


def boundary_cases(lon, lat, regions: dict) -> list[int]:
    """Positions of points that fall in more than one box."""
    return [i for i, h in enumerate(regions_containing(lon, lat, regions)) if len(h) > 1]
