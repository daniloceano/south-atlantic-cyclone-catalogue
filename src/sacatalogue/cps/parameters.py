"""The three Cyclone Phase Space parameters of Hart (2003), for one cyclone at one time.

    B    = h [ mean(Z600 - Z900)_right - mean(Z600 - Z900)_left ]   (m)
    -VTL = d(dZ)/d(ln p), 900-600 hPa;  -VTU = the same, 600-300 hPa
    dZ   = Zmax - Zmin within 500 km of the centre, on 7 levels every 50 hPa

Right and left are relative to the motion of the cyclone; h = -1 in the Southern
Hemisphere. Signs are Hart's: B > 0 is frontal, -VT > 0 is a warm core.

The protocol (levels, radius, least-squares fit, motion from the previous position) is
the one of the calculator written by Andres Rodriguez (IAG-USP) for the
paper_energy_patterns project; this is an independent implementation, compared with it in
docs/cps.md. Hart, R. E. (2003), Mon. Wea. Rev. 131, 585-616.
"""

from __future__ import annotations

import numpy as np

G = 9.80665
RADIUS_KM = 500.0
EARTH_KM = 6371.0
LOWER = (900, 850, 800, 750, 700, 650, 600)
UPPER = (600, 550, 500, 450, 400, 350, 300)
LEVELS = tuple(sorted(set(LOWER + UPPER)))
KM_PER_DEG = 111.0


def distance_km(lat0: float, lon0: float, lat: np.ndarray, lon: np.ndarray) -> np.ndarray:
    """Great-circle distance."""
    a, b = np.radians(lat0), np.radians(lat)
    h = np.sin((b - a) / 2) ** 2 + np.cos(a) * np.cos(b) * np.sin(np.radians(lon - lon0) / 2) ** 2
    return 2 * EARTH_KM * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def motion(lat1: float, lon1: float, lat2: float, lon2: float) -> tuple[float, float]:
    """Displacement (east, north) in km. (0, 0) means that the cyclone did not move."""
    dlon = (lon2 - lon1 + 180) % 360 - 180
    return dlon * KM_PER_DEG * np.cos(np.radians(lat1)), (lat2 - lat1) * KM_PER_DEG


def parameters(z: np.ndarray, lat: np.ndarray, lon: np.ndarray, lat0: float, lon0: float,
               move: tuple[float, float] | None, radius_km: float = RADIUS_KM) -> dict[str, float]:
    """B, VTL and VTU from geopotential height z[level, lat, lon] (m) on LEVELS (ascending).

    B is NaN without a motion (first position, or a cyclone that did not move).
    """
    if z.shape[0] != len(LEVELS):
        raise ValueError(f"expected the {len(LEVELS)} levels {LEVELS}")
    la, lo = np.meshgrid(lat, (np.asarray(lon) - lon0 + 180) % 360 - 180, indexing="ij")
    inside = distance_km(lat0, 0.0, la, lo) <= radius_km
    reach = np.degrees(radius_km / EARTH_KM)
    if lat.min() > max(lat0 - reach, -90) or lat.max() < lat0 + reach:
        raise ValueError("the box does not hold the whole circle")
    whole_parallel = np.ptp(np.asarray(lon)) >= 359
    if not whole_parallel and (inside[:, 0].any() or inside[:, -1].any()):
        raise ValueError("the box does not hold the whole circle")
    dz = np.ptp(z[:, inside], axis=1)

    def slope(levels: tuple[int, ...]) -> float:
        k = [LEVELS.index(p) for p in levels]
        return float(np.polyfit(np.log(levels), dz[k], 1)[0])

    b = np.nan
    if move is not None and move != (0.0, 0.0):
        thick = z[LEVELS.index(600)] - z[LEVELS.index(900)]
        x = lo * KM_PER_DEG * np.cos(np.radians(la))
        y = (la - lat0) * KM_PER_DEG
        right = move[0] * y - move[1] * x < 0  # clockwise from the motion
        near = np.hypot(x, y) <= radius_km
        if not whole_parallel and (near[:, 0].any() or near[:, -1].any()):
            raise ValueError("the box does not hold the whole circle")
        h = -1.0 if lat0 < 0 else 1.0
        b = h * float(thick[near & right].mean() - thick[near & ~right].mean())
    return {"B": b, "VTL": slope(LOWER), "VTU": slope(UPPER)}
