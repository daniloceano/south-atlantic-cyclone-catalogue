"""What the wind and the waves of the CM-14 stores did during the passage of each cyclone.

Rules decided by Danilo on 2026-12-22 (site repository, ``docs/live/DECISIONS.md``); the
site computes the same in the browser (``site/src/lib/passage.ts``):

- **wind**: a place belongs to the cyclone at the times when it is within 1000 km of the
  centre and no other cyclone of the catalogue is nearer;
- **waves**, a first approximation: a wave beyond the place's whole-year p95 is traced
  back from the place, against its mean direction, at the deep-water group speed of its peak
  period, 0 to 72 h in steps of 6 h. It belongs to the cyclone when one of these earlier
  places was within 1000 km of the centre at that earlier time and no other cyclone was
  nearer. Land in the way is ignored, and direction and period describe the whole sea.

Values are compared as stored codes, so "beyond" is exact.
"""

from __future__ import annotations

from datetime import datetime, timedelta

import numpy as np

from .encoding import NODATA

PASSAGE_KM = 1000.0
EARTH_KM = 6371.0
TRACE_HOURS = 72
STEP_HOURS = 6
GROUP_KMH = 9.81 / (4 * np.pi) * 3.6  # deep-water group speed, km/h per second of period
FIELD = {"wind025": "ws10", "waves": "hs"}
# Fixed limits (m/s, m): site repository, docs/live/CM-14/TASKS.md, F8.
LIMITS = {"wind025": (14.4, 17.5, 20.0, 25.0), "waves": (2.5, 3.0, 3.5, 4.0)}

Centre = tuple[float, float]  # latitude, longitude


def distance_km(lat, lon, centre: Centre) -> np.ndarray:
    la, lo, b, c = np.radians(lat), np.radians(lon), np.radians(centre[0]), np.radians(centre[1])
    h = np.sin((la - b) / 2) ** 2 + np.cos(la) * np.cos(b) * np.sin((lo - c) / 2) ** 2
    return 2 * EARTH_KM * np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def displace(lat, lon, bearing, km) -> tuple[np.ndarray, np.ndarray]:
    """The place ``km`` away along a great circle that starts with ``bearing`` (degrees)."""
    a, b, q, d = np.radians(lat), np.radians(lon), np.radians(bearing), km / EARTH_KM
    la = np.arcsin(np.sin(a) * np.cos(d) + np.cos(a) * np.sin(d) * np.cos(q))
    lo = b + np.arctan2(np.sin(q) * np.sin(d) * np.cos(a), np.cos(d) - np.sin(a) * np.sin(la))
    return np.degrees(la), np.degrees(lo)


def owned(lat, lon, own: Centre, others: list[Centre]) -> np.ndarray:
    """Places within 1000 km of ``own`` with no nearer centre among ``others``."""
    d = distance_km(lat, lon, own)
    ok = d <= PASSAGE_KM
    for o in others:
        if distance_km(own[0], own[1], o) < 2 * PASSAGE_KM:  # farther ones cannot be nearer
            ok &= ~(distance_km(lat, lon, o) < d)
    return ok


def traced(lat, lon, period, coming_from, lags: list[tuple[int, Centre, list[Centre]]]) -> np.ndarray:
    """Waves that, some hours before, were at a place of the cyclone; NaN never is."""
    out = np.zeros(np.shape(lat), bool)
    for hours, own, others in lags:
        la, lo = displace(lat, lon, coming_from, GROUP_KMH * period * hours)
        out |= owned(la, lo, own, others)
    return out


def times_needed(store: str, track: dict[datetime, Centre]) -> list[datetime]:
    """Times of the store that can hold wind or waves of the cyclone."""
    if store == "wind025":
        return sorted(track)
    n = (max(track) - min(track)).total_seconds() / 3600 + TRACE_HOURS
    return [min(track) + timedelta(hours=h) for h in range(0, int(n) + 1, STEP_HOURS)]


def passage(store: str, track: dict[datetime, Centre], others: dict[datetime, list[Centre]], read,
            p95: np.ndarray, lat: np.ndarray, lon: np.ndarray, limits: list[int]) -> dict[str, np.ndarray]:
    """The passage of one cyclone, only at the places it reached.

    ``track``: centres at the 6-hourly times; ``others``: centres of the other cyclones at
    those times; ``read(field, time)``: codes of the store, or None when it has no such time
    (tp and mwd: values, NaN = no data); ``p95`` and ``limits``: codes.

    Returns ``cell`` (row-major index), ``max`` (code), ``steps`` (times that belong to the
    cyclone), ``steps_p95`` and ``steps_limits`` [limit, cell] (times beyond p95, times at or
    above each limit). One step stands for 6 h. For waves only those beyond p95 are looked at,
    so ``steps`` equals ``steps_p95`` and a limit below the local p95 is not counted in full.
    """
    n = p95.size
    top = np.full(n, NODATA, "int16")
    steps, beyond = np.zeros(n, "uint16"), np.zeros(n, "uint16")
    over = np.zeros((len(limits), n), "uint16")
    p, la, lo = p95.ravel(), lat.ravel(), lon.ravel()
    for t in times_needed(store, track):
        code = read(FIELD[store], t)
        if code is None:
            continue
        v = code.ravel()
        if store == "wind025":
            own = track[t]
            reach = np.degrees(PASSAGE_KM / EARTH_KM)
            i = np.flatnonzero((np.abs(la - own[0]) <= reach + 0.01) & (v != NODATA))
            i = i[owned(la[i], lo[i], own, others.get(t, []))]
        else:
            i = np.flatnonzero((v != NODATA) & (p != NODATA) & (v > p))
            back = [(h, t - timedelta(hours=h)) for h in range(0, TRACE_HOURS + 1, STEP_HOURS)]
            lags = [(h, track[u], others.get(u, [])) for h, u in back if u in track]
            i = i[traced(la[i], lo[i], read("tp", t).ravel()[i], read("mwd", t).ravel()[i], lags)]
        top[i] = np.maximum(top[i], v[i])
        steps[i] += 1
        beyond[i] += (p[i] != NODATA) & (v[i] > p[i])
        for k, x in enumerate(limits):
            over[k, i] += v[i] >= x
    cell = np.flatnonzero(steps)
    return {"cell": cell.astype("int32"), "max": top[cell], "steps": steps[cell], "steps_p95": beyond[cell],
            "steps_limits": over[:, cell]}
