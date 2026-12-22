"""Explosive deepening: 24 h fall of the central pressure, classic and relative to the climatology.

Relative rate (Lim and Simmonds 2002, Mon. Wea. Rev. 130, 2188-2209), in bergerons:

    NDRr = -(change in 24 h of [p - climatological p of the place and time of the year]) / 24 hPa
           * sin 60 deg / |sin(mean latitude)|

The classic rate NDRc (Sanders and Gyakum 1980, Mon. Wea. Rev. 108, 1589-1606) uses p alone. A cyclone is
explosive when its largest NDRr is 1 or more (decision of D. Couto de Souza, 2026-12-22). Choices, inputs
and limits: docs/explosive.md.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

CLIMATOLOGY = Path(__file__).resolve().parents[2] / "config" / "mslp_climatology_1981-2020.npz"
WINDOW_H = 24
STEP_H = 6
MISSING = -999.0


def load_climatology(path=CLIMATOLOGY) -> np.ndarray:
    """Monthly mean pressure (hPa): [month, latitude 0 to -90, longitude 0 to 359], 1 deg."""
    return np.load(path)["mslp"].astype("f8")


def climatological_pressure(clim, time, lat, lon) -> np.ndarray:
    """Pressure of the place (bilinear) and day (linear between the middles of the months)."""
    t = pd.DatetimeIndex(time)
    lat, lon = np.asarray(lat, "f8"), np.asarray(lon, "f8") % 360
    month = t.month.to_numpy() - 1 + (t.day.to_numpy() - 0.5 + t.hour.to_numpy() / 24) / t.days_in_month.to_numpy() - 0.5
    m0 = np.floor(month).astype(int)
    y = np.clip(-lat, 0, 90)
    y0 = np.minimum(np.floor(y).astype(int), 89)
    x0 = np.floor(lon).astype(int)
    wm, wy, wx = month - m0, y - y0, lon - x0
    out = np.zeros(len(lat))
    for dm, fm in ((0, 1 - wm), (1, wm)):
        for dy, fy in ((0, 1 - wy), (1, wy)):
            for dx, fx in ((0, 1 - wx), (1, wx)):
                out += fm * fy * fx * clim[(m0 + dm) % 12, y0 + dy, (x0 + dx) % 360]
    return out


def deepening_rates(points: pd.DataFrame, clim: np.ndarray, step_h: int = STEP_H) -> pd.DataFrame:
    """Rates of every 24 h window that starts at a multiple of `step_h` UTC.

    `points`: hourly rows sorted by track_id and time, with lon, lat, mslp, mslp_lon_source and
    mslp_lat_source. The position used is that of the pressure minimum or, where there is none, the
    vorticity centre, to which `mslp` then refers.
    """
    p = points.reset_index(drop=True)
    closed = p["mslp_lon_source"].ne(MISSING)
    lat = p["mslp_lat_source"].where(closed, p["lat"])
    lon = p["mslp_lon_source"].where(closed, p["lon"])
    excess = p["mslp"] - climatological_pressure(clim, p["time"], lat, lon)
    g = p["track_id"]
    end = lambda s: s.shift(-WINDOW_H)  # noqa: E731  (hourly rows)
    whole = end(g).eq(g) & (end(p["time"]) - p["time"]).eq(pd.Timedelta(hours=WINDOW_H))
    start = whole & p["time"].dt.hour.mod(step_h).eq(0)
    # Mean latitude: 6-hourly positions of the window, whatever the step between windows.
    phi = sum(lat.shift(-k) for k in range(0, WINDOW_H + 1, 6)) / (WINDOW_H // 6 + 1)
    scale = np.sin(np.radians(60)) / np.sin(np.radians(phi.abs())) / WINDOW_H
    return pd.DataFrame({
        "track_id": g, "start": p["time"],
        "rate_relative": (excess - end(excess)) * scale,
        "rate_classic": (p["mslp"] - end(p["mslp"])) * scale,
        "mslp_start": p["mslp"], "mslp_end": end(p["mslp"]), "mean_lat": phi,
        "closed_start": closed, "closed_end": closed.shift(-WINDOW_H, fill_value=False),
    })[start].reset_index(drop=True)


def classify(points: pd.DataFrame, clim: np.ndarray, step_h: int = STEP_H) -> pd.DataFrame:
    """One row per cyclone, for the window with the largest relative rate (the first one in a tie)."""
    rates = deepening_rates(points, clim, step_h)
    best = rates.loc[rates.groupby("track_id")["rate_relative"].idxmax()].set_index("track_id")
    out = best.reindex(pd.Index(points["track_id"].unique(), name="track_id"))
    has = out["start"].notna()
    out["explosive"] = out["rate_relative"].ge(1).astype("boolean").where(has)
    out["window_start"] = out.pop("start")
    out["window_end"] = out["window_start"] + pd.Timedelta(hours=WINDOW_H)
    out["pressure_changes_meaning"] = out["closed_start"].ne(out["closed_end"]).astype("boolean").where(has)
    out["rate_classic_max"] = rates.groupby("track_id")["rate_classic"].max()
    cols = ["explosive", "rate_relative", "window_start", "window_end", "mslp_start", "mslp_end", "mean_lat",
            "rate_classic", "rate_classic_max", "closed_start", "closed_end", "pressure_changes_meaning"]
    out[["closed_start", "closed_end"]] = out[["closed_start", "closed_end"]].astype("boolean")
    return out[cols].reset_index()


def to_remeasure(rates: pd.DataFrame) -> pd.DataFrame:
    """Windows of 1 or more whose pressure changes meaning: a pressure minimum at one end only."""
    return rates[rates["closed_start"].ne(rates["closed_end"]) & rates["rate_relative"].ge(1)]


def final_class(rates: pd.DataFrame, remeasured: pd.DataFrame, track_ids) -> pd.DataFrame:
    """One row per cyclone, using only windows with the pressure measured in one way at both ends.

    `remeasured`: `track_id`, `start` and `rate_centre` of every window of :func:`to_remeasure`. Those
    windows count with `rate_centre`; the other windows that change meaning (below 1) are not used.
    `basis` is "low" (pressure minimum at both ends) or "centre" (vorticity centre at both ends). A cyclone
    whose windows all change meaning and are below 1 is not explosive and has no rate; one without any 24 h
    window has no class (null).
    """
    keys = ["track_id", "start"]
    need = to_remeasure(rates)[keys]
    got = remeasured[[*keys, "rate_centre"]]
    if len(need.merge(got.dropna())) != len(need):
        raise ValueError("windows still to be measured again")
    same = rates[rates["closed_start"].eq(rates["closed_end"])]
    use = pd.concat([
        same[[*keys, "rate_relative"]].rename(columns={"rate_relative": "rate"}).assign(
            basis=np.where(same["closed_start"], "low", "centre")),
        need.merge(got).rename(columns={"rate_centre": "rate"}).assign(basis="centre")]).sort_values(keys)
    use = use.reset_index(drop=True)
    best = use.loc[use.groupby("track_id")["rate"].idxmax()].set_index("track_id")
    out = best.reindex(pd.Index(track_ids, name="track_id"))
    has = out.index.isin(rates["track_id"])
    out["explosive"] = out["rate"].ge(1).astype("boolean").where(has)
    out["window_start"] = out.pop("start")
    out["window_end"] = out["window_start"] + pd.Timedelta(hours=WINDOW_H)
    return out[["explosive", "rate", "window_start", "window_end", "basis"]].reset_index()
