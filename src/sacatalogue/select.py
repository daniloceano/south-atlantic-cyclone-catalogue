"""Apply the catalogue selection rule to a table of track points."""

from __future__ import annotations

import pandas as pd

from .masks import Masks, normalise_lon


def flag_points(points: pd.DataFrame, masks: Masks, lon="lon", lat="lat") -> pd.DataFrame:
    """Return a copy of ``points`` with normalised longitude and two boolean flags."""
    out = points.copy()
    out[lon] = normalise_lon(out[lon].to_numpy())
    out["on_continent"] = masks.on_continent(out[lon].to_numpy(), out[lat].to_numpy())
    out["in_south_atlantic"] = masks.in_south_atlantic(out[lon].to_numpy(), out[lat].to_numpy())
    return out


def select_tracks(points: pd.DataFrame, masks: Masks, track_id="track_id", time="time",
                  lon="lon", lat="lat") -> pd.DataFrame:
    """One row per track with the selection flags.

    ``genesis_on_continent``: first point (earliest ``time``) over the continent.
    ``touches_south_atlantic``: at least one point over the South Atlantic.
    ``selected``: either of the two.
    """
    flagged = flag_points(points, masks, lon, lat).sort_values([track_id, time], kind="stable")
    g = flagged.groupby(track_id, sort=False)
    first = g.head(1).set_index(track_id)
    summary = pd.DataFrame({
        "genesis_time": first[time],
        "genesis_lon": first[lon],
        "genesis_lat": first[lat],
        "genesis_on_continent": first["on_continent"].astype(bool),
        "touches_south_atlantic": g["in_south_atlantic"].any().astype(bool),
        "n_points": g.size(),
        "n_points_south_atlantic": g["in_south_atlantic"].sum().astype(int),
    })
    summary["selected"] = summary["genesis_on_continent"] | summary["touches_south_atlantic"]
    return summary.reset_index()
