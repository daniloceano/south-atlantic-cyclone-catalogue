"""Life-cycle phases of the catalogue tracks with CycloPhaser.

Front CM-05 (decision of D. Couto de Souza: CycloPhaser with the existing
configuration for TRACK, calibrated for the Gramcianinov database).

The configuration is the calibration preset ``params-track`` of the CycloPhaser
repository (``research/labels/configs/cyclophaser_params-track.yaml``), copied
**verbatim** into ``config/cyclophaser_params-track.yaml`` with its origin and sha256
recorded in ``metadata/sources.json`` → ``cyclophaser``. It is loaded as is; this module
only refuses keys that are not arguments of ``cyclophaser.determine_periods`` and
switches plotting and exporting off.

Sign convention. The catalogue stores ``vor42`` as in the source: a positive magnitude
for these Southern Hemisphere cyclones (see ``docs/data-format.md``). CycloPhaser's
``hemisphere="southern"`` expects cyclones as **negative** vorticity (it multiplies by
-1 only for ``"northern"``). The series passed is therefore ``-vor42`` with
``hemisphere="southern"``; a positive magnitude passed as is would be read as an
anticyclone and the phases would come out in reverse (checked in
``tests/test_phases.py``). Nothing is stored with the changed sign: only the phase
labels are kept.
"""

from __future__ import annotations

import inspect
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

# Arguments this module controls itself; a configuration may not set them.
CONTROLLED = {"series", "x", "plot", "plot_steps", "export_dict"}
# Sections of the calibration presets that hold determine_periods arguments.
SECTIONS = {"filter_params", "phase_params"}


def load_params(path: str | Path) -> dict:
    """Read a CycloPhaser configuration (YAML mapping of determine_periods arguments).

    The calibration presets of the CycloPhaser repository (``params-track``) have three
    sections: ``metadata`` (ignored here), ``filter_params`` and ``phase_params``, which
    are merged (a key in both is an error). A top-level mapping under one of the keys
    ``determine_periods``, ``params`` or ``periods`` is accepted too. Unknown keys are an error: a misspelt parameter would otherwise be
    silently replaced by its default.
    """
    from cyclophaser import determine_periods

    raw = yaml.safe_load(Path(path).read_text())
    if not isinstance(raw, dict):
        raise ValueError(f"{path}: expected a mapping of parameters")
    if SECTIONS & set(raw):
        # Layout of the CycloPhaser calibration presets (e.g. params-track):
        # metadata (provenance only, ignored here; recorded by the run log),
        # filter_params and phase_params (both determine_periods arguments).
        extra = sorted(set(raw) - SECTIONS - {"metadata"})
        if extra:
            raise ValueError(f"{path}: unexpected top-level keys next to the sections: {extra}")
        merged: dict = {}
        for section in sorted(SECTIONS & set(raw)):
            part = raw[section] or {}
            if not isinstance(part, dict):
                raise ValueError(f"{path}: {section} is not a mapping")
            clash = sorted(set(part) & set(merged))
            if clash:
                raise ValueError(f"{path}: {clash} set in more than one section")
            merged.update(part)
        raw = merged
    else:
        for key in ("determine_periods", "params", "periods"):
            if isinstance(raw.get(key), dict) and len(raw) <= 3:
                raw = raw[key]
                break
    allowed = set(inspect.signature(determine_periods).parameters) - CONTROLLED
    unknown = sorted(set(raw) - allowed)
    if unknown:
        raise ValueError(f"{path}: not arguments of cyclophaser.determine_periods: {unknown}")
    if "hemisphere" in raw and raw["hemisphere"] != "southern":
        raise ValueError(f"{path}: hemisphere={raw['hemisphere']!r}; this module passes -vor42 "
                         "with hemisphere='southern' (see the module docstring)")
    return dict(raw)


def track_phases(times: pd.DatetimeIndex, vor42: np.ndarray, params: dict) -> pd.Series:
    """Phase label per point of one track (index = times)."""
    from cyclophaser import determine_periods

    series = pd.Series(-np.asarray(vor42, dtype="float64"), index=pd.DatetimeIndex(times))
    kw = {**params, "hemisphere": "southern", "plot": False, "plot_steps": False,
          "export_dict": False}
    out = determine_periods(series, **kw)
    periods = out["periods"].reindex(series.index)
    return periods.astype("object")


def phases_for_points(points: pd.DataFrame, params: dict) -> tuple[pd.DataFrame, list[dict]]:
    """Run CycloPhaser on every track of ``points`` (track_id, time, vor42).

    Returns the table ``track_id, time, phase`` (one row per input point; ``phase`` is
    null where CycloPhaser gave no label) and the list of failures (track_id, error).
    A failing track keeps null phases; nothing is invented.
    """
    pts = points.sort_values(["track_id", "time"], kind="stable")
    rows, failures = [], []
    for tid, g in pts.groupby("track_id", sort=False):
        times = pd.DatetimeIndex(g["time"])
        try:
            labels = track_phases(times, g["vor42"].to_numpy(), params).to_numpy()
        except Exception as exc:  # recorded, never hidden
            failures.append({"track_id": int(tid), "error": f"{type(exc).__name__}: {exc}"[:300]})
            labels = np.full(len(g), None, dtype=object)
        rows.append(pd.DataFrame({"track_id": np.int64(tid), "time": times, "phase": labels}))
    table = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
        columns=["track_id", "time", "phase"])
    table["phase"] = table["phase"].where(table["phase"].notna(), None)
    return table, failures
