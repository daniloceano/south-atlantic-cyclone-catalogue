"""Read the Gramcianinov et al. (2020) track files into one tidy table.

Source: "Atlantic extratropical cyclone tracks in 41 years of ERA5 and CFSR/CFSv2
databases", Mendeley Data V4, doi:10.17632/kwcvfr52hp.4 (CC BY 4.0). See
``docs/data-format.md`` for the file format as described by the dataset README.

Each monthly file ``ff_cyc_<area>_<source>_YYYYMM.csv`` has no header and five
comma-separated columns: track id, date (UTC), longitude (0-360), latitude and T42
vorticity. The files hold every track that **starts** in that month.

Output columns (one row per track point):

``track_id``
    The source's identifier, unchanged (int64, ``YYYYXXXX``: year and running number;
    the dataset README states it is unique in the database, and the reader checks
    that each identifier occurs in a single file).
``time``
    Timestamp in UTC (timezone-naive ``datetime64[ns]``, as written in the file).
``lon``
    Longitude in degrees east, normalised from 0..360 to -180..180 with
    :func:`sacatalogue.masks.normalise_lon` (exact: ``lon - 360`` for lon >= 180).
``lat``
    Latitude in degrees north (negative in the Southern Hemisphere), unchanged.
``vor42``
    T42 spectrally filtered 850 hPa relative vorticity at the cyclone centre, as stored
    in the source (no change of units or sign; the README gives no units, the values
    are in the TRACK convention of 1e-5 s-1 and positive for these Southern Hemisphere
    cyclones).
``lon_source``
    Longitude exactly as stored in the source (0..360), kept for traceability.
``source_file``, ``source_line``
    File name and 1-based line number of the point in the source file.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .masks import normalise_lon

SOURCE_COLUMNS = ["track_id", "time", "lon_source", "lat", "vor42"]
FILE_PATTERN = re.compile(r"^ff_cyc_(?P<area>[A-Za-z]+)_(?P<source>[a-z0-9]+)_(?P<ym>\d{6})\.csv$")


def track_files(root, source: str = "ERA5", area: str = "ExSAt") -> list[Path]:
    """Sorted list of the monthly files of one reanalysis and one area.

    ``root`` is the dataset folder (``data/raw/gramcianinov_v4``); files are expected in
    ``root/<source>/<area>/`` as in the Mendeley Data layout.
    """
    folder = Path(root) / source / area
    files = sorted(p for p in folder.glob("*.csv") if FILE_PATTERN.match(p.name))
    if not files:
        raise FileNotFoundError(f"no track files in {folder}")
    return files


def read_track_file(path) -> pd.DataFrame:
    """Read one monthly file; values are parsed but not changed (see module doc)."""
    path = Path(path)
    df = pd.read_csv(
        path, header=None, names=SOURCE_COLUMNS,
        dtype={"track_id": "int64", "time": str, "lon_source": "float64",
               "lat": "float64", "vor42": "float64"},
        float_precision="round_trip", skip_blank_lines=False,
    )
    df["time"] = pd.to_datetime(df["time"], format="%Y-%m-%d %H:%M:%S")
    df["source_file"] = path.name
    df["source_line"] = np.arange(1, len(df) + 1, dtype="int64")
    return df


@dataclass
class ReadReport:
    """What the reader found and what (if anything) it dropped."""

    files: int = 0
    points_read: int = 0
    tracks_read: int = 0
    dropped: dict = field(default_factory=dict)   # track_id -> reason
    notes: list = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"files": self.files, "points_read": self.points_read,
                "tracks_read": self.tracks_read,
                "tracks_dropped": {str(k): v for k, v in sorted(self.dropped.items())},
                "notes": self.notes}


def validate(points: pd.DataFrame, report: ReadReport) -> pd.DataFrame:
    """Drop tracks with data problems, recording the reason for each one.

    Problems checked: missing values, longitude outside 0..360, latitude outside
    -90..90, duplicated timestamps within a track, an identifier found in more than
    one file. Timestamps out of order inside a file are reported, not dropped (the
    tables are sorted by time anyway).
    """
    bad: dict = {}

    def mark(ids, reason):
        for i in pd.unique(ids):
            bad.setdefault(int(i), []).append(reason)

    nan_rows = points[["time", "lon_source", "lat", "vor42"]].isna().any(axis=1)
    mark(points.loc[nan_rows, "track_id"], "missing value(s)")
    lon_bad = ~points["lon_source"].between(0.0, 360.0)
    mark(points.loc[lon_bad & ~nan_rows, "track_id"], "longitude outside 0..360")
    lat_bad = ~points["lat"].between(-90.0, 90.0)
    mark(points.loc[lat_bad & ~nan_rows, "track_id"], "latitude outside -90..90")
    dup = points.duplicated(["track_id", "time"], keep=False)
    mark(points.loc[dup, "track_id"], "duplicated timestamp(s)")
    files_per_id = points.groupby("track_id")["source_file"].nunique()
    mark(files_per_id.index[files_per_id > 1], "identifier found in more than one file")

    step = points.groupby(["source_file", "track_id"], sort=False)["time"].diff()
    unordered = points.loc[step < pd.Timedelta(0), "track_id"].nunique()
    if unordered:
        report.notes.append(f"{unordered} track(s) with timestamps out of order in the file "
                            "(kept, sorted by time)")

    report.dropped.update({k: "; ".join(v) for k, v in bad.items()})
    return points[~points["track_id"].isin(list(bad))]


def read_gramcianinov(root, source: str = "ERA5", area: str = "ExSAt",
                      files=None) -> tuple[pd.DataFrame, ReadReport]:
    """Read all monthly files of one reanalysis/area into one validated table.

    Returns ``(points, report)``; ``points`` is sorted by ``track_id`` and ``time``.
    """
    files = list(files) if files is not None else track_files(root, source, area)
    report = ReadReport(files=len(files))
    points = pd.concat([read_track_file(f) for f in files], ignore_index=True)
    report.points_read = len(points)
    report.tracks_read = int(points["track_id"].nunique())
    points = validate(points, report)
    points = points.assign(lon=normalise_lon(points["lon_source"].to_numpy()))
    points = points[["track_id", "time", "lon", "lat", "vor42", "lon_source",
                     "source_file", "source_line"]]
    points = points.sort_values(["track_id", "time"], kind="stable").reset_index(drop=True)
    return points, report
