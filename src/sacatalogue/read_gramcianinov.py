"""Read the Gramcianinov et al. track files into one tidy table.

Two versions of the ERA5 track database are supported (``fmt``):

``"v4"`` — "Atlantic extratropical cyclone tracks in 41 years of ERA5 and CFSR/CFSv2
    databases", Mendeley Data V4, doi:10.17632/kwcvfr52hp.4 (CC BY 4.0). Monthly files
    ``<source>/<area>/ff_cyc_<area>_<source>_YYYYMM.csv`` with five columns: track id,
    date (UTC), longitude (0-360), latitude and T42 vorticity.
``"update"`` — the updated ERA5 database sent by C. B. Gramcianinov to D. Couto de Souza
    (received 2026-12-16; to be published on Zenodo, DOI pending). Monthly files
    ``<area>/ff_cyc_<area>_<source>_YYYYMM_mslp_10spd.csv`` with twelve columns, no
    README: track id, time-step number (``frame``), date (UTC), longitude (0-360),
    latitude, T42 vorticity, then six added fields whose meaning is **inferred** from
    the file-name suffix and the values (not documented; to be confirmed by the
    author): longitude, latitude and value of the MSLP minimum associated with the
    centre (hPa; position -999 where none was found), and longitude, latitude and
    value of the maximum 10 m wind speed around it (m s-1, on the 0.25 degree grid).

In both versions a monthly file holds the tracks that **start** in that month. See
``docs/data-format.md``.

Output columns (one row per track point):

``track_id``
    The source's identifier, unchanged (int64, ``YYYYXXXX``: year and running number;
    the reader checks that each identifier occurs in a single file).
``time``
    Timestamp in UTC (timezone-naive ``datetime64[ns]``). As written in the file, except
    for two documented corrections of the ``update`` files: the month-wrap repair (see
    :func:`repair_month_wrap`) and, then, the per-file time offset measured against V4
    (see :func:`apply_time_offsets`). The value as written is kept in ``time_source``.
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
``frame``, ``time_source``, ``time_repaired``, ``time_shifted``, ``time_offset_hours``, ``mslp_lon_source``, ``mslp_lat_source``, ``mslp``, ``wind10_lon_source``, ``wind10_lat_source``, ``wind10``
    ``update`` files only. ``frame`` is the source's time-step number; ``time_source``
    the date as written; ``time_repaired`` True where the month-wrap repair moved the
    date; ``time_shifted`` True where the per-file offset was added, and
    ``time_offset_hours`` that offset (0 elsewhere). So ``time = time_source`` + whole
    months (if ``time_repaired``) + ``time_offset_hours`` hours. The six added fields
    are stored exactly as in the source (no change of units, sign or sentinel values).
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

UPDATE_EXTRA_COLUMNS = ["mslp_lon_source", "mslp_lat_source", "mslp",
                        "wind10_lon_source", "wind10_lat_source", "wind10"]
UPDATE_COLUMNS = ["track_id", "frame", "time", "lon_source", "lat", "vor42", *UPDATE_EXTRA_COLUMNS]
UPDATE_FILE_PATTERN = re.compile(
    r"^ff_cyc_(?P<area>[A-Za-z]+)_(?P<source>[a-z0-9]+)_(?P<ym>\d{6})_mslp_10spd\.csv$")


@dataclass(frozen=True)
class SourceFormat:
    """Layout and columns of one version of the track database."""

    name: str
    columns: tuple
    pattern: re.Pattern
    folder: str            # relative to the dataset root; {source} and {area} are filled in
    dataset: str           # citation-style description, written to the build log

    def folder_of(self, root, source: str, area: str) -> Path:
        return Path(root) / self.folder.format(source=source, area=area)


FORMATS = {
    "v4": SourceFormat(
        "v4", tuple(SOURCE_COLUMNS), FILE_PATTERN, "{source}/{area}",
        "Gramcianinov et al. (2020), Mendeley Data V4, doi:10.17632/kwcvfr52hp.4"),
    "update": SourceFormat(
        "update", tuple(UPDATE_COLUMNS), UPDATE_FILE_PATTERN, "{area}",
        "Gramcianinov et al., updated ERA5 track database sent by the author to "
        "D. Couto de Souza (received 2026-12-16; Zenodo DOI pending)"),
}


def format_of(fmt) -> SourceFormat:
    return fmt if isinstance(fmt, SourceFormat) else FORMATS[fmt]


def track_files(root, source: str = "ERA5", area: str = "ExSAt", fmt="v4") -> list[Path]:
    """Sorted list of the monthly files of one reanalysis and one area.

    ``root`` is the dataset folder. V4 (``fmt="v4"``): files in ``root/<source>/<area>/``
    as in the Mendeley Data layout. Update (``fmt="update"``): files in ``root/<area>/``
    as received, the reanalysis being named in the file name.
    """
    f = format_of(fmt)
    folder = f.folder_of(root, source, area)
    files = []
    for p in folder.glob("*.csv"):
        m = f.pattern.match(p.name)
        if m and m["area"] == area and m["source"].lower() == source.lower():
            files.append(p)
    if not files:
        raise FileNotFoundError(f"no track files in {folder}")
    return sorted(files)


def read_track_file(path, fmt="v4") -> pd.DataFrame:
    """Read one monthly file; values are parsed but not changed (see module doc)."""
    path = Path(path)
    f = format_of(fmt)
    dtype = {c: "float64" for c in f.columns}
    dtype.update(track_id="int64", time=str)
    if "frame" in f.columns:
        dtype["frame"] = "int64"
    df = pd.read_csv(path, header=None, names=list(f.columns), dtype=dtype,
                     float_precision="round_trip", skip_blank_lines=False)
    df["time"] = pd.to_datetime(df["time"], format="%Y-%m-%d %H:%M:%S")
    df["source_file"] = path.name
    df["source_line"] = np.arange(1, len(df) + 1, dtype="int64")
    return df


MONTH_IN_NAME = re.compile(r"_(\d{4})(\d{2})(?=[_.])")


def file_month_start(name: str) -> pd.Timestamp:
    """First instant (UTC) of the month a monthly file is named after (``..._YYYYMM...``)."""
    m = MONTH_IN_NAME.search(name)
    if not m:
        raise ValueError(f"no YYYYMM in file name {name}")
    return pd.Timestamp(year=int(m[1]), month=int(m[2]), day=1)


def repair_month_wrap(points: pd.DataFrame, report: "ReadReport") -> pd.DataFrame:
    """Repair the dates of ``update`` tracks that wrap back at the end of the month.

    In every ``update`` file the date is ``file month start + (frame - 1) h``
    (checked here for every point). In some files the time-step number of a track that
    goes on into the next month restarts at 1 after the last hour of the month, so the
    date written jumps back to the first hours of the **same** month, while the position
    continues smoothly. Read in file order, each restart of ``frame`` inside a track
    therefore means one month later: the repaired date is
    ``file month start + k months + (frame - 1) h``, where ``k`` is the number of
    restarts so far in the track. ``time_source`` keeps the date as written,
    ``time_repaired`` marks the changed points. A track whose steps are not exactly
    1 h after the repair is left for :func:`validate` to drop.
    """
    points = points.copy()
    points["time_source"] = points["time"]
    starts = {n: file_month_start(n) for n in points["source_file"].unique()}
    start = points["source_file"].map(starts)
    written = start + pd.to_timedelta(points["frame"] - 1, unit="h")
    if not (written == points["time"]).all():
        bad = points.loc[written != points["time"], "track_id"].unique()
        raise ValueError(f"date != file month start + (frame - 1) h for tracks {bad[:10].tolist()}")
    order = points.sort_values(["source_file", "source_line"]).index
    p = points.loc[order]
    restart = p.groupby("track_id", sort=False)["frame"].diff().lt(0)
    k = restart.astype("int64").groupby(p["track_id"], sort=False).cumsum()
    months = k.reindex(points.index)
    base = start.copy()
    later = months > 0
    if later.any():
        shift = {(n, m): starts[n] + pd.DateOffset(months=int(m))
                 for n, m in set(zip(points.loc[later, "source_file"], months[later]))}
        base[later] = [shift[key] for key in zip(points.loc[later, "source_file"], months[later])]
    points["time"] = base + pd.to_timedelta(points["frame"] - 1, unit="h")
    points["time_repaired"] = points["time"] != points["time_source"]
    n_tracks = int(points.loc[points["time_repaired"], "track_id"].nunique())
    report.repaired = {"tracks": n_tracks, "points": int(points["time_repaired"].sum()),
                       "files": int(points.loc[points["time_repaired"], "source_file"].nunique())}
    if n_tracks:
        report.notes.append(
            f"month-wrap repair: {report.repaired['points']} points of {n_tracks} tracks in "
            f"{report.repaired['files']} files had a date one month too early (frame restarting at 1); "
            "repaired, original kept in time_source")
    # After the repair every step, in file order, must be exactly 1 h.
    p = points.loc[order]
    step = p.groupby("track_id", sort=False)["time"].diff().dropna()
    off = p.loc[step.index[step != pd.Timedelta(hours=1)], "track_id"].unique()
    report.not_hourly = [int(i) for i in off]
    return points


def load_time_offsets(path) -> dict:
    """Read a per-file time-offset table (``config/time_offsets_*.yaml``).

    Returns ``{file name: offset in hours}``. The file is written by
    ``scripts/measure_time_offsets.py``; its ``offsets`` mapping gives, for each listed
    file, ``offset_hours`` (V4 - update, a whole number of hours) and ``tracks``.
    """
    import yaml

    cfg = yaml.safe_load(Path(path).read_text())
    out = {}
    for name, d in (cfg.get("offsets") or {}).items():
        h = d["offset_hours"]
        if int(h) != h or h == 0:
            raise ValueError(f"{path}: offset of {name} must be a non-zero whole number of hours, got {h}")
        out[str(name)] = int(h)
    return out


def apply_time_offsets(points: pd.DataFrame, offsets: dict, report: "ReadReport") -> pd.DataFrame:
    """Add the per-file time offset to the dates of the listed ``update`` files.

    ``offsets`` maps a file name to a whole number of hours (V4 - update). It lists only
    files in which **every** track equals a V4 track (same positions and T42 vorticity,
    unique partner) at times shifted by the same constant offset; see
    ``scripts/measure_time_offsets.py``, ``config/time_offsets_update_2026-12-16.yaml`` and
    ``docs/data-format.md``. Applied after :func:`repair_month_wrap`: ``time`` becomes
    ``time + offset``; ``time_source`` is unchanged; ``time_shifted`` and
    ``time_offset_hours`` record the change. Files not listed are untouched.
    """
    points = points.copy()
    hours = points["source_file"].map(offsets).fillna(0).astype("int64")
    points["time_offset_hours"] = hours
    points["time_shifted"] = hours != 0
    points["time"] = points["time"] + pd.to_timedelta(hours, unit="h")
    sh = points[points["time_shifted"]]
    read_files = set(points["source_file"].unique())
    report.shifted = {"files_listed": len(offsets),
                      "files": int(sh["source_file"].nunique()),
                      "tracks": int(sh["track_id"].nunique()),
                      "points": int(len(sh)),
                      "listed_not_read": sorted(set(offsets) - read_files)}
    if len(sh):
        report.notes.append(
            f"per-file time offset: {report.shifted['points']} points of {report.shifted['tracks']} tracks in "
            f"{report.shifted['files']} files moved later by the offset measured against V4; "
            "original kept in time_source")
    return points


@dataclass
class ReadReport:
    """What the reader found and what (if anything) it dropped."""

    files: int = 0
    points_read: int = 0
    tracks_read: int = 0
    dropped: dict = field(default_factory=dict)   # track_id -> reason
    notes: list = field(default_factory=list)
    fmt: str = "v4"
    repaired: dict = field(default_factory=dict)  # month-wrap repair (update format)
    not_hourly: list = field(default_factory=list)
    shifted: dict = field(default_factory=dict)   # per-file time offset (update format)

    def as_dict(self) -> dict:
        d = {"files": self.files, "points_read": self.points_read,
             "tracks_read": self.tracks_read,
             "tracks_dropped": {str(k): v for k, v in sorted(self.dropped.items())},
             "notes": self.notes, "format": self.fmt}
        if self.fmt == "update":
            d["month_wrap_repair"] = self.repaired
            d["time_offset_correction"] = self.shifted or None
        return d


def validate(points: pd.DataFrame, report: ReadReport) -> pd.DataFrame:
    """Drop tracks with data problems, recording the reason for each one.

    Problems checked: missing values, longitude outside 0..360, latitude outside
    -90..90, duplicated timestamps within a track, an identifier found in more than
    one file. Timestamps out of order inside a file are reported, not dropped (the
    tables are sorted by time anyway).
    """
    bad: dict = {}

    def mark(ids, reason):
        for i in pd.unique(pd.Series(ids)):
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
    mark(report.not_hourly, "time step not 1 h in file order (after the month-wrap repair)")

    step = points.groupby(["source_file", "track_id"], sort=False)["time"].diff()
    unordered = points.loc[step < pd.Timedelta(0), "track_id"].nunique()
    if unordered:
        report.notes.append(f"{unordered} track(s) with timestamps out of order in the file "
                            "(kept, sorted by time)")

    report.dropped.update({k: "; ".join(v) for k, v in bad.items()})
    return points[~points["track_id"].isin(list(bad))]


def read_gramcianinov(root, source: str = "ERA5", area: str = "ExSAt",
                      files=None, fmt="v4", time_offsets=None) -> tuple[pd.DataFrame, ReadReport]:
    """Read all monthly files of one reanalysis/area into one validated table.

    ``fmt`` is ``"v4"`` (Mendeley Data V4) or ``"update"`` (database sent by the
    author, 2026-12-16). ``time_offsets`` (``update`` only) is ``None`` (no offset
    correction), a ``{file name: hours}`` mapping or the path of an offsets YAML file
    (see :func:`apply_time_offsets`). Returns ``(points, report)``; ``points`` is sorted
    by ``track_id`` and ``time``.
    """
    f = format_of(fmt)
    files = list(files) if files is not None else track_files(root, source, area, f)
    report = ReadReport(files=len(files), fmt=f.name)
    points = pd.concat([read_track_file(p, f) for p in files], ignore_index=True)
    report.points_read = len(points)
    report.tracks_read = int(points["track_id"].nunique())
    if f.name == "update":
        points = repair_month_wrap(points, report)
        if time_offsets is not None and not isinstance(time_offsets, dict):
            time_offsets = load_time_offsets(time_offsets)
        points = apply_time_offsets(points, time_offsets or {}, report)
        if time_offsets is None:
            report.shifted = {}
    elif time_offsets:
        raise ValueError("time_offsets applies to the update format only")
    points = validate(points, report)
    points = points.assign(lon=normalise_lon(points["lon_source"].to_numpy()))
    cols = ["track_id", "time", "lon", "lat", "vor42", "lon_source"]
    if f.name == "update":
        cols += ["frame", "time_source", "time_repaired", "time_shifted", "time_offset_hours",
                 *UPDATE_EXTRA_COLUMNS]
    points = points[cols + ["source_file", "source_line"]]
    points = points.sort_values(["track_id", "time"], kind="stable").reset_index(drop=True)
    return points, report
