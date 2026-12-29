#!/usr/bin/env python3
"""Write ``docs/build-report.md`` and ``docs/figures/genesis_map.png`` from a build.

Reads the outputs of ``build_catalogue.py`` and ``match_old_catalogue.py`` and checks a
random sample of tracks point by point against the original text files, with a parser
independent of the reader (plain ``str.split`` and ``float``).

Usage (on Swell, after the build and the matching):
  python scripts/make_build_report.py --processed data/processed
The raw folder and the format are taken from the build log. If ``compare_v4.json``
(``scripts/compare_with_v4.py``) is in the processed folder, a comparison section is added.
"""

from __future__ import annotations

import argparse
import json
import sys
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import yaml  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sacatalogue.paths import data_root  # noqa: E402
from sacatalogue.masks import Masks  # noqa: E402
from sacatalogue.read_gramcianinov import FORMATS, read_gramcianinov  # noqa: E402

SEED = 20261215          # fixed, so the sample is reproducible
N_SELECTED, N_REJECTED = 5, 3
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


def raw_lines(path: Path, track_id: int):
    """(line number, fields) of one track, parsed from the text independently of the reader."""
    out = []
    with open(path, encoding="ascii") as fh:
        for n, line in enumerate(fh, start=1):
            f = line.rstrip("\n").split(",")
            if int(f[0]) == track_id:
                out.append((n, f))
    return out


EXTRA = ["mslp_lon_source", "mslp_lat_source", "mslp", "wind10_lon_source", "wind10_lat_source", "wind10"]


def compare(track_id: int, cat: pd.DataFrame, raw_dir: Path, fmt: str = "v4") -> dict:
    """Compare one track of the catalogue with its source lines, field by field.

    V4 lines: id, date, lon, lat, vor42. Update lines: id, frame, date, lon, lat, vor42,
    six added fields. For the update, the date written must equal ``time_source``, and
    ``time - time_offset_hours`` must equal it too unless the point is flagged
    ``time_repaired`` (then it must be exactly one or more whole months later, see the
    reader); ``time_shifted`` must be set exactly where ``time_offset_hours`` is not 0.
    """
    cat = cat.sort_values("source_line")
    path = raw_dir / cat["source_file"].iloc[0]
    lines = raw_lines(path, track_id)
    nums = [n for n, _ in lines]
    ok = len(lines) == len(cat)
    off = 1 if fmt == "update" else 0
    if ok:
        for (n, f), (_, r) in zip(lines, cat.iterrows()):
            lon_src = float(f[2 + off])
            expected_lon = lon_src - 360.0 if lon_src >= 180.0 else lon_src
            written = pd.Timestamp(datetime.strptime(f[1 + off], "%Y-%m-%d %H:%M:%S"))
            if fmt == "update":
                base = r["time"] - pd.Timedelta(hours=int(r["time_offset_hours"]))
                t_ok = (written == r["time_source"] and int(f[1]) == r["frame"]
                        and bool(r["time_shifted"]) == (int(r["time_offset_hours"]) != 0)
                        and (base == written if not r["time_repaired"]
                             else (base > written and base.day == written.day
                                   and base.hour == written.hour)))
                t_ok &= all(float(v) == r[c] for v, c in zip(f[6:12], EXTRA))
            else:
                t_ok = written == r["time"]
            ok &= (n == r["source_line"] and int(f[0]) == r["track_id"] and t_ok
                   and lon_src == r["lon_source"] and expected_lon == r["lon"]
                   and float(f[3 + off]) == r["lat"] and float(f[4 + off]) == r["vor42"])
    contiguous = nums == list(range(nums[0], nums[0] + len(nums))) if nums else False
    return {"track_id": track_id, "file": path.name,
            "lines": f"{nums[0]}–{nums[-1]}" if nums else "—", "contiguous": contiguous,
            "n_points": len(cat), "identical": bool(ok),
            "first_raw": ",".join(lines[0][1]) if lines else "",
            "first_cat": cat.iloc[0], "last_raw": ",".join(lines[-1][1]) if lines else "",
            "last_cat": cat.iloc[-1]}


def fmt_point(r) -> str:
    return (f"{r['track_id']}, {r['time']:%Y-%m-%d %H:%M:%S}, lon {r['lon']:.6f} "
            f"(source {r['lon_source']:.6f}), lat {r['lat']:.6f}, vor42 {r['vor42']:.6f}")


def genesis_map(cyc: pd.DataFrame, masks: Masks, ne_land: Path, path: Path, short: str = "V4") -> None:
    fig, ax = plt.subplots(figsize=(8.5, 7.5), dpi=110)
    land = json.loads(ne_land.read_text())["features"]
    for feat in land:
        geom = feat["geometry"]
        polys = geom["coordinates"] if geom["type"] == "MultiPolygon" else [geom["coordinates"]]
        for poly in polys:
            x, y = np.asarray(poly[0]).T
            ax.fill(x, y, color="#e6e6e6", lw=0.3, ec="#8c8c8c", zorder=1)
    # Exact outline of the South Atlantic mask, evaluated on a 0.1 degree grid.
    lon = np.arange(-82.0, 30.0, 0.1)
    lat = np.arange(-66.0, 6.0, 0.1)
    LON, LAT = np.meshgrid(lon, lat)
    sa = masks.in_south_atlantic(LON.ravel(), LAT.ravel()).reshape(LON.shape)
    ax.contour(LON, LAT, sa.astype(float), levels=[0.5], colors="#1f1f1f", linewidths=1.0, zorder=3)
    a, b = cyc["genesis_on_continent"], cyc["touches_south_atlantic"]
    groups = [("South Atlantic only", ~a & b, "#2b6cb0"),
              ("continent only", a & ~b, "#c05621"),
              ("both criteria", a & b, "#2f855a")]
    for label, m, color in groups:
        ax.scatter(cyc.loc[m, "genesis_lon"], cyc.loc[m, "genesis_lat"], s=1.2, c=color,
                   alpha=0.5, lw=0, label=f"{label} ({int(m.sum())})", zorder=2, rasterized=True)
    ax.set_xlim(-100, 40)
    ax.set_ylim(-80, 10)
    ax.set_aspect("equal")
    ax.set_xlabel("longitude (°E)")
    ax.set_ylabel("latitude (°N)")
    ax.set_title(f"Genesis points of the selected tracks (ERA5, Gramcianinov et al., {short})\n"
                 "black line: South Atlantic mask of the selection rule", fontsize=9)
    leg = ax.legend(loc="lower left", markerscale=6, fontsize=8, title="criterion", title_fontsize=8)
    for h in leg.legend_handles:
        h.set_alpha(1)
    ax.grid(lw=0.3, color="#bbbbbb")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def comparison_section(x: dict) -> list:
    """Section 6: the updated database against Mendeley Data V4 (from compare_v4.json)."""
    v4, up, ids, same, cont, mw = x["v4"], x["update"], x["ids"], x["same_id"], x["content"], x["month_wrap"]
    L = ["\n## 6. Comparison with Mendeley Data V4\n",
         "Generated by `scripts/compare_with_v4.py` (both versions read with the same reader; nothing in V4 is "
         "changed). \"Identical\" means the same timestamps and exactly the same source longitude, latitude and T42 "
         "vorticity at every point.\n",
         "### Files and format\n"]
    lv, lu = v4["layout"], up["layout"]
    L.append(table(["", "V4 (Mendeley Data)", "Update (received 2026-12-16)"], [
        ["Raw folder (Swell)", f"`{v4['raw']}`", f"`{up['raw']}`"],
        ["ERA5 South Atlantic folder", f"`{lv['folder']}/`", f"`{lu['folder']}/`"],
        ["Monthly files", lv["files"], lu["files"]],
        ["File names", f"`{lv['first_file']}` … `{lv['last_file']}`", f"`{lu['first_file']}` … `{lu['last_file']}`"],
        ["Columns per line", lv["columns"], lu["columns"]],
        ["First line", f"`{lv['first_line']}`", f"`{lu['first_line']}`"],
        ["README", ", ".join(f"`{r}`" for r in lv["readme"]) or "none", ", ".join(f"`{r}`" for r in lu["readme"]) or "none"],
        ["Other files in the folder", lv["other_files"], lu["other_files"]],
    ]))
    L.append("\nThe update adds a second column (`frame`, the time-step number) and six fields after the vorticity "
             "(inferred: position and value of the MSLP minimum, hPa, position −999 when none; position and value of "
             "the maximum 10 m wind speed, m s⁻¹, on the 0.25° grid). Its files cover one more year.\n")
    L.append("\n### Period and counts\n")
    L.append(table(["", "V4", "Update"], [
        ["Time range of the points (UTC)", " – ".join(v4["time_range"]), " – ".join(up["time_range"])],
        ["Genesis years", "–".join(map(str, v4["genesis_years"])), "–".join(map(str, up["genesis_years"]))],
        ["ERA5 ExSAt tracks", f"{v4['tracks']:,}", f"{up['tracks']:,}"],
        ["Points", f"{v4['points']:,}", f"{up['points']:,}"],
        ["Tracks dropped by the reader", v4["dropped_by_reader"], up["dropped_by_reader"]],
    ] + ([[f"Catalogue: selected tracks", f"{x['builds']['v4']['selected_tracks']:,}",
           f"{x['builds']['update']['selected_tracks']:,}"]] if {"v4", "update"} <= set(x["builds"]) else [])))
    years = sorted(set(map(int, v4["per_year"])) | set(map(int, up["per_year"])))
    L.append("\nTracks per genesis year:\n")
    L.append(table(["Year", "V4", "Update", "Update − V4"],
                   [[y, v4["per_year"].get(str(y), v4["per_year"].get(y, 0)), up["per_year"].get(str(y), up["per_year"].get(y, 0)),
                     up["per_year"].get(str(y), up["per_year"].get(y, 0)) - v4["per_year"].get(str(y), v4["per_year"].get(y, 0))]
                    for y in years]))
    L.append("\n### Identifiers and identical tracks\n")
    L.append(table(["Quantity", "Tracks"], [
        ["Identifiers in both versions", f"{ids['common']:,}"],
        ["  of which the two tracks are identical", f"{same['identical']:,}"],
        ["  of which they differ", f"{same['not_identical']:,}"],
        *[[f"    {k}", f"{v:,}"] for k, v in same["how_they_differ"].items()],
        ["Identifiers only in V4", f"{ids['only_v4']:,}"],
        ["Identifiers only in the update", f"{ids['only_update']:,}"],
        ["Update tracks with an identical V4 track (any identifier)", f"{cont['update_tracks_with_identical_v4_track']:,}"],
        ["  of which under the same identifier", f"{cont['of_which_same_id']:,}"],
        ["Update tracks with the same timestamps and positions in V4 (vor42 ignored)",
         f"{cont['update_tracks_with_same_positions_in_v4_ignoring_vor42']:,}"],
        ["Update tracks without an identical V4 track", f"{cont['update_tracks_without_identical_v4_track']:,}"],
        ["  of which with genesis after V4's last time", f"{cont['of_which_genesis_after_v4_end']:,}"],
        ["V4 tracks without an identical update track", f"{cont['v4_tracks_without_identical_update_track']:,}"],
    ]))
    L.append("\n### Month-wrap repair checked against V4\n")
    L.append(table(["Quantity", "Tracks"], [
        ["Update tracks with repaired dates", f"{mw['repaired_tracks']:,}"],
        ["  of which ending within V4's period", f"{mw['repaired_tracks_ending_within_v4_period']:,}"],
        ["  identical to a V4 track **with the repaired dates**", f"{mw['with_identical_v4_track_using_repaired_dates']:,}"],
        ["  same timestamps and positions as a V4 track with the repaired dates (vor42 ignored)",
         f"{mw['with_identical_v4_track_positions_only_repaired_dates']:,}"],
        ["  identical to a V4 track with the dates as written", f"{mw['with_identical_v4_track_using_dates_as_written']:,}"],
        ["Tracks not repaired with an identical V4 track (for comparison)", f"{mw['not_repaired_tracks_with_identical_v4_track']:,}"],
    ]))
    oc, ms = x.get("time_offset_correction"), x.get("measure")
    if oc and oc["tracks"]:
        L.append("\n### Per-file time-offset correction checked against V4\n")
        if ms:
            L.append(f"Measured by `scripts/measure_time_offsets.py` on the update read **without** the correction "
                     f"(commit `{ms['code_commit'][:9]}`): of {ms['update_tracks']:,} update tracks, "
                     + ", ".join(f"{v:,} {k}" for k, v in ms["tracks_by_status"].items())
                     + f". Files listed (100 % of tracks shifted by one offset): **{ms['files_listed']}** "
                     f"({ms['tracks_listed']:,} tracks). Files with shifted tracks **not** listed: "
                     f"**{len(ms['files_with_shifted_tracks_not_listed'])}**"
                     + ("" if not ms["files_with_shifted_tracks_not_listed"] else " — " + "; ".join(
                         f"`{f}` ({d['reason']}: {d['status']})"
                         for f, d in ms["files_with_shifted_tracks_not_listed"].items()))
                     + ".\n")
        L.append(table(["Quantity", "Value"], [
            ["Offsets file", f"`{Path(oc['offsets_file']).name}`" if oc["offsets_file"] else "—"],
            ["Files / tracks / points corrected", f"{oc['files']} / {oc['tracks']:,} / {oc['points']:,}"],
            ["Corrected tracks identical to a V4 track **with the corrected dates** (times included)",
             f"**{oc['identical_to_v4_with_corrected_dates']:,}** of {oc['tracks']:,}"],
            ["  of which with a unique V4 partner", f"{oc['with_unique_v4_partner']:,}"],
            ["Corrected tracks identical to a V4 track with the dates before the correction",
             f"{oc['identical_to_v4_before_correction']:,}"],
            ["Corrected files in which every track is identical to V4", f"{oc['files_all_tracks_identical']} of {oc['files']}"],
            ["Offset V4 − update (hours: tracks)", ", ".join(f"+{k}: {v:,}" for k, v in oc["offset_hours_tracks"].items())],
        ]))
        L.append("\nPer corrected file:\n")
        L.append(table(["File", "Offset (h)", "Tracks", "Identical to V4 after the correction"],
                       [[f"`{f}`", f"+{d['offset_h']}", d["tracks"], d["identical_to_v4"]]
                        for f, d in oc["per_file"].items()]))
        wc = x.get("wind_check")
        if wc:
            L.append("\n**Which dates are right?** `scripts/diagnostics/check_time_offset_with_old_wind.py` (run on "
                     "the uncorrected build of 2026-12-16, `data/processed/update_uncorrected/`) compares "
                     "the update's `wind10` (inferred: maximum 10 m wind near the centre, sampled by TRACK at the real "
                     "time of each step) with the old monitor's ERA5 10 m wind maxima, computed at V4's times "
                     f"(random sample of {wc['sample_per_group']} old tracks per group, seed {wc['seed']}; the two "
                     "wind definitions differ, so only the size of the difference matters):\n")
            L.append(table(["Tracks", "Alignment", "Sample tracks", "Points", "Mean \\|Δwind10\\| (m s⁻¹)"],
                           [[r["group"], r["alignment"], r["tracks"], f"{r['points']:,}", r["mean_abs_diff_m_s"]]
                            for r in wc["table"]]))
            L.append("\nThe shifted tracks agree as well as the unshifted ones only when aligned on V4's dates: the "
                     "update's fields were sampled at V4's times and the dates written in these files are early by "
                     "the offset, which is what the correction removes.\n")
    ts = x.get("time_shift")
    if ts:
        L.append("\n### Tracks still equal to V4 at other times\n")
        L.append("After the corrections above, update tracks with no identical V4 track were paired with V4 tracks "
                 "on the values alone (the same sequence of source longitude, latitude and T42 vorticity, exactly, "
                 "with a unique V4 partner), and the time offset V4 − update was measured. These tracks are "
                 "**not** corrected.\n")
        L.append(table(["Quantity", "Value"], [
            ["Update tracks equal to a V4 track except for the times", f"{ts['update_tracks_same_values_other_times']:,}"],
            ["Offset V4 − update (hours: tracks)", ", ".join(f"{k}: {v:,}" for k, v in ts["shift_hours_v4_minus_update"].items()) or "—"],
            ["Update files holding such tracks", ts["files_with_shifted_tracks"]],
            ["Per genesis year (update identifier)", ", ".join(f"{k}: {v}" for k, v in ts["per_year"].items()) or "—"],
        ]))
        if ts["per_file"]:
            L.append("\nPer update file (tracks in the file; identical to V4; same values at shifted times, offset):\n")
            L.append(table(["File", "Tracks", "Identical to V4", "Shifted", "Offset (h)"],
                           [[f"`{f}`", d["tracks_in_file"], d["tracks_identical_to_v4"], d["shifted_tracks"], d["shift_h"]]
                            for f, d in ts["per_file"].items()]))
        wc = x.get("wind_check") if not (oc and oc["tracks"]) else None
        if wc:
            L.append("\n**Which dates are right?** `scripts/diagnostics/check_time_offset_with_old_wind.py` compares "
                     "the update's `wind10` (inferred: maximum 10 m wind near the centre, sampled by TRACK at the real "
                     "time of each step) with the old monitor's ERA5 10 m wind maxima, computed at V4's times "
                     f"(random sample of {wc['sample_per_group']} old tracks per group, seed {wc['seed']}; the two "
                     "wind definitions differ, so only the size of the difference matters):\n")
            L.append(table(["Tracks", "Alignment", "Sample tracks", "Points", "Mean \\|Δwind10\\| (m s⁻¹)"],
                           [[r["group"], r["alignment"], r["tracks"], f"{r['points']:,}", r["mean_abs_diff_m_s"]]
                            for r in wc["table"]]))
            L.append("\nIf the shifted tracks agree as well as the unshifted ones only when aligned on V4's dates, "
                     "the update's fields were sampled at V4's times and **the dates written in these files are "
                     "early by the offset**.\n")
        if not (oc and oc["tracks"]):
            L.append("\n**The catalogue keeps the update's dates as written** (only the month-wrap repair is "
                     "applied): changing them is a scientific decision, to be taken with the author.\n")
    return L


def table(header, rows) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=None, help="dataset folder (default: from the build log)")
    ap.add_argument("--processed", default=str(data_root() / "processed"))
    ap.add_argument("--report", default=str(ROOT / "docs" / "build-report.md"))
    ap.add_argument("--figure", default=str(ROOT / "docs" / "figures" / "genesis_map.png"))
    args = ap.parse_args()
    proc = Path(args.processed)

    log = json.loads((proc / "build_log.json").read_text())
    raw = Path(args.raw or log["inputs"]["raw_folder"])
    fmt = log["inputs"].get("format", "v4")
    c = log["counts"]
    pts = pd.read_parquet(proc / "catalogue_points.parquet")
    cyc = pd.read_parquet(proc / "catalogue_cyclones.parquet")
    match = json.loads((proc / "match_summary.json").read_text())
    pairs = pd.read_csv(proc / "old_to_new_ids.csv")
    raw_dir = FORMATS[fmt].folder_of(raw, log["inputs"]["reanalysis"], log["inputs"]["area"])
    cmp_path = proc / "compare_v4.json"
    cmp = json.loads(cmp_path.read_text()) if cmp_path.exists() else None
    wc_path = proc / "time_offset_wind_check.json"
    if cmp and wc_path.exists():
        cmp["wind_check"] = json.loads(wc_path.read_text())
    ms_path = proc / "time_offsets_measure.json"
    if cmp and ms_path.exists():
        cmp["measure"] = json.loads(ms_path.read_text())

    # Independent recount from the tables themselves.
    assert len(cyc) == c["selected_tracks"] and len(pts) == c["selected_points"]
    assert cyc["track_id"].is_unique
    assert (cyc.set_index("track_id")["n_points"] == pts.groupby("track_id").size()).all()

    # ---- samples ---------------------------------------------------------------------
    rng = np.random.default_rng(SEED)
    all_points, _ = read_gramcianinov(raw, log["inputs"]["reanalysis"], log["inputs"]["area"], fmt=fmt,
                                      time_offsets=log["arguments"].get("time_offsets"))
    rejected_ids = np.setdiff1d(all_points["track_id"].unique(), cyc["track_id"].to_numpy())
    sel_sample = sorted(rng.choice(cyc["track_id"].to_numpy(), N_SELECTED, replace=False).tolist())
    rej_sample = sorted(rng.choice(rejected_ids, N_REJECTED, replace=False).tolist())
    samples = [("selected", compare(t, pts[pts["track_id"] == t], raw_dir, fmt)) for t in sel_sample]
    samples += [("rejected", compare(t, all_points[all_points["track_id"] == t], raw_dir, fmt)) for t in rej_sample]
    if fmt == "update" and pts["time_repaired"].any():
        # One more, chosen on purpose: a selected track with month-wrap-repaired dates.
        rep_ids = np.sort(pts.loc[pts["time_repaired"], "track_id"].unique())
        t = int(rng.choice(rep_ids))
        samples.append(("selected, repaired dates (chosen)", compare(t, pts[pts["track_id"] == t], raw_dir, fmt)))
    if fmt == "update" and "time_shifted" in pts and pts["time_shifted"].any():
        # And one selected track whose dates were corrected by the per-file offset.
        sh_ids = np.sort(pts.loc[pts["time_shifted"], "track_id"].unique())
        t = int(rng.choice(sh_ids))
        samples.append(("selected, offset-corrected dates (chosen)",
                        compare(t, pts[pts["track_id"] == t], raw_dir, fmt)))

    # ---- map -------------------------------------------------------------------------
    sel_cfg = yaml.safe_load((ROOT / "config" / "selection.yaml").read_text())
    ne_dir = Path(log["arguments"]["natural_earth"])
    masks = Masks.from_config(sel_cfg, ne_dir)
    fig_path = Path(args.figure)
    short = "updated database (2026-12-16)" if fmt == "update" else "V4"
    genesis_map(cyc, masks, ne_dir / sel_cfg["natural_earth"]["land"], fig_path, short)
    fig_kb = fig_path.stat().st_size / 1024

    # ---- report ----------------------------------------------------------------------
    bc = c["by_criterion"]
    per_year = pd.DataFrame({"read": pd.Series(c["per_year_read"]),
                             "selected": pd.Series(c["per_year_selected"])}).fillna(0).astype(int)
    per_year.index = per_year.index.astype(int)
    cyc_year = cyc["genesis_time"].dt.year
    a, b = cyc["genesis_on_continent"], cyc["touches_south_atlantic"]
    per_year["continent only"] = (a & ~b).groupby(cyc_year).sum()
    per_year["South Atlantic only"] = (~a & b).groupby(cyc_year).sum()
    per_year["both"] = (a & b).groupby(cyc_year).sum()
    per_year = per_year.fillna(0).astype(int).sort_index()
    per_month = pd.Series(c["per_month_selected"])
    per_month.index = per_month.index.astype(int)
    regions = c["genesis_region"]

    code = log["code"]
    L = []
    L.append(f"# Build report — catalogue from the Gramcianinov et al. ERA5 tracks, {short}\n")
    L.append("Generated by `scripts/make_build_report.py` from the outputs of "
             "`scripts/build_catalogue.py` and `scripts/match_old_catalogue.py`. "
             "Every number below is measured from the data; none is typed by hand.\n")
    L.append(table(["Item", "Value"], [
        ["Built at (UTC)", log["built_at_utc"]],
        ["Host", f"`{log['host']}` (Swell)"],
        ["Code", f"`{code['commit']}` on `{code['branch']}`" + (" (uncommitted changes!)" if code["dirty"] else "")],
        ["Input", f"{log['inputs']['dataset']}; `{log['inputs']['reanalysis']}/{log['inputs']['area']}`, "
                  f"{c['files']} monthly files"],
        ["Raw folder", f"`{log['inputs']['raw_folder']}`"],
        ["Input check", log["inputs"]["manifest_check"]],
        ["Reader format", f"`{fmt}`"],
        ["Outputs", ", ".join(f"`{k}` ({v['bytes'] / 1e6:.1f} MB, sha256 `{v['sha256'][:12]}…`)"
                              for k, v in log["outputs"].items())],
        ["Timing", f"{log['timing_s']['total_s']:.0f} s"],
    ]))
    L.append("\n## 1. Counts\n")
    L.append(table(["Quantity", "Value"], [
        ["ERA5 ExSAt tracks read", f"{c['tracks_read']:,}"],
        ["ERA5 ExSAt points read", f"{c['points_read']:,}"],
        ["Tracks dropped for data problems", c["tracks_dropped"]],
        ["**Tracks selected**", f"**{c['selected_tracks']:,}**"],
        ["Points of the selected tracks", f"{c['selected_points']:,}"],
        ["Selected: genesis on the continent only", f"{bc['continent_only']:,}"],
        ["Selected: South Atlantic only", f"{bc['south_atlantic_only']:,}"],
        ["Selected: both criteria", f"{bc['both']:,}"],
        ["Tracks rejected", f"{c['tracks_after_validation'] - c['selected_tracks']:,}"],
        ["Genesis years (read)", f"{c['years_read'][0]}–{c['years_read'][1]}"],
        ["Genesis years (selected)", f"{c['years_selected'][0]}–{c['years_selected'][1]}"],
        ["Time range of all points", f"{c['time_range_points'][0]} – {c['time_range_points'][1]} UTC"],
        ["Points per track read (min / median / max)",
         " / ".join(f"{c['points_per_track_read'][k]:.0f}" for k in ("min", "50%", "max"))],
        ["Time step inside tracks (h: count)", ", ".join(f"{k}: {v:,}" for k, v in c["time_step_hours"].items())],
        ["Latitude range read", f"{c['lat_range_read'][0]:.2f} to {c['lat_range_read'][1]:.2f}"],
        ["Source longitude range read (0..360)", f"{c['lon_source_range_read'][0]:.2f} to {c['lon_source_range_read'][1]:.2f}"],
        ["T42 vorticity range read (source units)", f"{c['vor42_range_read'][0]:.3f} to {c['vor42_range_read'][1]:.3f} "
                                                    f"({c['vor42_negative_points_read']} negative values)"],
    ] + ([
        ["Month-wrap repair: tracks / points read", f"{c['month_wrap_repair']['tracks_read']:,} / "
                                                     f"{c['month_wrap_repair']['points_read']:,}"],
        ["Month-wrap repair: tracks / points selected", f"{c['month_wrap_repair']['tracks_selected']:,} / "
                                                         f"{c['month_wrap_repair']['points_selected']:,}"],
        *([["Per-file time-offset correction: files / tracks / points read",
            f"{c['time_offset_correction']['files']} / {c['time_offset_correction']['tracks_read']:,} / "
            f"{c['time_offset_correction']['points_read']:,}"],
           ["Per-file time-offset correction: tracks / points selected",
            f"{c['time_offset_correction']['tracks_selected']:,} / {c['time_offset_correction']['points_selected']:,}"]]
          if "time_offset_correction" in c else []),
        ["Added fields read (min to max; inferred meaning)",
         "; ".join(f"`{k}` {v['min']:g} to {v['max']:g}" for k, v in c["extra_fields_read"].items())],
        ["Points with MSLP-minimum position = −999", f"{c['mslp_position_missing_points_read']:,}"],
    ] if "month_wrap_repair" in c else [])))
    L.append("\n### Genesis region of the selected tracks\n")
    L.append("Boxes copied from the code that built the old monitor catalogue "
             "(`config/genesis_regions.yaml`; see section 5 for the check that they reproduce the old labels). "
             "`none` = genesis point in no box.\n")
    L.append(table(["Region", "Tracks"], [[k, f"{v:,}"] for k, v in regions.items()]))
    edge = c["genesis_region_boundary_cases"]
    L.append(f"\nGenesis points on a shared box edge (label left null): {len(edge)}"
             + (f" — {', '.join(map(str, edge))}" if edge else "") + ".\n")
    L.append("\n### Per year (genesis year)\n")
    L.append(table(["Year", "Read", "Selected", "Continent only", "South Atlantic only", "Both"],
                   [[y, *(f"{v:,}" for v in r)] for y, r in per_year.iterrows()]
                   + [["**Total**", *(f"**{v:,}**" for v in per_year.sum())]]))
    L.append("\n### Per month (genesis month, selected tracks)\n")
    L.append(table(["Month", *MONTHS], [["Tracks", *(f"{per_month.get(m, 0):,}" for m in range(1, 13))]]))

    L.append("\n## 2. Tracks dropped for data problems\n")
    rr = log["read_report"]
    if rr["tracks_dropped"]:
        L.append(table(["track_id", "Reason"], [[k, v] for k, v in rr["tracks_dropped"].items()]))
    else:
        L.append("**None.** Checked: missing values, longitude outside 0..360, latitude outside −90..90, "
                 "duplicated timestamps within a track, identifier present in more than one file"
                 + (", time step not exactly 1 h in file order after the month-wrap repair." if fmt == "update" else "."))
    if fmt == "update":
        mw = c["month_wrap_repair"]
        L.append("\n### Month-wrap repair of the dates (updated database only)\n")
        L.append("In every file of the updated database the date written equals *file month start + (frame − 1) h*, "
                 "where `frame` is the second column (checked by the reader for every point; it stops with an error "
                 "otherwise). In some files the frame of a track that continues into the next month restarts at 1 "
                 "after the last hour of the month, so the date written jumps back to the first hours of the **same** "
                 "month while the position continues smoothly (e.g. track 19790098: frame 672 at 1979-02-28 23 UTC, "
                 "then frame 1 written as 1979-02-01 00 UTC). Read in file order, each restart means one month later: "
                 "`time` = file month start + *k* months + (frame − 1) h, *k* = restarts so far in the track. "
                 "The date as written is kept in `time_source`; `time_repaired` marks the changed points, "
                 "`has_repaired_time` the tracks. After the repair every step is exactly 1 h. "
                 f"Affected: {mw['tracks_read']:,} tracks ({mw['points_read']:,} points) read, "
                 f"{mw['tracks_selected']:,} tracks selected. Section 6 checks the repaired dates against V4. "
                 "**This repair is the catalogue's reading of an undocumented defect; it must be confirmed with the "
                 "author** (to remove it, filter `has_repaired_time`).\n")
        oc = c.get("time_offset_correction")
        L.append("\n### Per-file time-offset correction of the dates (updated database only)\n")
        if oc and oc["files"]:
            L.append("In some files of the updated database every track has exactly the positions and T42 vorticity "
                     "of a V4 track, but all its dates are earlier than V4's by one constant number of hours for the "
                     "whole file. **Decision of D. Couto de Souza, 2026-12-16:** correct those dates by the offset "
                     "measured against V4 (C. B. Gramcianinov informed; revisited if she brings new information). "
                     "`scripts/measure_time_offsets.py` lists a file in "
                     f"`{Path(oc['offsets_file']).name}` only if 100 % of its tracks equal a V4 track "
                     "(unique partner) shifted by the same offset; files with mixed offsets or partial matches are "
                     "not corrected. The reader adds the offset **after** the month-wrap repair; `time_source` keeps "
                     "the date as written, `time_shifted` and `time_offset_hours` mark the points, "
                     "`has_shifted_time` the tracks. "
                     f"Applied: {oc['files']} files, {oc['tracks_read']:,} tracks ({oc['points_read']:,} points) "
                     f"read, {oc['tracks_selected']:,} tracks selected. Offset (h: tracks read): "
                     + ", ".join(f"+{k}: {v:,}" for k, v in oc["offset_hours_tracks_read"].items())
                     + ". Section 6 lists the files and checks every corrected track against V4. To undo, remove "
                     "the offsets file (or rebuild with `--time-offsets none`), or filter `has_shifted_time`.\n")
        else:
            L.append("Not applied in this build (`--time-offsets none` or no file listed).\n")
    L.append("\nReader notes: " + ("; ".join(rr["notes"]) if rr["notes"] else "none") + ".\n")

    L.append("\n## 3. Samples compared point by point with the original files\n")
    L.append(f"Random sample (numpy `default_rng({SEED})`) of {N_SELECTED} selected and {N_REJECTED} "
             "rejected tracks. Each source line is re-parsed with `str.split(',')` and `float()` "
             "(independent of the reader) and compared for equality with the catalogue row: "
             "identifier, time, latitude, T42 vorticity and source longitude must be equal, and "
             "`lon` must equal `lon_source − 360` when `lon_source ≥ 180` (else `lon_source`) — the "
             "only documented change. Rejected tracks are compared with the reader's output.\n")
    L.append(table(["Track", "Status", "Source file", "Source lines", "Points", "Identical"],
                   [[s["track_id"], st, f"`{s['file']}`", s["lines"] + ("" if s["contiguous"] else " (not contiguous)"),
                     s["n_points"], "yes" if s["identical"] else "**NO**"] for st, s in samples]))
    L.append("\nFirst and last point of each sample (source line → catalogue row):\n")
    L.append("```text")
    for st, s in samples:
        L.append(f"[{st}] {s['track_id']}  {s['file']}")
        L.append(f"  source : {s['first_raw']}")
        L.append(f"  table  : {fmt_point(s['first_cat'])}")
        L.append(f"  source : {s['last_raw']}")
        L.append(f"  table  : {fmt_point(s['last_cat'])}")
    L.append("```")

    L.append("\n## 4. Map\n")
    L.append(f"![Genesis points of the selected tracks](figures/genesis_map.png)\n\n"
             f"`docs/figures/genesis_map.png` ({fig_kb:.0f} KB): genesis points coloured by criterion; the black "
             "line is the South Atlantic mask of the selection rule, evaluated on a 0.1° grid.\n")

    m = match
    L.append("\n## 5. Match with the old monitor catalogue\n")
    L.append(f"Old catalogue: `{m['old_file']}` (read-only Swell safety copy; sha256 "
             f"`{m['old_file_sha256'][:16]}…`), {m['old_points']:,} points, {m['old_tracks']:,} tracks, "
             f"years {m['old_years'][0]}–{m['old_years'][1]}.\n")
    tols = m["tolerance_deg_by_precision"]
    L.append("**Rule:** an old `track_id` is linked to a new one only if both tracks have exactly the same "
             "set of timestamps and, at every timestamp, |Δlon| and |Δlat| ≤ tol = 0.5·10⁻ᵈ + 10⁻⁹ degrees, "
             "where *d* is the precision at which the old file stores that track. Precision is measured "
             "from the file, not assumed: the old table was written with the shortest representation of "
             "each float, so trailing zeros are dropped (`-42.1236` is `-42.12360`) and values computed as "
             "`lon − 360` from 6-decimal numbers carry binary artefacts (`-65.98846400000002`). So *d* = "
             "the largest number of decimals written in the track's longitudes and latitudes, with anything "
             "beyond 6 (the precision of the Gramcianinov files) counted as 6. In words: the old value must "
             "equal the new one rounded to the precision the old file kept; 10⁻⁹ only absorbs binary "
             "floating point. Candidates are searched among **all** ERA5 ExSAt tracks (not only the selected "
             "ones), so ambiguity would be detected. Identifiers are compared, never rewritten.\n")
    L.append(table(["Decimals written per value (lon/lat, max of the two)", *m["old_decimals_written_per_value"].keys()],
                   [["Points", *(f"{v:,}" for v in m["old_decimals_written_per_value"].values())]]))
    L.append("")
    L.append(table(["Track precision d", "Old tracks", "Of which matched", "Tolerance (°)"],
                   [[d, f"{n:,}", f"{m['old_track_precision_decimals_matched'].get(d, 0):,}", f"{tols[d]:.3g}"]
                    for d, n in m["old_track_precision_decimals"].items()]))
    L.append("")
    L.append(table(["Result", "Tracks"], [
        ["Old tracks", f"{m['old_tracks']:,}"],
        ["**Matched 1:1**", f"**{m['matched_1to1']:,}**"],
        ["  of which with the same identifier in both catalogues", f"{m['matched_same_id']:,}"],
        ["  of which the new track is in the catalogue (selected)", f"{m['matched_new_selected']:,}"],
        ["  of which the genesis region label is the same", f"{m['matched_region_equal']:,}"],
        ["Unmatched (stay unmatched)", f"{m['unmatched']:,}"],
        ["Ambiguous (not resolved)", f"{m['ambiguous']:,}"],
    ]))
    if m["unmatched_reasons"]:
        L.append("\nWhy unmatched (diagnostic only, never used to link; for each unmatched old track, every "
                 "new track is scored by how many of the old points it reproduces within the tolerance):\n")
        L.append(table(["Reason", "Tracks"], [[k, v] for k, v in m["unmatched_reasons"].items()]))
        ln, lm = m["unmatched_no_point_track_length"], m["matched_track_length"]
        nn = m["unmatched_no_point_nearest_new_point_deg"]
        L.append(f"\nOld tracks with no point in the new database (within the tolerance): points per track min "
                 f"{ln['0.0']:.0f}, median {ln['0.5']:.0f}, max {ln['1.0']:.0f} (matched tracks: min {lm['0.0']:.0f}, "
                 f"median {lm['0.5']:.0f}, max {lm['1.0']:.0f}). At the same timestamps the nearest point of any new "
                 f"track is {nn['0.0']:.3f}° away at least (10th percentile {nn['0.1']:.1f}°, median {nn['0.5']:.1f}°)"
                 + (": they are cyclones absent from the new database, not slightly different versions of its tracks.\n"
                    if nn["0.0"] >= 1.0 else
                    ". Some are therefore close to new tracks at the same times without reproducing them; for the "
                    "updated database, section 6 shows that many are the same tracks at shifted times.\n"))
    if m["old_tracks_per_genesis_year_unmatched"]:
        L.append("\nUnmatched old tracks per genesis year: "
                 + ", ".join(f"{k}: {v}" for k, v in m["old_tracks_per_genesis_year_unmatched"].items()) + ".\n")
    if m["max_abs_dpos_quantiles_deg"]:
        L.append("\nLargest position difference per matched pair, max(|Δlon|, |Δlat|) over the track (degrees):\n")
        L.append(table(["Quantile", *m["max_abs_dpos_quantiles_deg"].keys()],
                       [["max \\|Δpos\\|", *(f"{v:.7f}" for v in m["max_abs_dpos_quantiles_deg"].values())]]))
        L.append("\nHistogram (in units of 1e-6°): "
                 + ", ".join(f"{k}: {v:,}" for k, v in m["max_abs_dpos_histogram_deg"].items()) + ".\n")
        L.append("\nLargest |Δvor42| per matched pair (not part of the rule, for information): "
                 + ", ".join(f"q{k}: {v:.7f}" for k, v in m["max_abs_dvor42_quantiles"].items()) + ".\n")
    rg = m["region_definition_reproduces_old_labels"]
    L.append(f"\n**Genesis-region check:** applying `config/genesis_regions.yaml` to the first point of each "
             f"old track reproduces the old `region` label for {rg['agree']:,} of {m['old_tracks']:,} old tracks "
             f"({rg['disagree']} differ" + (f": {', '.join(map(str, rg['disagree_ids']))}" if rg["disagree"] else "")
             + "). Old label counts: " + ", ".join(f"{k} {v:,}" for k, v in m["old_region_counts"].items()) + ".\n")
    mp = pairs[pairs["status"] == "matched"]
    same_year = int((mp["old_track_id"] // 10000 == mp["new_track_id"] // 10000).sum())
    L.append(f"\n**Identifiers:** the two catalogues number tracks differently. Of the {len(mp):,} matched pairs, "
             f"{m['matched_same_id']:,} have the same identifier and {same_year:,} the same year prefix "
             "(`YYYY`); the running number differs. Old and new identifiers must therefore never be compared "
             "directly: `old_to_new_ids.csv` is the only link.\n")
    L.append(f"\nFull table: `data/processed/old_to_new_ids.csv` on Swell ({len(pairs):,} rows).\n")
    v4_pairs_path = proc / "v4" / "old_to_new_ids.csv"
    if fmt == "update" and v4_pairs_path.exists():
        v4p = pd.read_csv(v4_pairs_path)[["old_track_id", "status"]]
        xt = v4p.merge(pairs[["old_track_id", "status"]], on="old_track_id", suffixes=("_v4", "_update"))
        ct = pd.crosstab(xt["status_v4"], xt["status_update"])
        L.append("\n**Old tracks against both versions** (same rule; V4 matching from `data/processed/v4/`):\n")
        L.append(table(["Matched to V4 ↓ / to the update →", *ct.columns],
                       [[i, *(f"{v:,}" for v in r)] for i, r in ct.iterrows()]))
        lost = xt[(xt["status_v4"] == "matched") & (xt["status_update"] != "matched")]
        gained = xt[(xt["status_v4"] != "matched") & (xt["status_update"] == "matched")]
        fy = lambda d: ", ".join(f"{k}: {v}" for k, v in (d["old_track_id"] // 10000).value_counts().sort_index().items())
        L.append(f"\nMatched to V4 but not to the update, per old-identifier year: {fy(lost) or 'none'}.\n")
        L.append(f"\nMatched to the update but not to V4, per old-identifier year: {fy(gained) or 'none'}.\n")

    if cmp:
        L += comparison_section(cmp)

    Path(args.report).write_text("\n".join(L) + "\n")
    print(f"wrote {args.report} and {fig_path} ({fig_kb:.0f} KB)")
    print("samples identical:", all(s["identical"] for _, s in samples))
    return 0


if __name__ == "__main__":
    sys.exit(main())
