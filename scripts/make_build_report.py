#!/usr/bin/env python3
"""Write ``docs/build-report.md`` and ``docs/figures/genesis_map.png`` from a build.

Reads the outputs of ``build_catalogue.py`` and ``match_old_catalogue.py`` and checks a
random sample of tracks point by point against the original text files, with a parser
independent of the reader (plain ``str.split`` and ``float``).

Usage (on Swell, after the build and the matching):
  python scripts/make_build_report.py --raw data/raw/gramcianinov_v4 --processed data/processed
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

from sacatalogue.masks import Masks  # noqa: E402
from sacatalogue.read_gramcianinov import read_gramcianinov  # noqa: E402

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


def compare(track_id: int, cat: pd.DataFrame, raw_dir: Path) -> dict:
    cat = cat.sort_values("source_line")
    path = raw_dir / cat["source_file"].iloc[0]
    lines = raw_lines(path, track_id)
    nums = [n for n, _ in lines]
    ok = len(lines) == len(cat)
    max_lon_dev = 0.0
    if ok:
        for (n, f), (_, r) in zip(lines, cat.iterrows()):
            lon_src = float(f[2])
            expected_lon = lon_src - 360.0 if lon_src >= 180.0 else lon_src
            ok &= (n == r["source_line"] and int(f[0]) == r["track_id"]
                   and pd.Timestamp(datetime.strptime(f[1], "%Y-%m-%d %H:%M:%S")) == r["time"]
                   and lon_src == r["lon_source"] and expected_lon == r["lon"]
                   and float(f[3]) == r["lat"] and float(f[4]) == r["vor42"])
            max_lon_dev = max(max_lon_dev, abs(expected_lon - r["lon"]))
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


def genesis_map(cyc: pd.DataFrame, masks: Masks, ne_land: Path, path: Path) -> None:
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
    ax.set_title("Genesis points of the selected tracks (ERA5, Gramcianinov et al. 2020 V4)\n"
                 "black line: South Atlantic mask of the selection rule", fontsize=9)
    leg = ax.legend(loc="lower left", markerscale=6, fontsize=8, title="criterion", title_fontsize=8)
    for h in leg.legend_handles:
        h.set_alpha(1)
    ax.grid(lw=0.3, color="#bbbbbb")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=110)
    plt.close(fig)


def table(header, rows) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default=str(ROOT / "data" / "raw" / "gramcianinov_v4"))
    ap.add_argument("--processed", default=str(ROOT / "data" / "processed"))
    ap.add_argument("--report", default=str(ROOT / "docs" / "build-report.md"))
    ap.add_argument("--figure", default=str(ROOT / "docs" / "figures" / "genesis_map.png"))
    args = ap.parse_args()
    proc, raw = Path(args.processed), Path(args.raw)

    log = json.loads((proc / "build_log.json").read_text())
    c = log["counts"]
    pts = pd.read_parquet(proc / "catalogue_points.parquet")
    cyc = pd.read_parquet(proc / "catalogue_cyclones.parquet")
    match = json.loads((proc / "match_summary.json").read_text())
    pairs = pd.read_csv(proc / "old_to_new_ids.csv")
    raw_dir = raw / log["inputs"]["reanalysis"] / log["inputs"]["area"]

    # Independent recount from the tables themselves.
    assert len(cyc) == c["selected_tracks"] and len(pts) == c["selected_points"]
    assert cyc["track_id"].is_unique
    assert (cyc.set_index("track_id")["n_points"] == pts.groupby("track_id").size()).all()

    # ---- samples ---------------------------------------------------------------------
    rng = np.random.default_rng(SEED)
    all_points, _ = read_gramcianinov(raw, log["inputs"]["reanalysis"], log["inputs"]["area"])
    rejected_ids = np.setdiff1d(all_points["track_id"].unique(), cyc["track_id"].to_numpy())
    sel_sample = sorted(rng.choice(cyc["track_id"].to_numpy(), N_SELECTED, replace=False).tolist())
    rej_sample = sorted(rng.choice(rejected_ids, N_REJECTED, replace=False).tolist())
    samples = [("selected", compare(t, pts[pts["track_id"] == t], raw_dir)) for t in sel_sample]
    samples += [("rejected", compare(t, all_points[all_points["track_id"] == t], raw_dir)) for t in rej_sample]

    # ---- map -------------------------------------------------------------------------
    sel_cfg = yaml.safe_load((ROOT / "config" / "selection.yaml").read_text())
    ne_dir = Path(log["arguments"]["natural_earth"])
    masks = Masks.from_config(sel_cfg, ne_dir)
    fig_path = Path(args.figure)
    genesis_map(cyc, masks, ne_dir / sel_cfg["natural_earth"]["land"], fig_path)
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
    L.append("# Build report — catalogue from Gramcianinov et al. (2020) V4, ERA5\n")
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
    ]))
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
                 "duplicated timestamps within a track, identifier present in more than one file.")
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
        L.append(f"\nOld tracks with no point in the new database are short (points: min {ln['0.0']:.0f}, "
                 f"median {ln['0.5']:.0f}, max {ln['1.0']:.0f}; matched tracks: min {lm['0.0']:.0f}, median "
                 f"{lm['0.5']:.0f}, max {lm['1.0']:.0f}), and at the same timestamps the nearest point of any new "
                 f"track is {nn['0.0']:.1f}° away at least (10th percentile {nn['0.1']:.1f}°, median "
                 f"{nn['0.5']:.1f}°): they are cyclones absent from V4, not slightly different versions of V4 "
                 "tracks. Their identifiers follow a different numbering than V4's (see below).\n")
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

    Path(args.report).write_text("\n".join(L) + "\n")
    print(f"wrote {args.report} and {fig_path} ({fig_kb:.0f} KB)")
    print("samples identical:", all(s["identical"] for _, s in samples))
    return 0


if __name__ == "__main__":
    sys.exit(main())
