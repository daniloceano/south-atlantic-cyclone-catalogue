#!/usr/bin/env python3
"""Published class and CPS class with running means of 3 and 5 times, 19 notable cyclones (labels in Portuguese).

Input: cps_series.csv of notable_series.py. Usage: figure_notable_series.py IN.csv --site DIR --out FIG.png
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch, Rectangle

from figure_notable_cases import COLOUR, INK, MUTED, PUBLISHED

STEP = 3.0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv", type=Path)
    ap.add_argument("--site", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.csv, parse_dates=["time"])
    names = {c["id"]: f"{c['name']} ({c['year']})" for c in json.loads((a.site / "data/notable/cases.json").read_text())}
    names["akara_track"] = "Akará, trajetória\ndo artigo"

    fig, ax = plt.subplots(figsize=(13, 14))
    cases = [c for c in names if c in set(d.case)]
    for k, case in enumerate(cases):
        g = d[d.case == case]
        h = (g.time - g.time.iloc[0]).dt.total_seconds() / 3600
        pub = g.published.map(PUBLISHED)
        for row, labels in enumerate((pub, g.cls_3, g.cls_5)):
            y = k + 0.29 * row
            for x, v in zip(h, labels):
                if not isinstance(v, str):
                    continue
                face = COLOUR.get(v, "#a8ddcb" if v == "hybrid" else "#d9dbde")
                ax.add_patch(Rectangle((x - STEP / 2 + 0.15, y), STEP - 0.3, 0.26, fc=face, ec="none"))
            ax.text(-2.5, y + 0.13, ("publ.", "3", "5")[row], ha="right", va="center", fontsize=7.5, color=MUTED)
        ax.text(-11, k + 0.42, names[case], ha="right", va="center", fontsize=11, color=INK)
    ax.set(xlim=(-2, 224), ylim=(len(cases), -0.25), yticks=[])
    ax.set_xticks(range(0, 217, 24), [f"{x // 24}" for x in range(0, 217, 24)])
    ax.set_xlabel("dias desde a primeira posição", color=MUTED)
    ax.tick_params(colors=MUTED, length=0)
    ax.grid(axis="x", color="#eceef0", zorder=0)
    ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_visible(False)
    handles = [Patch(fc=COLOUR[n], label=n) for n in ("extratropical", "subtropical", "tropical")]
    handles += [Patch(fc="#a8ddcb", label="híbrido (só na fonte do Catarina)"), Patch(fc="#d9dbde", label="sem classe")]
    ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=10.5, bbox_to_anchor=(1.0, 0.14))
    fig.text(0.02, 0.978, "CPS dos casos notórios com média móvel de 3 e de 5 horários", fontsize=16, weight="bold", color=INK)
    fig.text(0.02, 0.96, "Em cada ciclone: classe publicada (só nos horários publicados), CPS com média de 3 e CPS com média de 5 horários. "
             "Cada quadro representa 3 h.", fontsize=11, color=MUTED)
    fig.subplots_adjust(left=0.17, right=0.99, top=0.95, bottom=0.045)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=150)


if __name__ == "__main__":
    main()
