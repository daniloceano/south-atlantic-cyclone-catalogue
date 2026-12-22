#!/usr/bin/env python3
"""Published class and CPS label of the 19 notable cyclones, side by side (labels in Portuguese).

Input: cps_notable_times.csv of notable_cases.py. Usage: figure_notable_cases.py IN.csv --site DIR --out FIG.png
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

COLOUR = {"extratropical": "#2a5fb4", "subtropical": "#1b9e77", "tropical": "#c0392b"}
LETTER = {"extratropical": "E", "subtropical": "S", "tropical": "T", "unclassified": "–"}
PUBLISHED = {"EX": "extratropical", "HY": "hybrid", "SD": "subtropical", "SS": "subtropical",
             "TD": "tropical", "TS": "tropical", "H1": "tropical", "H2": "tropical", "UN": "unclassified"}
INK, MUTED = "#22262b", "#6b7078"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("csv", type=Path)
    ap.add_argument("--site", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args()
    d = pd.read_csv(a.csv, parse_dates=["time"])
    names = {c["id"]: f"{c['name']} ({c['year']})" for c in json.loads((a.site / "data/notable/cases.json").read_text())}

    fig, ax = plt.subplots(figsize=(13, 12.5))
    for k, (case, g) in enumerate(d.groupby("case", sort=False)):
        h = (g.time - g.time.iloc[0]).dt.total_seconds() / 3600
        step = h.diff().min()
        for row, (labels, y) in enumerate(((g.published.map(PUBLISHED), k), (g.cls_pub, k + 0.4))):
            for x, v in zip(h, labels):
                missing = not isinstance(v, str)
                face = "white" if missing else COLOUR.get(v, "#a8ddcb" if v == "hybrid" else "#d9dbde")
                ax.add_patch(Rectangle((x + 0.4, y), step - 0.8, 0.37, fc=face, ec="#b9bdc3" if missing else "none", lw=0.7))
                text = "" if missing else LETTER.get(v, "H")
                ax.text(x + step / 2, y + 0.195, text, ha="center", va="center", fontsize=8,
                        color="white" if v in COLOUR else INK)
        ax.text(-3, k + 0.39, names[case], ha="right", va="center", fontsize=11, color=INK)
    ax.set(xlim=(0, 224), ylim=(k + 1, -0.25), yticks=[])
    ax.set_xticks(range(0, 217, 24), [f"{x // 24}" for x in range(0, 217, 24)])
    ax.set_xlabel("dias desde a primeira posição publicada", color=MUTED)
    ax.tick_params(colors=MUTED, length=0)
    ax.grid(axis="x", color="#eceef0", zorder=0)
    ax.set_axisbelow(True)
    for s in ax.spines.values():
        s.set_visible(False)
    handles = [Patch(fc=COLOUR[k], label=f"{LETTER[k]}  {n}") for k, n in
               (("extratropical", "extratropical"), ("subtropical", "subtropical"), ("tropical", "tropical"))]
    handles += [Patch(fc="#a8ddcb", label="H  híbrido (só na fonte do Catarina)"), Patch(fc="#d9dbde", label="–  sem classe"),
                Patch(fc="white", ec="#b9bdc3", label="B não calculado (1ª posição ou sem deslocamento)")]
    ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=10.5, bbox_to_anchor=(1.0, 0.12))
    fig.text(0.02, 0.975, "Classificação publicada e CPS calculado nos 19 casos notórios", fontsize=16, weight="bold", color=INK)
    fig.text(0.02, 0.952, "Em cada ciclone: faixa de cima = classe publicada; faixa de baixo = classe do CPS (ERA5 0,25°, 500 km, posição publicada). "
             "Cada quadro é um horário.", fontsize=11, color=MUTED)
    fig.subplots_adjust(left=0.13, right=0.99, top=0.94, bottom=0.05)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=150)


if __name__ == "__main__":
    main()
