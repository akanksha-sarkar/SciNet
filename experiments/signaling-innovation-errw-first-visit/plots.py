"""Figure for first_visit.json: per-walk literature-order rho for every variant, next to the
strength ordering of the same found concepts."""
from __future__ import annotations

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, NEUTRAL = "#2a78d6", "#eb6834", "#8a8984"
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "font.size": 9,
    "axes.titlesize": 10, "axes.titleweight": "bold", "legend.frameon": False,
})

EXP_LABEL = {"base": "Base (unit weights)", "weighted": "Weighted undirected", "directed": "Directed multigraph"}


def label(r) -> str:
    v = r["variant"].replace("cooccurrence", "co-occurrence").replace("kg", "claim graph")
    v = v.replace("recent/W=", "recent-visit teleport, W = ")
    return f"{v}, δw = {r['dw']:.2g}" if r["dw"] > 0 else f"{v}, δw = 0"


def main():
    d = json.load(open(os.path.join(HERE, "results", "first_visit.json")))
    rows = d["rows"]
    y, ys, labels, heads = 0.0, [], [], []
    for i, r in enumerate(rows):
        if i == 0 or r["exp"] != rows[i - 1]["exp"]:
            y -= 0.9
            heads.append((y + 0.55, EXP_LABEL[r["exp"]]))
        ys.append(y)
        labels.append(label(r))
        y -= 1
    ys = np.array(ys)
    fig, ax = plt.subplots(figsize=(10, 8.2))
    ax.errorbar([r["rho_strength_same_set"] for r in rows], ys - 0.15, xerr=[r["rho_strength_sd"] for r in rows],
                fmt="s", mfc="none", mec=ORANGE, color=ORANGE, ms=5, capsize=2, lw=1,
                label="strength order of the same concepts (no walk)")
    ax.errorbar([r["rho"] for r in rows], ys + 0.15, xerr=[r["rho_sd"] for r in rows],
                fmt="o", color=BLUE, ms=5, capsize=2, lw=1.2, label="walk's first-visit order")
    for yi, r in zip(ys, rows):
        ax.text(0.86, yi, f"{r['found_mean']:,.0f}", va="center", ha="right", fontsize=7.5, color=INK2)
    ax.text(0.86, ys[0] + 0.45, "concepts found", va="bottom", ha="right", fontsize=7.5, color=INK2)
    for hy, h in heads:
        ax.text(-0.24, hy, h, fontsize=8.5, fontweight="bold", color=INK, va="center")
    ax.axvline(0, color=INK, lw=1, ls=":")
    ax.set_yticks(ys, labels)
    ax.set_xlim(-0.25, 0.88)
    ax.set_ylim(ys[-1] - 0.8, 0.2)
    ax.set_xlabel("Spearman ρ with the literature's first-appearance order, over the concepts each walk found "
                  "(mean ± sd over walks)", fontsize=8)
    ax.set_title(f"Order of first visits vs order of first appearance in the literature "
                 f"(walks of T = {d['tokens']:,} tokens, the literature's length; {d['walks']} per variant)", pad=14)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=2, fontsize=8)
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    fig.savefig(os.path.join(HERE, "figures", "first_visit.png"), dpi=160, bbox_inches="tight")
    print("wrote first_visit.png")


if __name__ == "__main__":
    main()
