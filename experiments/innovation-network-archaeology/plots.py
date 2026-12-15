"""fig1_methods.png: Spearman rho with the literature's concept order, per domain and method
(run archaeology.py for each domain first)."""

import json
import os

import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DOMAINS = ["signaling", "immunology", "moire-materials", "llm-post-training", "arxivdigestables"]
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#f2a600"
NEUTRAL, INK, INK2, GRID, SURFACE = "#8a8984", "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE})

SERIES = [  # (method key, legend, colour, marker)
    ("strength", "strength", INK, "o"),
    ("k-core, ties by strength", "k-core (peeling)", AQUA, "s"),
    ("PageRank", "PageRank", NEUTRAL, "^"),
    ("PA history sampler", "PA history sampler", YELLOW, "v"),
    ("paper seriation, earliest paper", "paper seriation, no dates", BLUE, "o"),
    ("paper seriation, earliest paper [oldest-paper orientation]", "paper seriation, oriented by oldest paper",
     ORANGE, "o"),
]


def main():
    rows = [json.load(open(os.path.join(HERE, "results", f"{d}.json"))) for d in DOMAINS]
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    off = np.linspace(-0.3, 0.3, len(SERIES))
    for i, r in enumerate(rows):
        y = len(rows) - 1 - i
        m = r["methods"]
        best = m["paper seriation, earliest paper"]["rho_best_orientation"]
        ax.plot([-best, best], [y + off[-2]] * 2, color=GRID, lw=5, solid_capstyle="butt", zorder=0,
                label="paper seriation, either orientation" if i == 0 else None)
        ceil = r["model_ceiling"]["degree"]["mean"]
        ax.plot([ceil] * 2, [y - 0.42, y + 0.42], color=INK2, lw=1, ls=(0, (2, 2)),
                label="degree on synthetic PA graph (same size)" if i == 0 else None)
        for (k, name, c, mk), o in zip(SERIES, off):
            ax.plot(m[k]["rho"], y + o, marker=mk, color=c, ms=6, ls="none", label=name if i == 0 else None)
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_yticks(range(len(rows)),
                  [f"{r['domain']}\n{r['N']:,} concepts, {r['papers']} papers" for r in rows][::-1], fontsize=8)
    ax.set_xlabel("Spearman ρ with the literature's order of first appearance (snapshot only)")
    ax.set_xlim(-0.85, 0.85)
    ax.grid(axis="x", color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    ax.set_title("Recovering concept order from the final graph", loc="left", fontsize=10, color=INK)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=7.5)
    fig.tight_layout()
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    fig.savefig(os.path.join(HERE, "figures", "fig1_methods.png"), dpi=200)


if __name__ == "__main__":
    main()
