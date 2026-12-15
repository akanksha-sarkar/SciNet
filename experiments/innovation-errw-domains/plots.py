"""Cross-domain figures from results/summary.json (run summarize.py first).

fig1_heaps.png   literature early-window beta vs the range of beta each walk reaches over
                 its delta-w sweep
fig2_order.png   discovery order (walks of T tokens, the literature's length): walk rho vs strength rho on the same concepts
fig3_frozen.png  frozen-graph test: pooled AUC difference vs strength, 95% CI
"""

import json
import os

import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#f2a600"
NEUTRAL, INK, INK2, GRID, SURFACE = "#8a8984", "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE})

WALKS = [("base co-occurrence", "base, co-occurrence", BLUE), ("base claim", "base, claim graph", AQUA),
         ("weighted claim", "weighted claim graph", ORANGE), ("directed claim", "directed claim graph", YELLOW)]


def label(r):
    d = r["data"]
    return f"{r['domain']}\nT={d['T']:,}, claim LCC {d['claim_lcc_share']:.0%}"


def grid(ax, axis="x"):
    ax.grid(axis=axis, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def fig1(rows):
    fig, ax = plt.subplots(figsize=(7.2, 0.62 * len(rows) + 1.2))
    off = np.linspace(-0.27, 0.27, len(WALKS))
    for i, r in enumerate(rows):
        y = len(rows) - 1 - i
        for (k, name, c), o in zip(WALKS, off):
            h = r["heaps"][k]
            if h is None:
                continue
            ax.plot([h["beta_min"], h["beta_max"]], [y + o] * 2, color=c, lw=4, solid_capstyle="round",
                    label=name if i == 0 else None)
        ax.plot(r["data"]["beta_early"], y, marker="D", color=INK, ms=6, ls="none",
                label="literature" if i == 0 else None)
    ax.set_yticks(range(len(rows)), [label(r) for r in rows][::-1], fontsize=7.5)
    ax.set_xlabel("Heaps exponent β, early window")
    ax.set_title("A walk can match the literature's β only where its bar reaches the diamond",
                 loc="left", fontsize=9.5, color=INK)
    grid(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.07), ncol=3, frameon=False, fontsize=7.5,
              handlelength=1.4)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_heaps.png"), dpi=200)


def fig2(rows):
    settings = [("cooccurrence, random start", "base, co-occurrence", BLUE),
                ("weighted/earliest", "weighted claim graph", ORANGE),
                ("uniform/earliest", "directed claim graph", YELLOW)]
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 0.5 * len(rows) + 1.4), sharey=True)
    for ax, (v, name, c) in zip(axes, settings):
        for i, r in enumerate(rows):
            y = len(rows) - 1 - i
            x = next((x for x in r["first_visit"] or [] if x["variant"] == v and x["dw"] == 0.0), None)
            if x is None:
                continue
            ax.plot([x["rho_strength_same_set"], x["rho"]], [y, y], color=GRID, lw=2, zorder=1)
            ax.plot(x["rho_strength_same_set"], y, "o", mfc=SURFACE, mec=INK2, ms=6, zorder=2)
            ax.plot(x["rho"], y, "o", color=c, ms=6, zorder=3)
            ax.text(1.02, y, f"{x['found_mean']:.0f}/{x['N']}", va="center", fontsize=6.5, color=INK2,
                    transform=ax.get_yaxis_transform())
        ax.axvline(0, color=INK2, lw=0.8)
        ax.set_xlim(-0.65, 0.75)
        ax.set_title(name, fontsize=9, color=INK, loc="left")
        ax.set_xlabel("Spearman ρ with literature order")
        grid(ax)
    h = [plt.Line2D([], [], marker="o", ls="none", color=INK2, ms=6),
         plt.Line2D([], [], marker="o", ls="none", mfc=SURFACE, mec=INK2, ms=6)]
    fig.legend(h, ["walk (filled, panel colour)", "strength order of the same concepts"], loc="lower center",
               ncol=2, frameon=False, fontsize=7.5)
    axes[0].set_yticks(range(len(rows)), [label(r) for r in rows][::-1], fontsize=7.5)
    fig.suptitle("Discovery order, walks as long as the literature, δw = 0 (right margin: concepts found / graph size)",
                 x=0.01, ha="left", fontsize=9.5, color=INK)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(os.path.join(FIG, "fig2_order.png"), dpi=200)


def fig3(rows):
    rows = [r for r in rows if r["frozen"]["cutoffs"]]
    series = [("weighted_walk_dw0", "weighted walk, δw = 0", ORANGE),
              ("directed_walk_1y_uniform", "directed walk, uniform teleport", YELLOW),
              ("recent_attention", "recent attention", NEUTRAL)]
    fig, ax = plt.subplots(figsize=(7.2, 0.62 * len(rows) + 1.3))
    off = np.linspace(-0.2, 0.2, len(series))
    for i, r in enumerate(rows):
        y = len(rows) - 1 - i
        for (k, name, c), o in zip(series, off):
            s = r["frozen"].get(k)
            if not s:
                continue
            ax.plot([s["lo"], s["hi"]], [y + o] * 2, color=c, lw=1.6)
            ax.plot(s["mean"], y + o, "o", color=c, ms=5, label=name if i == 0 else None)
    ax.axvline(0, color=INK, lw=0.9)
    labs = [f"{r['domain']}\ncutoffs {', '.join(map(str, r['frozen']['cutoffs']))}; "
            f"{sum(r['frozen']['entry_points'])} entry pts" for r in rows]
    ax.set_yticks(range(len(rows)), labs[::-1], fontsize=7.5)
    ax.set_xlabel("pooled AUC − AUC of strength (95% bootstrap CI); right of 0 beats strength")
    ax.set_title("Frozen-graph test: predicting where new concepts attach", loc="left", fontsize=9.5, color=INK)
    grid(ax)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, frameon=False, fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig3_frozen.png"), dpi=200)


def main():
    rows = json.load(open(os.path.join(HERE, "results", "summary.json")))["domains"]
    os.makedirs(FIG, exist_ok=True)
    fig1(rows)
    fig2(rows)
    fig3(rows)


if __name__ == "__main__":
    main()
