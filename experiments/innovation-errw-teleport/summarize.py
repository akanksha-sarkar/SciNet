"""Cross-domain summary of the teleport experiment: results/summary.md and figures.

fig1_beta.png   early-window beta vs teleport probability p at dw = 0, per domain, both
                walks, T-token (solid) and 2T-token (dashed) walks, with the literature's beta
fig2_order.png  discovery order (walks of T tokens, the literature's length) vs p at dw = 0:
                walk rho and strength rho on the
                same concepts, for the larger domains
"""
import json
import os

import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DOMAINS = ["signaling", "arxivdigestables", "llm-post-training", "immunology", "moire-materials",
           "scientific-computing", "superconductivity", "surfactants", "gwas-drug-targets",
           "collective-dynamics", "gene-regulatory-networks"]
LARGE = DOMAINS[:5]
BLUE, ORANGE, NEUTRAL, INK, INK2, GRID, SURFACE = ("#2a78d6", "#eb6834", "#8a8984", "#0b0b0b", "#52514e",
                                                   "#e4e3df", "#fcfcfb")
COL = {"cooccurrence": BLUE, "claim": ORANGE}
NAME = {"cooccurrence": "co-occurrence ERRW", "claim": "weighted claim-graph ERRW"}
SHORT = {"cooccurrence": "co-occurrence", "claim": "claim graph"}
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE})


def load(d, n):
    p = os.path.join(HERE, "results", d, n + ".json")
    return json.load(open(p)) if os.path.exists(p) else None


def fmt(x, nd=3):
    return "–" if x is None else f"{x:.{nd}g}"


def table(rows):
    L = ["# ERRW with uniform teleportation: summary", "",
         "Early-window β at δw = 0 for selected teleport probabilities p, the p* at which β",
         "matches the literature (δw = 0), and δw* at p = 0.01. Graph: N concepts (all), LCC = largest component.", ""]
    for sub in ("cooccurrence", "claim"):
        L += [f"## {NAME[sub]}", "",
              "| domain | N / LCC | lit β | β p=0 | β p=0.01 | β p=0.1 | β p=0.3 | β p=1 | p* (δw=0) | δw* at p=0 | δw* at p=0.01 | found in T tokens p=0 → 0.1 | outside LCC at p=0.1 |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for d, sw, fit in rows:
            g = sw["graphs"][sub]
            r = {(x["p"], x["dw"]): x for x in sw["rows"] if x["substrate"] == sub}
            b = lambda p: r[(p, 0.0)]["early"]["beta"]
            ds = lambda p: fit["dw_star"][f"{sub}/p={p:g}"]
            dfmt = lambda v: ("< 0.01" if v["below_grid"] else fmt(v["dw"])) if v["dw"] is not None else "none"
            L.append(f"| {d} | {g['N']} / {g['lcc']} | {fit['target']['early']:.3f} | {b(0.0):.3f} | {b(0.01):.3f} | "
                     f"{b(0.1):.3f} | {b(0.3):.3f} | {b(1.0):.3f} | {fmt(fit['p_star_dw0'][sub])} | "
                     f"{dfmt(ds(0.0))} | {dfmt(ds(0.01))} | {r[(0.0, 0.0)]['found']:.0f} → {r[(0.1, 0.0)]['found']:.0f} | "
                     f"{r[(0.1, 0.0)]['found_outside_lcc']:.0f} |")
        L.append("")
    L += ["## Heaps fit: walks of T vs 2T tokens", "",
          "2T walks are fitted on windows scaled by 2 ([20, 2 early_t] and [20, 2T]), i.e. two walk steps",
          "per literature token; the literature keeps [10, early_t]. Cells: T → 2T.", "",
          "| domain | walk | lit β | β p=0 | β p=0.1 | β p=1 | p* (δw=0) | δw* at p=0 |", "|---|---|---|---|---|---|---|---|"]
    for d, sw, fit in rows:
        sw2, fit2 = load(d, "sweep_2T"), load(d, "fit_2T")
        if not (sw2 and fit2):
            continue
        for sub in ("cooccurrence", "claim"):
            r1 = {(x["p"], x["dw"]): x for x in sw["rows"] if x["substrate"] == sub}
            r2 = {(x["p"], x["dw"]): x for x in sw2["rows"] if x["substrate"] == sub}
            b_ = lambda p: f"{r1[(p, 0.0)]['early']['beta']:.3f} → {r2[(p, 0.0)]['early']['beta']:.3f}"
            def dw_(f):
                v = f["dw_star"][f"{sub}/p=0"]
                return "none" if v["dw"] is None else ("< 0.01" if v["below_grid"] else f"{v['dw']:.3g}")
            L.append(f"| {d} | {sub} | {fit['target']['early']:.3f} | {b_(0.0)} | {b_(0.1)} | {b_(1.0)} | "
                     f"{fmt(fit['p_star_dw0'][sub])} → {fmt(fit2['p_star_dw0'][sub])} | {dw_(fit)} → {dw_(fit2)} |")
    L.append("")
    L += ["## Discovery order (walks of T tokens, δw = 0): walk ρ / strength ρ on the same concepts (concepts found)", "",
          "| domain | walk | p=0 | p=0.01 | p=0.1 | p=0.3 | p=1 |", "|---|---|---|---|---|---|---|"]
    for d, _, _ in rows:
        o = load(d, "order")
        if o is None:
            continue
        for sub in ("cooccurrence", "claim"):
            r = {x["p"]: x for x in o["rows"] if x["substrate"] == sub and x["dw"] == 0.0}
            L.append(f"| {d} | {sub} | " + " | ".join(
                f"{r[p]['rho']:+.2f} / {r[p]['rho_strength_same_set']:+.2f} ({r[p]['found_mean']:.0f})"
                for p in (0.0, 0.01, 0.1, 0.3, 1.0)) + " |")
    L += ["", "## Walk length: T tokens vs 2T tokens (δw = 0)", "",
          "Each cell: concepts found, walk ρ / strength ρ on the same concepts.", ""]
    for p in (0.0, 0.1):
        L += [f"### p = {p:g}", "",
              "| domain | T | walk | T tokens | 2T tokens |", "|---|---|---|---|---|"]
        for d, sw, _ in rows:
            runs = [load(d, n) for n in ("order", "order_2T")]
            if not all(runs):
                continue
            for sub in ("cooccurrence", "claim"):
                cells = []
                for r in runs:
                    x = next(x for x in r["rows"] if x["substrate"] == sub and x["dw"] == 0.0 and x["p"] == p)
                    cells.append(f"{x['found_mean']:.0f}, {x['rho']:+.2f} / {x['rho_strength_same_set']:+.2f}")
                L.append(f"| {d} | {sw['T']} | {sub} | " + " | ".join(cells) + " |")
        L.append("")
    return "\n".join(L) + "\n"


def fig1(rows):
    fig, axes = plt.subplots(3, 4, figsize=(10, 7.2), sharex=True, sharey=True)
    for ax, (d, sw, fit) in zip(axes.flat, rows):
        P = sorted({x["p"] for x in sw["rows"]})
        xs = np.arange(len(P))
        for sub in ("cooccurrence", "claim"):
            r = {(x["p"], x["dw"]): x for x in sw["rows"] if x["substrate"] == sub}
            ax.plot(xs, [r[(p, 0.0)]["early"]["beta"] for p in P], "-o", color=COL[sub], ms=3, lw=1.4,
                    label=f"{SHORT[sub]}, T tokens")
            sw2 = load(d, "sweep_2T")
            if sw2:
                r2 = {(x["p"], x["dw"]): x for x in sw2["rows"] if x["substrate"] == sub}
                ax.plot(xs, [r2[(p, 0.0)]["early"]["beta"] for p in P], "--", color=COL[sub], lw=1.1,
                        label=f"{SHORT[sub]}, 2T tokens")
        ax.axhline(fit["target"]["early"], color=INK, lw=1, ls=(0, (3, 2)), label="literature")
        ax.set_title(d, fontsize=8.5, color=INK, loc="left")
        ax.grid(color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.set_xticks(xs, [f"{p:g}" for p in P], rotation=60)
    axes.flat[-1].axis("off")
    h, lab = axes.flat[0].get_legend_handles_labels()
    axes.flat[-1].legend(h, lab, loc="center", frameon=False, fontsize=7.5)
    for ax in axes[:, 0]:
        ax.set_ylabel("early-window β (δw = 0)")
    for ax in axes[-1, :]:
        ax.set_xlabel("teleport probability p")
    axes[1, 3].set_xlabel("teleport probability p")
    axes[1, 3].xaxis.set_tick_params(labelbottom=True)
    fig.suptitle("Heaps exponent vs teleport probability (p = 1 is uniform random sampling; 2T walks fitted at 2 steps per literature token)",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figures", "fig1_beta.png"), dpi=200)


def fig2():
    fig, axes = plt.subplots(2, len(LARGE), figsize=(11, 5), sharex=True, sharey=True)
    for j, d in enumerate(LARGE):
        o = load(d, "order")
        for i, sub in enumerate(("cooccurrence", "claim")):
            ax = axes[i, j]
            r = sorted((x for x in o["rows"] if x["substrate"] == sub and x["dw"] == 0.0
                        and x["p"] in (0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 0.5, 1.0)), key=lambda x: x["p"])
            xs = np.arange(len(r))
            ax.plot(xs, [x["rho_strength_same_set"] for x in r], "-o", color=NEUTRAL, ms=3, mfc=SURFACE,
                    label="strength order, same concepts")
            ax.plot(xs, [x["rho"] for x in r], "-o", color=COL[sub], ms=3, label="walk")
            ax.axhline(0, color=INK2, lw=0.7)
            ax.set_xticks(xs, [f"{x['p']:g}" for x in r], rotation=60)
            ax.grid(color=GRID, lw=0.6)
            ax.set_axisbelow(True)
            if i == 0:
                ax.set_title(d, fontsize=8.5, color=INK, loc="left")
            if j == 0:
                ax.set_ylabel(f"{NAME[sub]}\nSpearman ρ with literature")
            if i == 1:
                ax.set_xlabel("teleport probability p")
    h = [plt.Line2D([], [], color=BLUE, marker="o", ms=3), plt.Line2D([], [], color=ORANGE, marker="o", ms=3),
         plt.Line2D([], [], color=NEUTRAL, marker="o", ms=3, mfc=SURFACE)]
    fig.legend(h, ["co-occurrence walk", "weighted claim-graph walk", "strength (degree) order of the same concepts"],
               loc="lower center", ncol=3, frameon=False, fontsize=8)
    fig.suptitle("Discovery order, walks as long as the literature (T tokens), δw = 0", x=0.01, ha="left",
                 fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(os.path.join(HERE, "figures", "fig2_order.png"), dpi=200)


def main():
    rows = [(d, load(d, "sweep"), load(d, "fit")) for d in DOMAINS]
    rows = [r for r in rows if r[1] and r[2]]
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    md = table(rows)
    open(os.path.join(HERE, "results", "summary.md"), "w").write(md)
    print(md)
    fig1(rows)
    if all(load(d, "order") for d in LARGE):
        fig2()


if __name__ == "__main__":
    main()
