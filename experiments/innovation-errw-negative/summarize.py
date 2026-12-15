"""Cross-domain summary of the negative-reinforcement experiment.

results/summary.md   fits, discovery order, burstiness
fig1_beta.png        early-window beta vs dw (negative to positive), per domain, both walks,
                     p = 0 (solid) and p = 0.1 (dashed), with the literature's beta
"""
import json
import os

import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DOMAINS = ["signaling", "arxivdigestables", "llm-post-training", "immunology", "moire-materials",
           "scientific-computing", "superconductivity", "surfactants", "gwas-drug-targets",
           "collective-dynamics", "gene-regulatory-networks"]
BLUE, ORANGE, INK, INK2, GRID, SURFACE = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
COL = {"cooccurrence": BLUE, "claim": ORANGE}
SHORT = {"cooccurrence": "co-occurrence", "claim": "claim graph"}
plt.rcParams.update({"font.size": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE})


def load(d, n):
    p = os.path.join(HERE, "results", d, n + ".json")
    return json.load(open(p)) if os.path.exists(p) else None


def f3(x):
    return "none" if x is None else f"{x:+.3g}"


def table(domains):
    L = ["# ERRW with negative reinforcement: summary", "",
         "Early-window β. dw* is where the walk's β crosses the literature's (none: no grid value reaches it).",
         "β max is the largest β over dw ∈ [−10, 100].", ""]
    for sub in ("cooccurrence", "claim"):
        L += [f"## {SHORT[sub]} walk: Heaps fit", "",
              "| domain | lit β | β at dw=0 (p=0) | β at dw=−10 (p=0) | β max p=0 / 0.01 / 0.1 | dw* p=0 / 0.01 / 0.1 | found dw=0 → −10 (p=0) |",
              "|---|---|---|---|---|---|---|"]
        for d in domains:
            sw, fit = load(d, "sweep"), load(d, "fit")
            fs = [fit["fits"][f"{sub}/p={p:g}"] for p in (0.0, 0.01, 0.1)]
            r = {(x["p"], x["dw"]): x for x in sw["rows"] if x["substrate"] == sub}
            L.append(f"| {d} | {fit['target']:.3f} | {fs[0]['beta_dw0']:.3f} | {fs[0]['beta_most_negative']:.3f} | "
                     + " / ".join(f"{f['beta_max']:.3f}" for f in fs) + " | "
                     + " / ".join(f3(f["dw"]) for f in fs)
                     + f" | {r[(0.0, 0.0)]['found']:.0f} → {r[(0.0, -10.0)]['found']:.0f} |")
        L.append("")
    L += ["## Discovery order (walks of T tokens): walk ρ / strength ρ on the same concepts (concepts found)", "",
          "| domain | walk | p | dw = 0 | dw = −10 | dw* |", "|---|---|---|---|---|---|"]
    for d in domains:
        o = load(d, "order")
        for sub in ("cooccurrence", "claim"):
            for p in (0.0, 0.1):
                rs = [x for x in o["rows"] if x["substrate"] == sub and x["p"] == p]
                c = lambda x: f"{x['rho']:+.2f} / {x['rho_strength_same_set']:+.2f} ({x['found_mean']:.0f})"
                z = next(x for x in rs if x["dw"] == 0.0)
                m = next(x for x in rs if x["dw"] == -10.0)
                s = [x for x in rs if x["dw"] not in (0.0, -10.0)]
                L.append(f"| {d} | {sub} | {p:g} | {c(z)} | {c(m)} | "
                         + (f"dw={s[0]['dw']:+.3g}: {c(s[0])}" if s else "–") + " |")
    L += ["", "## Burstiness: median inter-event time and mean entropy (real / loc reshuffle)", "",
          "Lower entropy and shorter gaps than loc = bursty.", "",
          "| domain | sequence | median Δt real / loc | entropy real / loc |", "|---|---|---|---|"]
    for d in domains:
        c = load(d, "corr")
        for k, b in c.items():
            L.append(f"| {d} | {k}{'' if k == 'data' else f' (dw={b['dw']:+.3g})'} | "
                     f"{b['real']['interevent_median']:.0f} / {b['loc']['interevent_median']:.0f} | "
                     f"{b['real']['entropy_mean']:.3f} / {b['loc']['entropy_mean']:.3f} |")
    return "\n".join(L) + "\n"


def fig1(domains):
    fig, axes = plt.subplots(3, 4, figsize=(10, 7.2), sharex=True, sharey=True)
    for ax, d in zip(axes.flat, domains):
        sw, fit = load(d, "sweep"), load(d, "fit")
        for sub in ("cooccurrence", "claim"):
            for p, ls in ((0.0, "-"), (0.1, "--")):
                r = sorted((x for x in sw["rows"] if x["substrate"] == sub and x["p"] == p), key=lambda x: x["dw"])
                ax.plot([x["dw"] for x in r], [x["early"]["beta"] for x in r], ls, color=COL[sub],
                        marker="o" if p == 0 else None, ms=2.5, lw=1.3 if p == 0 else 1.0,
                        label=f"{SHORT[sub]}, p = {p:g}")
        ax.axhline(fit["target"], color=INK, lw=1, ls=(0, (3, 2)), label="literature")
        ax.axvline(0, color=INK2, lw=0.6)
        ax.set_xscale("symlog", linthresh=0.01)
        ax.set_xticks([-10, -1, -0.1, 0, 0.1, 1, 10, 100], ["−10", "−1", "−0.1", "0", "0.1", "1", "10", "100"])
        ax.tick_params(axis="x", rotation=60)
        ax.set_title(d, fontsize=8.5, color=INK, loc="left")
        ax.grid(color=GRID, lw=0.6)
        ax.set_axisbelow(True)
    axes.flat[-1].axis("off")
    h, lab = axes.flat[0].get_legend_handles_labels()
    axes.flat[-1].legend(h, lab, loc="center", frameon=False, fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel("early-window β")
    for ax in list(axes[-1, :3]) + [axes[1, 3]]:
        ax.set_xlabel("reinforcement δw")
    axes[1, 3].xaxis.set_tick_params(labelbottom=True)
    fig.suptitle("Heaps exponent vs reinforcement δw (δw < 0 weakens used edges; weights floored at 0.001)",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "figures", "fig1_beta.png"), dpi=200)


def main():
    domains = [d for d in DOMAINS if all(load(d, n) for n in ("sweep", "fit", "order", "corr"))]
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    md = table(domains)
    open(os.path.join(HERE, "results", "summary.md"), "w").write(md)
    print(md)
    fig1(domains)


if __name__ == "__main__":
    main()
