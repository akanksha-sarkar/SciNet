"""Render figures/*.png from results/*.json (run after run.py).

  fig_beta_dw.png  beta vs dw for the four walk variants vs the empirical beta
  fig3_heaps.png   S(t) at dw = 0 for the four variants vs the literature, and their ratio
  fig4_corr.png    f(dt), repeated windows, H(n) vs glob/loc nulls: literature vs the
                   primary variant at dw = 0 (its best fit; no dw > 0 reaches the target)
  fig5_order.png   walk discovery order vs the literature's order, with graph-only baselines
  fig6_frozen.png  frozen-graph test (frozen.py): where new concepts attach, walk vs baselines
"""
from __future__ import annotations

import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import substrate as sub
from run import PRIMARY, VARIANTS, vkey

# base experiment's light palette (categorical slots 1-4 + neutral), validated with the
# dataviz validator; slots 3-4 are < 3:1 on the surface, so every series also gets a
# marker or dash style and a legend entry
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#f2a600"
NEUTRAL = "#8a8984"
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
ZERO_X = 3e-3  # where dw = 0 is drawn on the log axes (left of every swept dw > 0)

STYLE = {  # variant -> (color, marker, label)
    "weighted/earliest": (BLUE, "o", "weighted, earliest-paper start"),
    "weighted/random": (ORANGE, "s", "weighted, random start"),
    "unweighted/earliest": (AQUA, "^", "unweighted, earliest-paper start"),
    "unweighted/random": (YELLOW, "D", "unweighted, random start (base exp.)"),
}

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "legend.frameon": False,
})


def save(fig, name):
    os.makedirs(sub.FIGURES, exist_ok=True)
    fig.savefig(os.path.join(sub.FIGURES, name), dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def xs(curve):
    return [c["dw"] if c["dw"] > 0 else ZERO_X for c in curve]


def fig_beta_dw():
    t1, sw, fit = sub.load_json("table1"), sub.load_json("sweep"), sub.load_json("fit")
    T = t1["sequences"]["distinct"]["T"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, w, title in zip(axes, ["full", "early"], ["Full curve, t ∈ [10, T]",
                                                     "Unsaturated window, t ∈ [10, 1000]"]):
        target = t1["sequences"]["distinct"]["beta"][w]
        for v, (color, marker, lab) in STYLE.items():
            curve = sw[f"{v}/T={T}"]
            b = np.array([c[w]["beta"] for c in curve])
            primary = v == PRIMARY
            if primary:
                sd = np.array([c[w]["beta_sd"] for c in curve])
                ax.fill_between(xs(curve), np.clip(b - sd, 0, None), np.minimum(b + sd, 1.05),
                                color=color, alpha=0.12, lw=0)
            ax.plot(xs(curve), b, "-", marker=marker, color=color, ms=4 if primary else 3,
                    lw=2 if primary else 1.2, label=lab, zorder=3 if primary else 2)
        ax.axhline(target, color=INK, lw=1.2, ls="--")
        ax.text(250, target + 0.03, f"literature β = {target:.3f}", color=INK, fontsize=8, ha="center")
        ax.set_xscale("log")
        ticks = [ZERO_X, 1e-2, 1e-1, 1, 10, 100, 1000]
        ax.set_xticks(ticks, ["0"] + [f"{x:g}" for x in ticks[1:]])
        ax.set_xlabel("reinforcement δw")
        ax.set_ylim(0, 1.05)
        ax.set_title(title)
        f = fit[f"{PRIMARY}/distinct/{w}"]
        if f["dw"]:
            ax.plot([f["dw"]], [target], "o", ms=10, mfc="none", mec=BLUE, mew=2, zorder=4)
            ax.annotate(f"δw* = {f['dw']:.2g} (≈ 0 within noise)", (f["dw"], target),
                        xytext=(8, -26), textcoords="offset points", color=INK2, fontsize=8)
    axes[0].set_ylabel("Heaps' exponent β")
    axes[0].legend(loc="lower left", fontsize=8)
    fig.suptitle(f"β(δw) on the claim graph, distinct-concept sequence, T = {T:,} "
                 "(50 walks per point; band = ±1 sd across walks, primary variant)",
                 fontsize=9, color=INK2, y=1.01)
    save(fig, "fig_beta_dw.png")


def fig_heaps():
    t1, fit = sub.load_json("table1"), sub.load_json("fit")
    S = np.array(t1["sequences"]["distinct"]["S"], dtype=float)
    T, N = len(S), t1["substrate"]["N"]
    t = np.arange(1, T + 1)
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.8))
    a.loglog(t, S, color=INK, lw=2.4, label=f"literature (β = {t1['sequences']['distinct']['beta']['full']:.2f})")
    for v, (color, marker, lab) in STYLE.items():
        m = np.array(fit[f"{v}/distinct/rw"]["S_mean"])
        kw = dict(color=color, marker=marker, markevery=0.1, ms=4, lw=2 if v == PRIMARY else 1.2)
        a.loglog(t, m, label=lab, **kw)
        b.semilogx(t, m / S, label=lab, **kw)
    a.axhline(N, color=NEUTRAL, lw=1, ls=":")
    a.text(1.2, N * 1.15, f"N = {N:,} (claim-graph component)", color=INK2, fontsize=8)
    a.set_ylim(0.8, N * 2)
    a.set_xlabel("t (concept tokens / walk steps)")
    a.set_ylabel("S(t), distinct concepts")
    a.set_title("(a) Heaps' curves, walks at δw = 0 (mean of 500)")
    a.legend(loc="lower right", fontsize=8)
    b.axhline(1, color=INK, lw=1.2, ls="--")
    b.axvline(1000, color=NEUTRAL, lw=1, ls=":")
    b.text(1050, 0.95, "early-fit\nwindow ends", color=INK2, fontsize=8, va="top")
    b.set_xlabel("t")
    b.set_ylabel("S_walk(t) / S_literature(t)")
    b.set_title("(b) Walk discovery relative to the literature")
    save(fig, "fig3_heaps.png")


def fig_corr():
    c = sub.load_json("corr")
    ls = np.array(c["ls"])
    rows = [("data/distinct", "Literature"), ("rw/distinct", "Weighted walk,\nearliest start, δw = 0")]
    n_tok = sub.load_json("table1")["sequences"]["distinct"]["T"]
    fig, axes = plt.subplots(2, 3, figsize=(11, 6))
    styles = [("real", "sequence", BLUE, "-"), ("loc", "loc null", ORANGE, "-"),
              ("glob", "glob null", NEUTRAL, "--")]
    for r, (key, rowlab) in enumerate(rows):
        blk = c[key]
        for name, lab, color, ls_ in styles:
            x, y = blk[name]["interevent_hist"]
            axes[r, 0].loglog(x, y, ls_, color=color, label=lab)
            deficit = (n_tok - ls + 1) - np.array(blk[name]["M_l"])
            axes[r, 1].plot(ls[1:], deficit[1:], ls_, color=color, label=lab)  # l=1 is just T-S(T)
            ent = {int(k): v for k, v in blk[name]["entropy_by_n"].items()}
            ns = sorted(ent)
            axes[r, 2].semilogx(ns, [ent[n] for n in ns], ls_, color=color, label=lab, marker="o", ms=3, lw=1.2)
        axes[r, 0].set_ylabel(f"{rowlab}\n\nf(Δt)")
        axes[r, 1].set_ylabel("repeated windows, (T−l+1) − M_l")
        axes[r, 2].set_ylabel("normalised entropy H")
        axes[r, 2].set_ylim(0, 1.05)
    for ax, title in zip(axes[0], ["(a) inter-event times", "(b) repeated subsequences",
                                   "(c) entropy vs frequency"]):
        ax.set_title(title)
    for ax, xl in zip(axes[1], ["Δt (tokens)", "window length l", "occurrences n"]):
        ax.set_xlabel(xl)
    axes[0, 0].legend(loc="lower left")
    fig.suptitle(f"Correlations vs reshuffled nulls (distinct-concept sequence, T = {n_tok:,})",
                 color=INK2, fontsize=9)
    fig.tight_layout()
    save(fig, "fig4_corr.png")


SHOW = {"MTORC1": "mTORC1", "YAP1@orth": "YAP1", "CD274@orth": "PD-L1", "NLRP3@orth": "NLRP3",
        "HRAS@orth": "HRAS", "GRB2@orth": "GRB2", "SERPINE1@orth": "SERPINE1", "JUNB@orth": "JUNB"}


def fig_order():
    o = sub.load_json("order")
    lit = np.array(o["lit_rank"])
    n = len(lit)
    v = o["variants"][PRIMARY]
    mr = np.array(v["mean_rank"])
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [1.05, 1, 1.05]})

    a = axes[0]
    a.scatter(lit, mr, s=6, color=BLUE, alpha=0.35, lw=0)
    a.plot([0, n], [0, n], color=INK, lw=1, ls="--")
    for i, node in enumerate(o["labels"]):
        if node in SHOW:
            a.plot(lit[i], mr[i], "o", ms=5, mfc=BLUE, mec=SURFACE, mew=1.2)
            a.annotate(SHOW[node], (lit[i], mr[i]), xytext=(4, 3), textcoords="offset points",
                       fontsize=7.5, color=INK2)
    a.set_xlim(-30, n + 30)
    a.set_ylim(-30, n + 30)
    a.set_xlabel("order of first appearance in the literature")
    a.set_ylabel("expected walk discovery order (mean of 500)")
    a.set_title(f"(a) Per concept: ρ = {v['rho_mean_rank']:.2f}\n"
                "above the diagonal = the walk finds it later than the literature did",
                fontsize=9)

    b = axes[1]
    ns = np.arange(1, n + 1)
    b.fill_between(ns, v["overlap_lo"], v["overlap_hi"], color=BLUE, alpha=0.15, lw=0)
    b.semilogx(ns, v["overlap_mean"], color=BLUE, label="weighted walk, earliest start\n(mean, 5–95% of walks)")
    b.semilogx(ns, o["baselines"]["strength"]["overlap_mean"], color=ORANGE, lw=1.4,
               label="rank by strength")
    b.semilogx(ns, o["baselines"]["hops, ties by strength"]["overlap_mean"], color=AQUA, lw=1.4,
               ls="-.", label="rank by hops from SRC")
    b.semilogx(ns, ns / n, color=NEUTRAL, lw=1.2, ls="--", label="random order")
    b.set_ylim(0, 1.02)
    b.set_xlim(1, n)
    b.set_xlabel("first n concepts")
    b.set_ylabel("share of the literature's first n also in the ordering's first n")
    b.set_title("(b) Agreement on which concepts come first")
    b.legend(loc="upper left", fontsize=7.5)

    c = axes[2]
    rows = [(STYLE[k][2].split(" (")[0], o["variants"][k]) for k in STYLE]
    d = o["decomposition"]
    base = [("rank by strength", d["rho_lit_vs_strength"]),
            ("rank by degree", o["baselines"]["degree"]["rho_per_order"]),
            ("rank by hops from SRC", d["rho_lit_vs_hops"]),
            ("strength + hops (rank sum)", d["rho_lit_vs_strength_plus_hops"]),
            ("random order", o["baselines"]["random"]["rho_per_order"])]
    labels = [r[0] for r in rows] + [r[0] for r in base]
    y = np.arange(len(labels))[::-1]
    for yi, (_, r) in zip(y, rows):
        c.errorbar(r["rho_per_order"], yi, xerr=r["rho_per_order_sd"], fmt="o", ms=7, mfc=SURFACE,
                   mec=ORANGE, mew=1.8, color=ORANGE, capsize=0, lw=1.4)
        c.plot(r["rho_mean_rank"], yi, "o", ms=7, color=BLUE)
    for yi, (_, rho) in zip(y[len(rows):], base):
        c.plot(rho, yi, "s", ms=7, color=NEUTRAL)
    c.plot([], [], "o", ms=7, color=BLUE, label="walk, expected order")
    c.plot([], [], "o", ms=7, mfc=SURFACE, mec=ORANGE, mew=1.8, label="walk, single run (±1 sd)")
    c.plot([], [], "s", ms=7, color=NEUTRAL, label="graph-only ordering")
    c.axhline(y[len(rows) - 1] - 0.5, color=GRID, lw=1)
    c.axvline(0, color=INK2, lw=0.8)
    c.set_yticks(y, labels)
    c.set_xlim(-0.05, 0.6)
    c.set_xlabel("Spearman ρ with the literature's order")
    c.set_title("(c) Rank agreement, all 1,773 concepts")
    c.legend(loc="upper center", bbox_to_anchor=(0.35, -0.13), ncol=3, fontsize=7.5, handletextpad=0.3, columnspacing=1.0)
    c.grid(axis="y", visible=False)
    fig.suptitle("Order of concept discovery: random walk (δw = 0, run until every node is visited) "
                 "vs the literature", color=INK2, fontsize=9, y=1.0)
    fig.tight_layout()
    save(fig, "fig5_order.png")


CUTOFF_SHADES = ["#84b9f3", "#257de0", "#0e3d7e"]  # ordinal blue ramp, earliest -> latest


def fig_frozen():
    fz = sub.load_json("frozen")
    cuts = fz["cutoffs"]
    names = list(cuts[0]["predictors"])
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4), gridspec_kw={"width_ratios": [1, 1, 1.1]})

    a = axes[0]
    y = np.arange(len(names))[::-1]
    for shade, r in zip(CUTOFF_SHADES, cuts):
        a.plot([r["predictors"][n]["auc"] for n in names], y, "o", ms=7, color=shade,
               label=f"G_{r['t']} → new concepts {r['window']}")
    a.axvline(0.5, color=INK2, lw=0.8, ls="--")
    a.set_yticks(y, names)
    a.set_xlim(0.4, 0.8)
    a.set_xlabel("AUC: does the node become an entry point for a new concept?")
    a.set_title("(a) Entry-point prediction per cutoff")
    a.legend(loc="upper left", fontsize=7.5)
    a.grid(axis="y", visible=False)

    b = axes[1]
    pooled = fz["pooled_auc_minus_strength"]
    pn = [n for n in names if n in pooled]
    yb = np.arange(len(pn))[::-1]
    for yi, n in zip(yb, pn):
        d = pooled[n]
        b.errorbar(d["mean"], yi, xerr=[[d["mean"] - d["lo"]], [d["hi"] - d["mean"]]], fmt="o",
                   ms=7, color=BLUE if n.startswith("walk") else NEUTRAL, capsize=0, lw=1.6)
    b.axvline(0, color=INK, lw=1, ls="--")
    b.text(0.003, -0.75, "= strength", color=INK2, fontsize=8, ha="left")
    b.set_ylim(-1, len(pn) - 0.5)
    b.set_yticks(yb, pn)
    b.set_xlabel("AUC minus strength's AUC (mean of 3 cutoffs, 95% bootstrap CI)")
    b.set_title("(b) Gain over preferential attachment")
    b.grid(axis="y", visible=False)

    c = axes[2]
    kmax = min(r["N_t"] for r in cuts)
    ks = np.arange(1, kmax + 1)
    for n, color, ls, lab in [("walk δw=0", BLUE, "-", "walk from the field's focus, δw = 0"),
                              ("strength", ORANGE, "-", "strength"),
                              ("recent attention", AQUA, "-.", "recent attention (t−2…t)"),
                              ("hops from focus", YELLOW, ":", "hops from focus"),
                              ("random", NEUTRAL, "--", "random")]:
        h = np.mean([r["predictors"][n]["hit_curve"][:kmax] for r in cuts], axis=0)
        c.semilogx(ks, h, ls, color=color, lw=2 if n.startswith("walk") else 1.4, label=lab)
    c.set_ylim(0, 1)
    c.set_xlim(1, kmax)
    c.set_xlabel("top-k known concepts by predictor")
    c.set_ylabel("share of new concepts with an entry point in the top k")
    c.set_title("(c) Hit rate, mean of 3 cutoffs")
    c.legend(loc="upper left", fontsize=7.5)
    fig.suptitle(f"Frozen-graph test: walks on G_t (papers ≤ t) predicting where concepts first "
                 f"introduced in the next {fz['horizon']} years attach", color=INK2, fontsize=9, y=1.0)
    fig.tight_layout()
    save(fig, "fig6_frozen.png")


if __name__ == "__main__":
    fig_beta_dw()
    fig_heaps()
    fig_corr()
    fig_order()
    fig_frozen()
