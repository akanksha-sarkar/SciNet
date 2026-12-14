"""Render figures/*.png from results/*.json (run after run.py).

  fig_beta_dw.png  beta vs dw for the four walk variants vs the empirical beta
  fig3_heaps.png   S(t) at dw = 0 for the four variants vs the literature, and their ratio
  fig4_corr.png    f(dt), repeated windows, H(n) vs glob/loc nulls: literature vs the
                   primary variant at dw = 0 (its best fit; no dw > 0 reaches the target)
  fig5_order.png   walk discovery order vs the literature's order, with graph-only baselines
  fig6_frozen.png  frozen-graph test (frozen.py): where new concepts attach, walk vs baselines
  fig7_synthetic_beta.png     beta(dw) on the synthetic control graphs (synthetic.py)
  fig8_synthetic_summary.png  beta(0), burstiness at dw = 0 and dw*, order-vs-strength per graph
  fig9_large_heaps.png        N = 50,000 graphs (synthetic_large.py): local Heaps' slope over 10^5 steps
  fig10_large_summary.png     N = 50,000 graphs: beta(0), dw*, burstiness, and N = 1,773 vs 50,000
  fig11_frozen_length.png     frozen-graph test vs walk length (frozen.py length sweep)
  fig12_frozen_start.png      frozen-graph test vs walk length for 1-, 2- and 3-year start windows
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


W_STYLE = {  # weighting -> (color, marker, label)
    "unit": (BLUE, "o", "unit"),
    "claim iid": (ORANGE, "s", "claim-like, random placement"),
    "claim + deg": (AQUA, "^", "claim-like, degree-linked"),
    "zipf": (YELLOW, "D", "Zipf α = 2 (heavier)"),
    "actual": (INK, "*", "actual claim multiplicities"),
}
SYN_LAYOUT = [["ws4_lo", "ws4_hi", "ws16_lo", "ws16_hi", "claim_cm"],
              ["hk4_lo", "hk4_hi", "hk16_lo", "hk16_hi", "claim"]]


def fig_synthetic_beta():
    syn = sub.load_json("synthetic")
    topo = {t["key"]: t for t in syn["topologies"]}
    fig, axes = plt.subplots(2, 5, figsize=(16, 6.4), sharex=True, sharey=True)
    for r, row in enumerate(SYN_LAYOUT):
        for c, key in enumerate(row):
            ax = axes[r, c]
            for run in [x for x in syn["runs"] if x["topology"] == key]:
                color, marker, lab = W_STYLE[run["weights"]]
                cv = run["beta_curve"]
                ax.plot([x["dw"] if x["dw"] > 0 else ZERO_X for x in cv], [x["early"] for x in cv],
                        "-", marker=marker, color=color, ms=4 if marker != "*" else 7, lw=1.4, label=lab)
            ax.axhline(syn["target_early"], color=INK, lw=1, ls="--")
            t = topo[key]
            ax.set_title(f"{t['label']}\nC = {t['C']:.2f}, L = {t['L']:.1f}, degree CV = {t['k_cv']:.2f}",
                         fontsize=8.5)
            ax.set_xscale("log")
            ax.set_xticks([ZERO_X, 1e-2, 1, 100], ["0", "0.01", "1", "100"])
            ax.set_ylim(0, 1.02)
            if c == 0:
                ax.set_ylabel("β, t ∈ [10, 1000]")
            if r == 1:
                ax.set_xlabel("δw")
    axes[0, 0].text(ZERO_X * 1.3, syn["target_early"] - 0.07, "literature", fontsize=7.5, color=INK2)
    handles = [plt.Line2D([], [], color=W_STYLE[w][0], marker=W_STYLE[w][1], lw=1.4,
                          ms=5 if w != "actual" else 8, label=W_STYLE[w][2]) for w in W_STYLE]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("β(δw) on synthetic graphs, N = 1,773, T = 4,471, 100 random-start walks per point "
                 "(top: Watts–Strogatz, homogeneous degrees; bottom: Holme–Kim, scale-free)",
                 color=INK2, fontsize=9)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, "fig7_synthetic_beta.png")


def fig_synthetic_summary():
    syn = sub.load_json("synthetic")
    keys = [k for row in SYN_LAYOUT for k in row]
    keys = [k for k in keys if k.startswith("ws")] + [k for k in keys if k.startswith("hk")] + ["claim_cm", "claim"]
    topo = {t["key"]: t for t in syn["topologies"]}
    y = {k: i for i, k in enumerate(keys[::-1])}
    off = {w: (i - 2) * 0.13 for i, w in enumerate(W_STYLE)}
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.8), sharey=True)
    for run in syn["runs"]:
        k, w = run["topology"], run["weights"]
        color, marker, _ = W_STYLE[w]
        yy = y[k] + off[w]
        ms = 6 if marker != "*" else 9
        axes[0].plot(run["beta0"]["early"], yy, marker, color=color, ms=ms)
        b = run["burst"]
        axes[1].plot(b["median_dt"] / b["median_dt_loc"], yy, marker, color=color, ms=ms)
        if run["burst_at_dw_star"]:
            b = run["burst_at_dw_star"]
            axes[2].plot(b["median_dt"] / b["median_dt_loc"], yy, marker, color=color, ms=ms)
        else:
            axes[2].plot(1.6, yy, marker, ms=ms, mfc="none", mec=color, mew=1)
        axes[3].plot(run["order"]["rho_expected_vs_strength"], yy, marker, color=color, ms=ms)
    axes[0].axvline(syn["target_early"], color=INK, lw=1, ls="--")
    axes[0].set_xlabel("β at δw = 0 (literature: dashed)")
    axes[0].set_title("(a) Exploration speed, no reinforcement")
    for ax, title in [(axes[1], "(b) Burstiness at δw = 0"), (axes[2], "(c) Burstiness at fitted δw* (hollow: none)")]:
        ax.set_xscale("log")
        ax.axvline(282 / 291, color=INK, lw=1, ls="--")
        ax.set_xlim(0.008, 2.2)
        ax.set_xlabel("median return time ÷ loc null's (literature: dashed)")
        ax.set_title(title)
    axes[3].set_xlabel("Spearman ρ, expected walk order vs strength")
    axes[3].set_xlim(0, 1)
    axes[3].set_title("(d) Is the walk's order just strength?")
    axes[0].set_yticks(list(y.values()), [f"{topo[k]['label']}  (C = {topo[k]['C']:.2f})" for k in y])
    for ax in axes:
        ax.grid(axis="y", visible=False)
        for k in ("hk4_lo", "claim_cm"):
            ax.axhline(y[k] + 0.5, color=GRID, lw=1)
    handles = [plt.Line2D([], [], ls="", color=W_STYLE[w][0], marker=W_STYLE[w][1],
                          ms=6 if w != "actual" else 9, label=W_STYLE[w][2]) for w in W_STYLE]
    fig.legend(handles=handles, loc="lower center", ncol=5, fontsize=8, bbox_to_anchor=(0.5, -0.05))
    fig.suptitle("Synthetic controls: what each graph property does to the walk", color=INK2, fontsize=9)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, "fig8_synthetic_summary.png")


# large graphs: colour = family and mean degree, dash = clustering
L_STYLE = {"hk4": (BLUE, "HK ⟨k⟩=4"), "hk16": (ORANGE, "HK ⟨k⟩=16"), "ws16": (AQUA, "WS ⟨k⟩=16")}


def _lstyle(key):
    fam, lvl = key.split("_")
    return L_STYLE[fam][0], "-" if lvl == "lo" else "--"


def fig_large_heaps():
    lg = sub.load_json("synthetic_large")
    t = np.array(lg["checkpoints"])
    topo = {x["key"]: x for x in lg["topologies"]}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3), sharey=False)
    for ax, scheme, title in [(axes[0], "unit", "(a) Local exponent, unit weights, δw = 0"),
                              (axes[1], "zipf", "(b) Local exponent, Zipf weights, δw = 0")]:
        for run in [r for r in lg["runs"] if r["weights"] == scheme]:
            color, ls = _lstyle(run["topology"])
            sl = np.convolve(np.array(run["long"]["0"]["local_slope"]), np.ones(9) / 9, mode="same")
            keep = (t >= 30) & (t <= t[-5])  # trim the smoothing window's edges
            ax.semilogx(t[keep], sl[keep], ls, color=color, lw=1.8,
                        label=f"{topo[run['topology']]['label']} (C = {topo[run['topology']]['C']:.2f})")
        ax.axhline(lg["target"]["full"], color=INK, lw=1, ls=":")
        ax.axvline(lg["T_lit"], color=NEUTRAL, lw=1, ls=":")
        ax.text(lg["T_lit"] * 1.1, 0.42, "literature\nlength", fontsize=7.5, color=INK2)
        ax.text(35, lg["target"]["full"] - 0.035, "literature β", fontsize=7.5, color=INK2)
        ax.set_ylim(0.4, 1.02)
        ax.set_xlabel("t (walk steps)")
        ax.set_ylabel("local slope d log S / d log t")
        ax.set_title(title)
    axes[0].legend(loc="lower left", fontsize=7.5)
    fig.text(0.01, -0.02, "Local slope smoothed over 9 log-spaced checkpoints.", fontsize=7.5, color=INK2)
    ax = axes[2]
    for run in [r for r in lg["runs"] if r["weights"] == "unit"]:
        color, ls = _lstyle(run["topology"])
        ax.loglog(t, np.array(run["long"]["0"]["S"]), ls, color=color, lw=1.8)
    ax.loglog(t, t, color=NEUTRAL, lw=1, ls=":")
    ax.text(30, 60, "S = t", color=INK2, fontsize=7.5)
    ax.axhline(50_000, color=NEUTRAL, lw=1, ls=":")
    ax.text(12, 58_000, "N = 50,000", color=INK2, fontsize=7.5)
    ax.set_ylim(1, 1.5e5)
    ax.set_xlabel("t (walk steps)")
    ax.set_ylabel("S(t), distinct nodes")
    ax.set_title("(c) Heaps' curves, unit weights, δw = 0")
    fig.suptitle("Large synthetic graphs (N = 50,000): how fast a plain random walk keeps discovering "
                 "(mean of 16 walks of 10⁵ steps; solid = low clustering, dashed = high)", color=INK2, fontsize=9)
    fig.tight_layout()
    save(fig, "fig9_large_heaps.png")


def fig_large_summary():
    lg = sub.load_json("synthetic_large")
    small = {(r["topology"], r["weights"]): r for r in sub.load_json("synthetic")["runs"]}
    topo = {x["key"]: x for x in lg["topologies"]}
    keys = [x["key"] for x in lg["topologies"]]
    y = {k: i for i, k in enumerate(keys[::-1])}
    mk = {"unit": ("o", "unit weights"), "zipf": ("D", "Zipf weights")}
    off = {"unit": 0.12, "zipf": -0.12}
    fig, axes = plt.subplots(1, 4, figsize=(16, 4.2), sharey=True)
    for run in lg["runs"]:
        k, w = run["topology"], run["weights"]
        color, _ = _lstyle(k)
        m, _ = mk[w]
        yy = y[k] + off[w]
        axes[0].plot(run["fit_curve"][0]["full"], yy, m, color=color, ms=7)
        d = run["dw_star"]["full"]
        if d is not None:
            axes[1].plot(d, yy, m, color=color, ms=7)
        else:
            axes[1].plot(0.1, yy, m, ms=7, mfc="none", mec=color, mew=1.4)
        axes[2].plot(run["burst0"]["median_dt"], yy, m, ms=7, mfc="none", mec=color, mew=1.6)
        if run["burst_star"]:
            axes[2].plot(run["burst_star"]["median_dt"], yy, m, color=color, ms=7)
        if (k, w) in small:
            axes[3].plot(small[(k, w)]["beta0"]["early"], yy, m, ms=7, mfc="none", mec=color, mew=1.6)
            axes[3].annotate("", xy=(run["fit_curve"][0]["early"], yy),
                             xytext=(small[(k, w)]["beta0"]["early"], yy),
                             arrowprops=dict(arrowstyle="->", color=color, lw=1.2))
            axes[3].plot(run["fit_curve"][0]["early"], yy, m, color=color, ms=7)
    axes[0].axvline(lg["target"]["full"], color=INK, lw=1, ls="--")
    axes[0].set_xlabel("β over the full literature-length walk,\nδw = 0")
    axes[0].set_title("(a) Exploration speed (literature: dashed)")
    axes[1].set_xscale("log")
    axes[1].set_xlim(0.07, 50)
    axes[1].set_xlabel("δw* for literature full-curve β\n(hollow: none)")
    axes[1].set_title("(b) Reinforcement needed")
    axes[2].set_xscale("log")
    axes[2].axvline(282, color=INK, lw=1, ls="--")
    axes[2].set_xlim(1, 600)
    axes[2].set_xlabel("median steps between repeat visits\n(literature: dashed, 282)")
    axes[2].set_title("(c) Return time: hollow δw = 0, filled δw*")
    axes[3].set_xlabel("β on t ∈ [10, 1000],\nδw = 0")
    axes[3].set_title("(d) Size effect: N = 1,773 (hollow) → 50,000")
    axes[0].set_yticks(list(y.values()), [f"{topo[k]['label']}  (C = {topo[k]['C']:.2f})" for k in y])
    for ax in axes:
        ax.grid(axis="y", visible=False)
    handles = [plt.Line2D([], [], ls="", marker=mk[w][0], color=INK2, ms=7, label=mk[w][1]) for w in mk]
    fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8, bbox_to_anchor=(0.5, -0.04))
    fig.suptitle("Large synthetic graphs (N = 50,000), walks of the literature's length T = 4,471",
                 color=INK2, fontsize=9)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, "fig10_large_summary.png")


def fig_frozen_length():
    fz = sub.load_json("frozen")
    sw = fz["length_sweep_pooled"]
    Ls = np.array(fz["sweep_lengths"], dtype=float)
    x = np.where(Ls == 0, 0.4, Ls)  # L = 0 (start only) drawn left of L = 1
    ticks = ([0.4, 1, 10, 100, 1000, 10000], ["start\nonly", "1", "10", "100", "1,000", "10,000"])
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))

    a = axes[0]
    ex = fz["length_sweep_exact_pooled"]["1y"]
    for i, (shade, r) in enumerate(zip(CUTOFF_SHADES, fz["cutoffs"])):
        a.semilogx(x, [row["auc"][i] for row in ex], "-o", color=shade, ms=4,
                   label=f"G_{r['t']} → {r['window']}")
        a.axhline(r["predictors"]["strength"]["auc"], color=shade, lw=1, ls=":")
        m = next(row for row in r["length_sweep_exact"]["1y"] if row["matched"])
        a.plot(m["L"], m["auc"], "o", ms=10, mfc="none", mec=shade, mew=1.5)
    a.set_xticks(*ticks)
    a.set_xlabel("walk length L (steps)")
    a.set_ylabel("AUC for future entry points")
    a.set_title("(a) δw = 0 (exact), per cutoff\n(dotted: strength; ring: the matched length used before)", fontsize=9)
    a.legend(loc="lower right", fontsize=7.5)

    b = axes[1]
    for rows, color, lab in [(ex, BLUE, "δw = 0 (exact expectation)"), (sw["3"], ORANGE, "δw = 3 (300 walks)")]:
        b.fill_between(x, [r["d_lo"] for r in rows], [r["d_hi"] for r in rows], color=color, alpha=0.15, lw=0)
        b.semilogx(x, [r["d_mean"] for r in rows], "-o", color=color, ms=4, label=lab)
    b.axhline(0, color=INK, lw=1, ls="--")
    b.text(0.45, 0.004, "= strength", fontsize=7.5, color=INK2)
    b.set_xticks(*ticks)
    b.set_xlabel("walk length L (steps)")
    b.set_ylabel("AUC − strength's AUC (pooled, 95% CI)")
    b.set_title("(b) Gain over strength, mean of 3 cutoffs")
    b.legend(loc="lower right", fontsize=7.5)

    c = axes[2]
    for rows, color, lab in [(ex, BLUE, "δw = 0 (exact)"), (sw["3"], ORANGE, "δw = 3 (300 walks)")]:
        c.semilogx(x, [np.mean(r["rho_strength"]) for r in rows], "-o", color=color, ms=4, label=lab)
    c.set_xticks(*ticks)
    c.set_ylim(0, 1)
    c.set_xlabel("walk length L (steps)")
    c.set_ylabel("Spearman ρ, visit counts vs strength")
    c.set_title("(c) How much the walk's scores are just strength")
    c.legend(loc="lower right", fontsize=7.5)
    fig.suptitle("Frozen-graph test vs walk length: walks starting from year-t concepts "
                 "(δw = 0: exact expected visits; δw = 3: 300 walks, scored from prefixes)",
                 color=INK2, fontsize=9, y=1.02)
    fig.tight_layout()
    save(fig, "fig11_frozen_length.png")


def fig_frozen_start():
    fz = sub.load_json("frozen")
    ex = fz["length_sweep_exact_pooled"]
    Ls = np.array(fz["sweep_lengths"], dtype=float)
    x = np.where(Ls == 0, 0.4, Ls)
    ticks = ([0.4, 1, 10, 100, 1000, 10000], ["start\nonly", "1", "10", "100", "1k", "10k"])
    win = [("1y", BLUE, "o", "year t only"), ("2y", ORANGE, "s", "years t−1…t"), ("3y", AQUA, "^", "years t−2…t")]
    fig, axes = plt.subplots(1, 4, figsize=(17, 4.0), gridspec_kw={"width_ratios": [1.3, 1, 1, 1]})
    a = axes[0]
    for key, color, mk, lab in win:
        rows = ex[key]
        a.fill_between(x, [r["d_lo"] for r in rows], [r["d_hi"] for r in rows], color=color, alpha=0.12, lw=0)
        a.semilogx(x, [r["d_mean"] for r in rows], "-", marker=mk, color=color, ms=4, label=f"start: {lab}")
    a.axhline(0, color=INK, lw=1, ls="--")
    a.text(0.45, 0.004, "= strength", fontsize=7.5, color=INK2)
    a.set_xticks(*ticks)
    a.set_xlabel("walk length L (steps)")
    a.set_ylabel("AUC − strength's AUC (pooled, 95% CI)")
    a.set_title("(a) Gain over strength, mean of 3 cutoffs")
    a.legend(loc="lower right", fontsize=7.5)
    for ax, (i, r) in zip(axes[1:], enumerate(fz["cutoffs"])):
        for key, color, mk, lab in win:
            ax.semilogx(x, [row["auc"][i] for row in ex[key]], "-", marker=mk, color=color, ms=3.5)
        ax.axhline(r["predictors"]["strength"]["auc"], color=INK, lw=1, ls=":")
        ax.set_xticks(*ticks)
        ax.set_ylim(0.52, 0.75)
        ax.set_xlabel("walk length L (steps)")
        ax.set_title(f"({'bcd'[i]}) G_{r['t']} → {r['window']}")
        if i == 0:
            ax.set_ylabel("AUC (dotted: strength)")
    fig.suptitle("Where the walk starts: concepts from the last 1, 2 or 3 years of papers "
                 "(δw = 0, exact expected visits)", color=INK2, fontsize=9, y=1.02)
    fig.tight_layout()
    save(fig, "fig12_frozen_start.png")


def fig_attachment_kernel():
    k = sub.load_json("frozen_features")["kernel"]
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0), gridspec_kw={"width_ratios": [1.4, 1]})
    a = axes[0]
    d = k["degree_bins"]
    km = np.array([x["k_mean"] for x in d])
    r = np.array([x["ratio"] for x in d])
    se = np.array([x["ratio_se"] for x in d])
    a.errorbar(km, r, yerr=1.96 * se, fmt="o", color=BLUE, ms=5, capsize=2, lw=1.2,
               label="observed / uniform attachment")
    w = np.array([x["observed"] for x in d])
    al = k["degree"]["alpha"]
    c0 = np.exp(np.average(np.log(r) - al * np.log(km), weights=w))
    c1 = np.exp(np.average(np.log(r) - np.log(km), weights=w))
    kk = np.geomspace(1, km.max() * 1.3, 50)
    a.loglog(kk, c0 * kk ** al, color=BLUE, lw=1.5, label=f"Poisson fit: Π(k) ∝ k^{al:.2f} ± {k['degree']['alpha_se']:.2f}")
    a.loglog(kk, c1 * kk, color=NEUTRAL, lw=1, ls="--", label="linear preferential attachment (k¹)")
    a.axhline(1, color=INK2, lw=0.8, ls=":")
    a.text(1.05, 1.08, "uniform", fontsize=7.5, color=INK2)
    a.set_xlabel("degree k in G_{y−1}")
    a.set_ylabel("attachment rate relative to uniform")
    a.set_title(f"(a) Where new concepts attach, {k['years'][0]}–{k['years'][1]}\n"
                f"({k['attachments']:.0f} attachments over {k['node_years']:,} node-years)", fontsize=9)
    a.legend(loc="upper left", fontsize=7.5)

    b = axes[1]
    ag = k["degree_age"]
    labs = ["0", "1–2", "3–5", "6–10", "11+"]
    x = np.arange(len(labs))
    m, lo, hi = map(np.array, (ag["age_mult"], ag["age_lo"], ag["age_hi"]))
    b.errorbar(x[1:], m[1:], yerr=[m[1:] - lo[1:], hi[1:] - m[1:]], fmt="s", color=ORANGE, ms=5, capsize=3, lw=1.2)
    b.plot(0, 1, "s", color=ORANGE, mfc="none", ms=5)
    b.axhline(1, color=INK2, lw=0.8, ls=":")
    b.set_xticks(x, labs)
    b.set_ylim(0.4, 1.6)
    b.set_xlabel("concept age (years since first mention)")
    b.set_ylabel("attachment multiplier at fixed degree")
    b.set_title(f"(b) Aging: none detectable\n(relative to age 0; α = {ag['alpha']:.2f} with age terms)", fontsize=9)
    fig.suptitle("Attachment kernel: Poisson regression of new-concept attachments on year effects, "
                 "log degree and age (95% CI, robust SE)", color=INK2, fontsize=9, y=1.02)
    fig.tight_layout()
    save(fig, "fig13_attachment_kernel.png")


FEATURE_LABEL = {"growth": "strength growth (t−2…t)", "growth share": "growth share", "age": "age",
                 "years since last": "years since last mention", "recent attention": "recent attention",
                 "degree": "degree", "clustering": "clustering", "constraint": "Burt's constraint",
                 "betweenness": "betweenness", "core number": "core number",
                 "participation": "participation coef.", "neighbour degree": "mean neighbour degree",
                 "group:temporal": "all temporal", "group:structural": "all structural",
                 "group:all": "everything"}


def fig_frozen_features():
    ff = sub.load_json("frozen_features")
    P, T = ff["pooled"], ff["transfer_pooled"]
    names = ff["temporal"] + ["group:temporal"] + ff["structural"] + ["group:structural", "group:all"]
    y = np.arange(len(names))[::-1].astype(float)
    y[len(ff["temporal"]) + 1:] -= 0.6          # gap between the temporal and structural blocks
    y[-1] -= 0.6
    fig, axes = plt.subplots(1, 2, figsize=(12, 6.2), gridspec_kw={"width_ratios": [1.5, 1]}, sharey=True)
    a = axes[0]
    for off, src, color, mk, lab in [(0.22, P, BLUE, "o", "cross-validated within each cutoff"),
                                     (0.0, T, ORANGE, "s", "out of time (fit at t − 5, test at t)")]:
        for yi, nm in zip(y, names):
            p = src[nm]
            a.errorbar(p["d_auc"], yi + off, xerr=[[p["d_auc"] - p["lo"]], [p["hi"] - p["d_auc"]]],
                       fmt=mk, color=color, ms=5, capsize=2, lw=1.2, label=lab if nm == names[0] else None)
    for yi, nm in zip(y, names):
        p = P[nm]
        if "null_d_auc" in p:
            a.errorbar(p["null_d_auc"], yi - 0.22, xerr=[[max(0, p["null_d_auc"] - p["null_d_lo"])], [max(0, p["null_d_hi"] - p["null_d_auc"])]],
                       fmt="D", color=NEUTRAL, ms=4, capsize=2, lw=1,
                       label="rewired null (degree kept), CV" if nm == "degree" else None)
    a.axvline(0, color=INK, lw=1, ls="--")
    a.set_yticks(y, [FEATURE_LABEL[n] for n in names])
    for lbl, nm in zip(a.get_yticklabels(), names):
        if nm.startswith("group:"):
            lbl.set_fontweight("bold")
    a.set_xlabel("AUC(strength + feature) − AUC(strength), pooled over 3 cutoffs, 95% CI")
    a.set_title("(a) What a feature adds to strength")
    a.legend(loc="upper right", bbox_to_anchor=(1.0, 0.56), fontsize=7.5)
    a.grid(axis="y", visible=False)

    b = axes[1]
    single = [n for n in names if not n.startswith("group:")]
    ys = [yi for yi, n in zip(y, names) if not n.startswith("group:")]
    b.plot([P[n]["within_bin_auc"] for n in single], np.array(ys) + 0.11, "o", color=BLUE, ms=5,
           label="real graph")
    for yi, n in zip(ys, single):
        if "null_within_bin_auc" in P[n]:
            p = P[n]
            b.errorbar(p["null_within_bin_auc"], yi - 0.11,
                       xerr=[[max(0, p["null_within_bin_auc"] - p["null_within_lo"])], [max(0, p["null_within_hi"] - p["null_within_bin_auc"])]],
                       fmt="D", color=NEUTRAL, ms=4, capsize=2, lw=1, label="rewired null" if n == "degree" else None)
    b.axvline(0.5, color=INK, lw=1, ls="--")
    sref = np.mean([c["strength_within_bin_auc"] for c in ff["cutoffs"]])
    b.axvline(sref, color=NEUTRAL, lw=1, ls=":")
    b.text(sref + 0.002, y[len(ff["temporal"])] + 0.35, f"strength itself ({sref:.2f}):\nresidual strength\nwithin bins",
           fontsize=7, color=INK2, va="top")
    b.set_xlim(0.42, 0.58)
    b.text(0.502, y[0] + 0.5, "no information\nbeyond strength", fontsize=7.5, color=INK2, va="top")
    b.text(0.425, y[-1] - 0.3, "← low values\n     → entry point", fontsize=7.5, color=INK2)
    b.text(0.578, y[-1] - 0.3, "high values →\nentry point", fontsize=7.5, color=INK2, ha="right")
    b.set_xlabel("AUC of the feature within strength bins (mean of 3 cutoffs)")
    b.set_title("(b) Direction once strength is held fixed")
    b.legend(loc="lower center", fontsize=7.5, bbox_to_anchor=(0.5, 0.06))
    b.grid(axis="y", visible=False)
    fig.suptitle("Frozen-graph test: does anything beyond strength predict where new concepts attach? "
                 "(cutoffs 2005 / 2010 / 2015, 5-year windows)", color=INK2, fontsize=9, y=1.0)
    fig.tight_layout()
    save(fig, "fig14_frozen_features.png")


if __name__ == "__main__":
    fig_beta_dw()
    fig_heaps()
    fig_corr()
    fig_order()
    fig_frozen()
    fig_synthetic_beta()
    fig_synthetic_summary()
    fig_large_heaps()
    fig_large_summary()
    fig_frozen_length()
    fig_frozen_start()
    fig_attachment_kernel()
    fig_frozen_features()
