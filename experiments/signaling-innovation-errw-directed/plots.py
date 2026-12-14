"""Figures for the directed multigraph ERRW. Undirected references (the weighted variant's
weighted/earliest walk) are read from ../signaling-innovation-errw-weighted/results."""
from __future__ import annotations

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import dgraph as dg

# same validated palette as the other two experiments; slots 3-4 are < 3:1 on the surface,
# so every series also gets a marker or dash style and a legend entry
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#f2a600"
NEUTRAL = "#8a8984"
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
ZERO_X = 3e-3

STYLE = {  # variant -> (color, marker, linestyle, label)
    "uniform/earliest": (BLUE, "o", "-", "directed, uniform teleport, earliest start"),
    "uniform/random": (AQUA, "^", "-", "directed, uniform teleport, random start"),
    "restart/earliest": (ORANGE, "s", "-", "directed, restart at SRC"),
    "restart/random": (YELLOW, "D", "-", "directed, restart at random start"),
    "undirected": (NEUTRAL, "", "--", "undirected weighted, earliest start (variant 2)"),
}

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 2,
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "legend.frameon": False,
})


def wload(name):
    return json.load(open(os.path.join(dg.WEIGHTED_DIR, "results", f"{name}.json")))


def save(fig, name):
    os.makedirs(dg.FIGURES, exist_ok=True)
    fig.savefig(os.path.join(dg.FIGURES, name), dpi=160, bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def fig_beta_dw():
    t1, sw, wsw = dg.load_json("table1"), dg.load_json("sweep"), wload("sweep")
    T = t1["sequences"]["distinct"]["T"]
    curves = {v: sw[f"{v}/T={T}"] for v in ["uniform/earliest", "uniform/random", "restart/earliest", "restart/random"]}
    curves["undirected"] = wsw[f"weighted/earliest/T={T}"]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    for ax, w, title in [(axes[0], "full", "(a) Full curve, t ∈ [10, T]"),
                         (axes[1], "early", "(b) Unsaturated window, t ∈ [10, 1000]")]:
        for v, c in curves.items():
            col, mk, ls, lab = STYLE[v]
            x = [d["dw"] if d["dw"] > 0 else ZERO_X for d in c]
            ax.semilogx(x, [d[w]["beta"] for d in c], ls=ls, marker=mk, ms=3.5, color=col, label=lab)
        tgt = t1["sequences"]["distinct"]["beta"][w]
        ax.axhline(tgt, color=INK, lw=1, ls=":")
        ax.text(1.5e2, tgt + 0.015, f"literature β = {tgt:.3f}", fontsize=7.5, color=INK2, ha="center")
        ax.set_xticks([ZERO_X, 1e-2, 1e-1, 1, 10, 100, 1000], ["0", "0.01", "0.1", "1", "10", "100", "1000"])
        ax.set_ylim(0, 1.0)
        ax.set_xlabel("reinforcement δw")
        ax.set_ylabel("Heaps' exponent β (mean of 50 walks)")
        ax.set_title(title)
    axes[0].legend(loc="lower left", fontsize=7.5)
    c = axes[2]
    for v in ["uniform/earliest", "restart/earliest"]:
        col, mk, ls, lab = STYLE[v]
        x = [d["dw"] if d["dw"] > 0 else ZERO_X for d in curves[v]]
        c.semilogx(x, [d["teleport_share"] for d in curves[v]], ls=ls, marker=mk, ms=3.5, color=col, label=lab)
    c.set_xticks([ZERO_X, 1e-2, 1e-1, 1, 10, 100, 1000], ["0", "0.01", "0.1", "1", "10", "100", "1000"])
    c.set_ylim(0, 0.45)
    c.set_xlabel("reinforcement δw")
    c.set_ylabel("share of steps that are teleports")
    c.set_title("(c) Reinforcement keeps the walker off sinks")
    c.legend(loc="upper right", fontsize=7.5)
    fig.suptitle(f"β(δw) on the directed claim multigraph, distinct sequence, T = {T:,}",
                 color=INK2, fontsize=9, y=1.02)
    fig.tight_layout()
    save(fig, "fig1_beta_dw.png")


def fig_heaps():
    t1, fit, wfit = dg.load_json("table1"), dg.load_json("fit"), wload("fit")
    S = np.array(t1["sequences"]["distinct"]["S"])
    t = np.arange(1, len(S) + 1)
    f = fit["uniform/earliest/distinct/early"]
    fig, ax = plt.subplots(figsize=(6, 4.2))
    ax.loglog(t, S, color=INK, label=f"literature (β = {t1['sequences']['distinct']['beta']['full']:.2f})")
    for key, src, v, lab in [("uniform/earliest/distinct/rw", fit, "uniform/earliest", "δw = 0"),
                             ("restart/earliest/distinct/rw", fit, "restart/earliest", "δw = 0"),
                             ("weighted/earliest/distinct/rw", wfit, "undirected", "δw = 0")]:
        col, _, ls, name = STYLE[v]
        ax.loglog(t, src[key]["S_mean"], color=col, ls=ls, lw=1.6, label=f"{name}, {lab}")
    ax.loglog(t, f["S_mean"], color=BLUE, ls=":", lw=1.8,
              label=f"directed, uniform teleport, δw* = {f['dw']:.2f}")
    ax.axhline(t1["substrate"]["reachable_from_start"], color=ORANGE, lw=0.8, ls=":")
    ax.text(1.2, t1["substrate"]["reachable_from_start"] * 1.1,
            f"{t1['substrate']['reachable_from_start']} concepts reachable from SRC", fontsize=7.5, color=ORANGE)
    ax.axvline(1000, color=NEUTRAL, lw=1, ls=":")
    ax.set_xlabel("t (concept tokens / walk steps)")
    ax.set_ylabel("S(t), distinct concepts")
    ax.set_title("Heaps' law: literature vs directed walks")
    ax.legend(loc="lower right", fontsize=7)
    save(fig, "fig2_heaps.png")


def fig_frozen():
    fz, wfz = dg.load_json("frozen"), wload("frozen")
    Ls = np.array(fz["lengths"], dtype=float)
    x = np.where(Ls == 0, 0.4, Ls)
    ticks = ([0.4, 1, 10, 100, 1000, 10000], ["start\nonly", "1", "10", "100", "1k", "10k"])
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.3), gridspec_kw={"width_ratios": [1.3, 1]})
    a = axes[0]
    series = [(fz["pooled"]["sweep"]["1y/uniform"], BLUE, "o", "-", "directed, uniform teleport, start: year t"),
              (fz["pooled"]["sweep"]["3y/uniform"], AQUA, "^", "-", "directed, uniform teleport, start: years t−2…t"),
              (fz["pooled"]["sweep"]["3y/restart"], ORANGE, "s", "-", "directed, restart to start, years t−2…t"),
              ([{"d_mean": r["d_mean"], "lo": r["d_lo"], "hi": r["d_hi"]}
                for r in wfz["length_sweep_exact_pooled"]["1y"]], NEUTRAL, "", "--", "undirected weighted, start: year t")]
    for rows, col, mk, ls, lab in series:
        a.fill_between(x, [r["lo"] for r in rows], [r["hi"] for r in rows], color=col, alpha=0.10, lw=0)
        a.semilogx(x, [r["d_mean"] for r in rows], ls=ls, marker=mk, color=col, ms=4, label=lab)
    a.axhline(0, color=INK, lw=1, ls=":")
    a.text(0.45, 0.004, "= strength", fontsize=7.5, color=INK2)
    a.set_xticks(*ticks)
    a.set_xlabel("walk length L (steps)")
    a.set_ylabel("AUC − strength's AUC (pooled, 95% CI)")
    a.set_title("(a) Frozen-graph test vs walk length (δw = 0, exact)")
    a.legend(loc="lower right", fontsize=7.5)

    b = axes[1]
    P = fz["pooled"]["predictors"]
    names = ["strength", "in-strength", "out-strength", "stationary (uniform)"]
    labs = ["strength\n(in + out)", "in-strength", "out-strength", "directed walk,\nlong run"]
    xx = np.arange(len(names))
    for off, k, col, lab in [(-0.2, "auc_upstream", ORANGE, "upstream entry (known → new)"),
                             (0.2, "auc_downstream", BLUE, "downstream entry (new → known)")]:
        b.bar(xx + off, [P[n][k] for n in names], width=0.38, color=col, label=lab)
        for xi, n in zip(xx, names):
            b.text(xi + off, P[n][k] + 0.005, f"{P[n][k]:.2f}", ha="center", fontsize=7, color=INK2)
    b.axhline(0.5, color=INK, lw=1, ls=":")
    b.set_xticks(xx, labs)
    b.set_ylim(0.45, 0.75)
    b.set_ylabel("AUC (mean of 3 cutoffs)")
    b.set_title("(b) Direction of attachment")
    b.legend(loc="upper right", fontsize=7.5)
    b.grid(axis="x", visible=False)
    fig.suptitle("Where new concepts attach (graph frozen at 2005 / 2010 / 2015, next 5 years)",
                 color=INK2, fontsize=9, y=1.02)
    fig.tight_layout()
    save(fig, "fig3_frozen.png")


def fig_recent():
    t1, fit, rf, fz = dg.load_json("table1"), dg.load_json("fit"), dg.load_json("recent_fit"), dg.load_json("frozen")
    Ws = ["10", "30", "100", "300", "1000", "all"]
    xw = np.arange(len(Ws))
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.3), gridspec_kw={"width_ratios": [1, 1.1, 1.3]})
    a = axes[0]
    for w, mk, ls, lab in [("early", "o", "-", "early window t ≤ 1000"), ("full", "s", "--", "full curve")]:
        a.plot(xw, [rf[f"W={W}/distinct/rw"]["beta"][w]["beta"] for W in Ws], ls=ls, marker=mk, color=AQUA,
               label=f"teleport to own last W tokens, {lab}")
    for key, col, lab in [("uniform/earliest", BLUE, "uniform teleport"), ("restart/earliest", ORANGE, "restart at SRC")]:
        a.axhline(fit[f"{key}/distinct/rw"]["beta"]["early"]["beta"], color=col, lw=1.2, ls="-")
        a.text(len(Ws) - 1, fit[f"{key}/distinct/rw"]["beta"]["early"]["beta"] + 0.012, f"{lab} (early)",
               color=col, fontsize=7.5, ha="right")
    tgt = t1["sequences"]["distinct"]["beta"]["early"]
    a.axhline(tgt, color=INK, lw=1, ls=":")
    a.text(0, tgt + 0.012, f"literature, early β = {tgt:.3f}", fontsize=7.5, color=INK2)
    a.set_xticks(xw, ["10", "30", "100", "300", "1000", "all"])
    a.set_ylim(0.2, 1.0)
    a.set_xlabel("memory window W (tokens)")
    a.set_ylabel("Heaps' exponent β at δw = 0 (500 walks)")
    a.set_title("(a) Teleport to recently visited concepts")
    a.legend(loc="lower right", fontsize=7.5)

    b = axes[1]
    S = np.array(t1["sequences"]["distinct"]["S"])
    t = np.arange(1, len(S) + 1)
    b.loglog(t, S, color=INK, label="literature")
    b.loglog(t, fit["uniform/earliest/distinct/rw"]["S_mean"], color=BLUE, lw=1.5, label="uniform teleport")
    for W, ls in [("30", ":"), ("100", "-."), ("all", "--")]:
        b.loglog(t, rf[f"W={W}/distinct/rw"]["S_mean"], color=AQUA, ls=ls, lw=1.6,
                 label=f"recent teleport, W = {W}")
    b.loglog(t, fit["restart/earliest/distinct/rw"]["S_mean"], color=ORANGE, lw=1.5, label="restart at SRC")
    b.axhline(t1["substrate"]["reachable_from_start"], color=NEUTRAL, lw=0.8, ls=":")
    b.text(1.2, t1["substrate"]["reachable_from_start"] * 1.12, "reachable from SRC (819)", fontsize=7.5, color=INK2)
    b.set_xlabel("t (tokens / steps)")
    b.set_ylabel("S(t), distinct concepts (δw = 0)")
    b.set_title("(b) Discovery curves")
    b.legend(loc="lower right", fontsize=7)

    c = axes[2]
    Ls = np.array(fz["lengths"], dtype=float)
    x = np.where(Ls == 0, 0.4, Ls)
    for key, col, mk, lab in [("1y/uniform", BLUE, "o", "uniform teleport"),
                              ("1y/recent3y", AQUA, "^", "teleport to last 3 years' concepts"),
                              ("1y/restart", ORANGE, "s", "teleport to year-t concepts (restart)")]:
        rows = fz["pooled"]["sweep"][key]
        c.fill_between(x, [r["lo"] for r in rows], [r["hi"] for r in rows], color=col, alpha=0.10, lw=0)
        c.semilogx(x, [r["d_mean"] for r in rows], marker=mk, color=col, ms=4, label=lab)
    c.axhline(0, color=INK, lw=1, ls=":")
    c.text(0.45, 0.004, "= strength", fontsize=7.5, color=INK2)
    c.set_xticks([0.4, 1, 10, 100, 1000, 10000], ["start\nonly", "1", "10", "100", "1k", "10k"])
    c.set_xlabel("walk length L (steps)")
    c.set_ylabel("AUC − strength's AUC (pooled, 95% CI)")
    c.set_title("(c) Frozen-graph test, start: year-t concepts")
    c.legend(loc="lower right", fontsize=7.5)
    fig.suptitle("Directed walk with teleport to recently active concepts "
                 "(a, b: the walk's own recent visits; c: the literature's recent concepts)",
                 color=INK2, fontsize=9, y=1.02)
    fig.tight_layout()
    save(fig, "fig4_recent.png")


if __name__ == "__main__":
    fig_beta_dw()
    fig_heaps()
    fig_frozen()
    fig_recent()
