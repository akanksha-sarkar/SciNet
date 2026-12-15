"""Heaps' law curves at the best-fitting reinforcement, no teleportation (p = 0).

For each walk (co-occurrence ERRW, weighted claim-graph walk) on one domain:
  1. sweep dw over DW_GRID (negative values weaken used edges, as in negative.py), REPS walks
     of T tokens each; early-window beta of the mean curve;
  2. pick dw: if beta crosses the literature's early-window beta, the crossing nearest
     dw = 0 (linear interpolation between grid neighbours); otherwise the grid dw whose
     beta is closest to the literature's ("best, no fit");
  3. run REPS fresh walks (new seed) at that dw, so the reported beta is not the winner of
     the sweep's noise; store the mean curve, its 10-90% band, and beta.

    SCINET_DOMAIN=<domain> python3 best_fit.py        # results/<domain>/best_fit.json
    python3 best_fit.py plot                          # figures/fig2_heaps_best_fit_{cooccurrence,claim}.png
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DOMAINS = ["signaling", "immunology", "moire-materials", "llm-post-training", "arxivdigestables"]
DW_GRID = [-10, -3, -1, -0.3, -0.1, -0.03, -0.01, 0, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 20, 30, 50, 100, 300]
REPS = 200
SUBSTRATES = ["cooccurrence", "claim"]


def _curves(args):
    name, dw, T, seed = args
    import negative as ng
    _, g, start, _ = ng.tp.graph(name)
    rng = np.random.default_rng(seed)
    return np.array([ng.errw.heaps_curve(ng.walk(g, T - 1, dw, 0.0, rng, start)) for _ in range(REPS)],
                    dtype=float)


def compute():
    sys.path.insert(0, HERE)
    import negative as ng
    base, errw = ng.base, ng.errw
    seq = base.sequence("distinct")
    T, early = len(seq), base.early_t()
    S = errw.heaps_curve(seq).astype(float)
    target = errw.fit_beta(S, 10, early)
    ts = np.unique(np.geomspace(1, T, 200).astype(int))
    out = {"domain": base.DOMAIN, "T": T, "early_t": early, "reps": REPS, "t": ts.tolist(),
           "literature": {"S": S[ts - 1].tolist(), "beta": target, "beta_full": errw.fit_beta(S, 10, None)},
           "walks": {}}
    with ProcessPoolExecutor() as ex:
        tasks = [(n, dw, T, 3000 + k) for k, (n, dw) in enumerate((n, dw) for n in SUBSTRATES for dw in DW_GRID)]
        betas = [errw.fit_beta(c.mean(axis=0), 10, early) for c in ex.map(_curves, tasks, chunksize=1)]
        sweep = {n: betas[i * len(DW_GRID):(i + 1) * len(DW_GRID)] for i, n in enumerate(SUBSTRATES)}
        picks = {}
        for n in SUBSTRATES:
            b = sweep[n]
            cross = [x0 + (target - y0) / (y1 - y0) * (x1 - x0)
                     for x0, x1, y0, y1 in zip(DW_GRID, DW_GRID[1:], b, b[1:])
                     if (y0 - target) * (y1 - target) <= 0 and y0 != y1]
            if cross:
                picks[n] = (float(min(cross, key=abs)), True)
            else:
                picks[n] = (float(DW_GRID[int(np.argmin(np.abs(np.array(b) - target)))]), False)
        finals = list(ex.map(_curves, [(n, picks[n][0], T, 9000 + i) for i, n in enumerate(SUBSTRATES)]))
    for n, c in zip(SUBSTRATES, finals):
        m = c.mean(axis=0)
        dw, fit = picks[n]
        out["walks"][n] = {"dw": dw, "fit": fit,
                           "beta": errw.fit_beta(m, 10, early), "beta_full": errw.fit_beta(m, 10, None),
                           "beta_sd": float(np.std([errw.fit_beta(x, 10, early) for x in c])),
                           "S": m[ts - 1].tolist(), "S_lo": np.percentile(c, 10, axis=0)[ts - 1].tolist(),
                           "S_hi": np.percentile(c, 90, axis=0)[ts - 1].tolist(),
                           "sweep": {"dw": DW_GRID, "beta": sweep[n]}}
        print(f"{base.DOMAIN:20s} {n:13s} dw={dw:+.3g} {'fit' if fit else 'no fit'}  "
              f"beta={out['walks'][n]['beta']:.3f}  lit={target:.3f}", flush=True)
    path = os.path.join(HERE, "results", base.DOMAIN, "best_fit.json")
    with open(path, "w") as f:
        json.dump(out, f)


def fmt_dw(dw):
    return "0" if dw == 0 else f"{dw:+.3g}".replace("-", "−")


def plot():
    import matplotlib.pyplot as plt
    BLUE, ORANGE, INK, INK2, GRID, SURFACE = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df", "#ffffff"
    plt.rcParams.update({"font.size": 12.5, "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": SURFACE,
                         "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE})
    for n, name, c in [("cooccurrence", "co-occurrence graph", BLUE), ("claim", "claim graph", ORANGE)]:
        fig = plt.figure(figsize=(13, 8.4))
        gs = fig.add_gridspec(2, 6)
        axes = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[0, 4:6]),
                fig.add_subplot(gs[1, 1:3]), fig.add_subplot(gs[1, 3:5])]
        for k, (ax, d) in enumerate(zip(axes, DOMAINS)):
            r = json.load(open(os.path.join(HERE, "results", d, "best_fit.json")))
            t = np.array(r["t"])
            w = r["walks"][n]
            ax.plot(t, t, ls=":", color=GRID, lw=1.2, zorder=0)
            ax.axvspan(10, r["early_t"], color=GRID, alpha=0.35, lw=0, zorder=0)
            ax.plot(t, r["literature"]["S"], color=INK, lw=1.8, label=f"literature: β = {r['literature']['beta']:.3f}")
            ax.plot(t, w["S"], color=c, lw=1.6,
                    label=f"walk: β = {w['beta']:.3f}, δw = {fmt_dw(w['dw'])}")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(1, r["T"])
            ax.set_ylim(1, None)
            ax.grid(color=GRID, lw=0.6)
            ax.set_axisbelow(True)
            ax.set_title(f"{d}  (T = {r['T']:,})", loc="left", fontsize=13.5, color=INK)
            ax.legend(loc="upper left", fontsize=11.5, frameon=False, handlelength=1.4)
            ax.set_xlabel("tokens t")
            if k in (0, 3):
                ax.set_ylabel("distinct concepts S(t)")
        fig.tight_layout()
        os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
        fig.savefig(os.path.join(HERE, "figures", f"fig2_heaps_best_fit_{n}.png"), dpi=200)
        plt.close(fig)


if __name__ == "__main__":
    if sys.argv[1:] == ["plot"]:
        plot()
    elif sys.argv[1:] == ["all"]:
        for d in DOMAINS:
            subprocess.run([sys.executable, __file__], env={**os.environ, "SCINET_DOMAIN": d}, check=True)
        plot()
    else:
        compute()
