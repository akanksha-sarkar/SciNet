"""ERRW with negative reinforcement (dw < 0): each traversal weakens the edge.

The walks are the teleport experiment's two walks, on the full graphs with an LCC start
(innovation-errw-teleport/teleport.py):
  cooccurrence   unit initial weights, start uniform over the LCC
  claim          claim-multiplicity initial weights, start at the earliest paper's first
                 LCC concept
At each step, with probability p the walker teleports to a uniformly random concept;
otherwise it moves along an edge chosen in proportion to weight. The traversed edge
becomes w <- max(w + dw, W_FLOOR). Teleport jumps change no weight. A walk is T tokens
long, the literature's length.

With dw < 0 a used edge becomes less attractive than an unused one, so the walk is pushed
toward unexplored edges. Once |dw| >= the edge's weight, one traversal drops it to the
floor. W_FLOOR keeps every edge usable: a walker whose edges are all at the floor picks
uniformly among them. At p = 0 and dw >= 0 the walk is the original one.

Stages
  sweep   mean S(t) over REPS walks for every (p, dw) in P_GRID x DW_GRID; early-window
          and full beta (same fitter and windows as before), concepts found.
  fit     per (walk, p): the dw* at which the early-window beta crosses the literature's.
          Search from dw = 0 toward negative dw if the walk is too slow there, toward
          positive dw if it is too fast. Linear interpolation between grid points.
  order   discovery order of T-token walks at dw = 0, at the most negative dw, and at
          each dw*. Spearman rho with the literature's first-appearance order over the
          concepts found, vs the strength order of the same concepts (as in
          signaling-innovation-errw-first-visit).
  corr    burstiness (inter-event times and entropy vs loc/glob reshuffles, the base
          experiment's measures) of one walk at each fitted (walk, p, dw*), at dw = 0 and
          dw = -10 (p = 0), and of the literature.

    SCINET_DOMAIN=<domain> python3 negative.py [sweep] [fit] [order] [corr]
Output: results/<domain>/{sweep,fit,order,corr}.json
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(EXP, "innovation-errw-teleport"))
import teleport as tp   # noqa: E402  graphs (lru-cached), literature rank, starts

base, errw = tp.base, tp.errw
DOMAIN = base.DOMAIN
RESULTS = os.path.join(HERE, "results", DOMAIN)
W_FLOOR = 1e-3
P_GRID = [0.0, 0.01, 0.1]
DW_GRID = [-10.0, -3.0, -1.0, -0.3, -0.1, -0.03, -0.01, 0.0, 0.01, 0.1, 1.0, 10.0, 100.0]
REPS = 60
ORDER_WALKS = 100
SUBSTRATES = ["cooccurrence", "claim"]


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------- walk

def walk(g, T: int, dw: float, p: float, rng, start, floor: float = W_FLOOR) -> np.ndarray:
    """T + 1 visited nodes (start included)."""
    w = [x.copy() for x in g.w0]
    i = int(rng.choice(start)) if isinstance(start, np.ndarray) else start
    out = np.empty(T + 1, dtype=np.int64)
    out[0] = i
    u = rng.random(T)
    tele = rng.random(T) < p
    jump = rng.integers(g.n, size=T)
    for t in range(T):
        wi = w[i]
        if tele[t] or len(wi) == 0:
            j = int(jump[t])
        else:
            cs = np.cumsum(wi)
            k = min(int(np.searchsorted(cs, u[t] * cs[-1], side="right")), len(wi) - 1)
            j = int(g.nbr[i][k])
            if dw:
                new = max(wi[k] + dw, floor)
                wi[k] = new
                w[j][g.rev[i][k]] = new
        out[t + 1] = i = j
    return out


# ---------------------------------------------------------------- sweep

def _sweep(args):
    name, p, dw, T, seed = args
    _, g, start, lcc = tp.graph(name)
    rng = np.random.default_rng(seed)
    curves = np.array([errw.heaps_curve(walk(g, T - 1, dw, p, rng, start)) for _ in range(REPS)], dtype=float)
    mean = curves.mean(axis=0)
    early = base.early_t()
    return {"substrate": name, "p": p, "dw": dw,
            "early": {"beta": errw.fit_beta(mean, 10, early),
                      "beta_sd": float(np.std([errw.fit_beta(c, 10, early) for c in curves]))},
            "full": {"beta": errw.fit_beta(mean, 10, None)}, "found": float(mean[-1])}


def stage_sweep():
    T = len(base.sequence("distinct"))
    combos = [(n, p, dw) for n in SUBSTRATES for p in P_GRID for dw in DW_GRID]
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(_sweep, [(*c, T, 2000 + k) for k, c in enumerate(combos)], chunksize=1))
    info = {n: {"N": tp.graph(n)[1].n, "lcc": int(tp.graph(n)[3].sum())} for n in SUBSTRATES}
    save("sweep", {"T": T, "early_t": base.early_t(), "w_floor": W_FLOOR, "graphs": info, "rows": rows})


# ---------------------------------------------------------------- fit

def crossing(dws, betas, target):
    """dw* nearest 0 on the side where the curve moves toward target (None if never)."""
    i0 = dws.index(0.0)
    side = range(i0, 0, -1) if betas[i0] < target else range(i0, len(dws) - 1)
    step = -1 if betas[i0] < target else 1
    for i in side:
        a, b = i, i + step
        if (betas[a] - target) * (betas[b] - target) <= 0 and betas[a] != betas[b]:
            return float(dws[a] + (target - betas[a]) / (betas[b] - betas[a]) * (dws[b] - dws[a]))
    return None


def stage_fit():
    sw = load("sweep")
    S = errw.heaps_curve(base.sequence("distinct")).astype(float)
    target = errw.fit_beta(S, 10, base.early_t())
    out = {"target": target, "fits": {}}
    for n in SUBSTRATES:
        for p in P_GRID:
            r = sorted((x for x in sw["rows"] if x["substrate"] == n and x["p"] == p), key=lambda x: x["dw"])
            dws, b = [x["dw"] for x in r], [x["early"]["beta"] for x in r]
            out["fits"][f"{n}/p={p:g}"] = {"dw": crossing(dws, b, target), "beta_dw0": b[dws.index(0.0)],
                                           "beta_max": max(b), "dw_at_max": dws[int(np.argmax(b))],
                                           "beta_most_negative": b[0]}
    save("fit", out)
    print(f"  target {target:.3f}")
    for k, v in out["fits"].items():
        print(f"  {k:20s} beta(0)={v['beta_dw0']:.3f} max={v['beta_max']:.3f} at dw={v['dw_at_max']:g}  dw*={v['dw']}")


# ---------------------------------------------------------------- order

def _order(args):
    k, name, p, dw = args
    labels, g, start, _ = tp.graph(name)
    lit = tp.literature_rank(labels)
    T = len(base.sequence("distinct"))
    rng = np.random.default_rng(700 + k)
    rho, rho_s, found = [], [], []
    for _ in range(ORDER_WALKS):
        order = np.array(list(dict.fromkeys(walk(g, T - 1, dw, p, rng, start).tolist())))
        found.append(len(order))
        if len(order) < 3:
            continue
        rho.append(stats.spearmanr(np.arange(len(order)), lit[order])[0])
        sr = np.empty(len(order))
        sr[np.lexsort((rng.random(len(order)), -g.strengths[order]))] = np.arange(len(order))
        rho_s.append(stats.spearmanr(sr, lit[order])[0])
    d = np.array(rho) - np.array(rho_s)
    return {"substrate": name, "p": p, "dw": dw, "N": g.n, "found_mean": float(np.mean(found)),
            "rho": float(np.mean(rho)), "rho_sd": float(np.std(rho)),
            "rho_strength_same_set": float(np.mean(rho_s)), "rho_minus_strength": float(d.mean())}


def stage_order():
    fit = load("fit")
    settings = []
    for n in SUBSTRATES:
        for p in P_GRID:
            settings += [(n, p, 0.0), (n, p, DW_GRID[0])]
            dws = fit["fits"][f"{n}/p={p:g}"]["dw"]
            if dws is not None:
                settings.append((n, p, dws))
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(_order, [(k, *s) for k, s in enumerate(settings)], chunksize=1))
    save("order", {"tokens": len(base.sequence("distinct")), "walks": ORDER_WALKS, "rows": rows})
    for r in rows:
        print(f"  {r['substrate']:12s} p={r['p']:<5g} dw={r['dw']:<8.3g} found {r['found_mean']:6.0f}/{r['N']}"
              f"  rho={r['rho']:+.3f}  strength={r['rho_strength_same_set']:+.3f}")


# ---------------------------------------------------------------- corr

def stage_corr():
    brun = _load("base_run", os.path.join(EXP, "signaling-innovation-errw", "run.py"))
    fit = load("fit")
    rng = np.random.default_rng(42)
    data = base.sequence("distinct")
    out = {"data": brun.corr_block(data, rng)}
    for n in SUBSTRATES:
        labels, g, start, _ = tp.graph(n)
        for p in P_GRID:
            dws = fit["fits"][f"{n}/p={p:g}"]["dw"]
            for tag, dw in (("dw*", dws), ("dw=0", 0.0), ("dw=-10", DW_GRID[0])):
                if dw is None or (tag != "dw*" and p != 0.0):
                    continue
                seq = [labels[x] for x in walk(g, len(data) - 1, dw, p, rng, start)]
                out[f"{n}/p={p:g}/{tag}"] = brun.corr_block(seq, rng) | {"dw": dw}
    save("corr", out)
    for k, b in out.items():
        print(f"  {k:28s}", "  ".join(f"{m}: med dt={b[m]['interevent_median']:.0f} H={b[m]['entropy_mean']:.3f}"
                                      for m in ("real", "loc", "glob")))


# ---------------------------------------------------------------- io

def save(name, obj):
    os.makedirs(RESULTS, exist_ok=True)
    json.dump(obj, open(os.path.join(RESULTS, name + ".json"), "w"), indent=1)


def load(name):
    return json.load(open(os.path.join(RESULTS, name + ".json")))


if __name__ == "__main__":
    for s in sys.argv[1:] or ["sweep", "fit", "order", "corr"]:
        print(f"[{DOMAIN}] {s}")
        globals()[f"stage_{s}"]()
