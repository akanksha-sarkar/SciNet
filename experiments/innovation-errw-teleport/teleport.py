"""ERRW with uniform random teleportation, on the full graphs (all components).

The two walks are:
  cooccurrence   the original ERRW on the co-occurrence graph: every edge starts at
                 weight 1; starts at a uniformly random LCC node (as in the base
                 experiment).
  claim          the walk on the weighted claim graph: initial weights are claim
                 multiplicities; starts at the earliest paper's first concept that lies
                 in the LCC (as in the weighted experiment).
Both graphs now contain every concept, not only the largest connected component (LCC).
Because the starts are in the LCC, p = 0 is the original experiment.

At each step, with probability p the walker jumps to a node drawn uniformly from all
concepts; otherwise it takes an ERRW step (edge chosen ∝ weight, traversed edge += dw).
A node with no edges always teleports. Teleport jumps reinforce nothing. A walk of T
tokens is the start plus T - 1 moves; teleport landings count as tokens.

Stages
  sweep   mean S(t) over REPS walks of T tokens for every (p, dw) in P_GRID x DW_GRID;
          beta on the early and full windows (same fitter and windows as the base
          experiment), plus how many concepts are found and how many lie outside the LCC.
  fit     per p: dw* matching the literature's early-window beta (None if out of range);
          and at dw = 0, the p* that matches (log-linear interpolation in p).
  order   walks of T tokens, the literature's length: Spearman rho between first-visit order and
          literature first-appearance order over the concepts each walk found, vs the
          strength (claim) or degree (co-occurrence) order of the same concepts. Run at
          dw = 0 for every p, and at each fitted (p, dw*).

    SCINET_DOMAIN=<domain> python3 teleport.py [sweep] [fit] [order]   # default: all
    LENGTH_FACTOR=2 SCINET_DOMAIN=<domain> python3 teleport.py          # 2T-token walks -> *_2T.json

LENGTH_FACTOR = F makes every walk F x T tokens (sweep and order). The Heaps fit windows
are scaled by F: [10 F, early_t F] and [10 F, F T]. That is, F walk steps are compared
with one literature token; the literature's own windows stay [10, early_t] and [10, T].
(With unscaled windows the early-window beta could not change: the first T tokens of a
longer walk are distributed exactly like a T-token walk. That unscaled value is kept as
"early_unscaled" as a check.)
Output: results/<domain>/{sweep,fit,order}.json
"""
from __future__ import annotations

import json
from functools import lru_cache
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import networkx as nx
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(HERE)
sys.path.append(os.path.join(EXP, "signaling-innovation-errw-weighted"))
import substrate as wsub   # noqa: E402  (puts the base experiment directory on the path)
import werrw               # noqa: E402
import errw                # noqa: E402

base = wsub.base
DOMAIN = base.DOMAIN
RESULTS = os.path.join(HERE, "results", DOMAIN)
P_GRID = [0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 0.5, 1.0]   # 0.5, 1: reference
DW_GRID = [0.0] + np.geomspace(1e-2, 1e3, 11).round(6).tolist()
REPS = 60
ORDER_STEPS = None        # None: T - 1 steps, i.e. T tokens like the literature
LENGTH_FACTOR = float(os.environ.get("LENGTH_FACTOR", 1))   # walks of LENGTH_FACTOR x T tokens
SUFFIX = "" if LENGTH_FACTOR == 1 else f"_{LENGTH_FACTOR:g}T"    # output file suffix
ORDER_WALKS = 100
SUBSTRATES = ["cooccurrence", "claim"]


# ---------------------------------------------------------------- graphs and walk

@lru_cache(maxsize=None)
def graph(name: str):
    """(labels over all concepts, WGraph, start index or None, LCC node mask)."""
    labels = sorted(set(base.sequence("distinct")))
    idx = {v: i for i, v in enumerate(labels)}
    if name == "cooccurrence":
        wedges = [(idx[a], idx[b], 1.0) for a, b in base.cooccurrence_edges()]
    else:
        wedges = [(idx[a], idx[b], float(m)) for (a, b), m in wsub.multiplicities().items()]
    g = werrw.WGraph(len(labels), wedges)
    G = nx.Graph([(a, b) for a, b, _ in wedges])
    lcc = np.zeros(len(labels), bool)
    lcc[list(max(nx.connected_components(G), key=len))] = True
    # starts inside the LCC, as in the original experiments, so that p = 0 reproduces them
    # (starting in a 2-node component traps the walk until its first teleport)
    if name == "claim":
        start = next(idx[x] for _, ms in base.paper_concepts() for x in ms if lcc[idx[x]])
    else:
        start = np.flatnonzero(lcc)              # uniform over the LCC
    return labels, g, start, lcc


def walk(g, T: int, dw: float, p: float, rng, start=None) -> tuple[np.ndarray, int]:
    """T + 1 visited nodes (start included) and the number of teleports."""
    w = [x.copy() for x in g.w0]
    tot = g.strengths.astype(float)
    i = int(rng.choice(start)) if isinstance(start, np.ndarray) else start
    out = np.empty(T + 1, dtype=np.int64)
    out[0] = i
    u = rng.random(T)
    tele = rng.random(T) < p
    jump = rng.integers(g.n, size=T)
    n_tele = 0
    for t in range(T):
        wi = w[i]
        if tele[t] or len(wi) == 0:
            j = int(jump[t])
            n_tele += 1
        else:
            k = min(int(np.searchsorted(np.cumsum(wi), u[t] * tot[i], side="right")), len(wi) - 1)
            j = int(g.nbr[i][k])
            if dw:
                wi[k] += dw
                w[j][g.rev[i][k]] += dw
                tot[i] += dw
                tot[j] += dw
        out[t + 1] = i = j
    return out, n_tele


# ---------------------------------------------------------------- sweep

def _sweep(args):
    name, p, dw, T, seed = args
    _, g, start, lcc = graph(name)
    rng = np.random.default_rng(seed)
    curves, tele, out_lcc = [], [], []
    for _ in range(REPS):
        path, k = walk(g, T - 1, dw, p, rng, start)
        curves.append(errw.heaps_curve(path))
        tele.append(k / (T - 1))
        out_lcc.append(int((~lcc[np.unique(path)]).sum()))
    curves = np.array(curves, dtype=float)
    mean = curves.mean(axis=0)
    F = LENGTH_FACTOR
    lo, early = round(10 * F), round(base.early_t() * F)
    return {"substrate": name, "p": p, "dw": dw,
            "early": {"beta": errw.fit_beta(mean, lo, early),
                      "beta_sd": float(np.std([errw.fit_beta(c, lo, early) for c in curves]))},
            "full": {"beta": errw.fit_beta(mean, lo, None),
                     "beta_sd": float(np.std([errw.fit_beta(c, lo, None) for c in curves]))},
            "early_unscaled": errw.fit_beta(mean, 10, base.early_t()),
            "found": float(mean[-1]), "found_outside_lcc": float(np.mean(out_lcc)),
            "teleport_share": float(np.mean(tele))}


def stage_sweep():
    T = len(base.sequence("distinct"))
    Tw = round(LENGTH_FACTOR * T)
    tasks = [(name, p, dw, Tw, 1000 + k) for k, (name, p, dw) in enumerate(
        (n, p, dw) for n in SUBSTRATES for p in P_GRID for dw in DW_GRID)]
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(_sweep, tasks, chunksize=1))
    info = {}
    for name in SUBSTRATES:
        labels, g, start, lcc = graph(name)
        info[name] = {"N": g.n, "lcc": int(lcc.sum()), "isolated": int((g.degrees == 0).sum()),
                      "start": "uniform over LCC" if isinstance(start, np.ndarray) else labels[start]}
    save("sweep", {"T": T, "walk_tokens": Tw, "early_t": base.early_t(), "factor": LENGTH_FACTOR,
                   "walk_windows": {"early": [round(10 * LENGTH_FACTOR), round(base.early_t() * LENGTH_FACTOR)],
                                    "full": [round(10 * LENGTH_FACTOR), Tw]},
                   "graphs": info, "rows": rows})


# ---------------------------------------------------------------- fit

def log_interp(xs, ys, target):
    """x (> 0, log scale) where the piecewise curve first crosses target; None if never."""
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if (y0 - target) * (y1 - target) <= 0 and y0 != y1:
            return float(np.exp(np.log(x0) + (target - y0) / (y1 - y0) * (np.log(x1) - np.log(x0))))
    return None


def stage_fit():
    sw = load("sweep")
    seq = base.sequence("distinct")
    S = errw.heaps_curve(seq).astype(float)
    target = {"early": errw.fit_beta(S, 10, base.early_t()), "full": errw.fit_beta(S, 10, None)}
    out = {"target": target, "dw_star": {}, "p_star_dw0": {}}
    for name in SUBSTRATES:
        rows = [r for r in sw["rows"] if r["substrate"] == name]
        for p in P_GRID:
            cur = sorted((r for r in rows if r["p"] == p and r["dw"] > 0), key=lambda r: r["dw"])
            b = [r["early"]["beta"] for r in rows if r["p"] == p]
            b0 = next(r["early"]["beta"] for r in rows if r["p"] == p and r["dw"] == 0)
            dws = log_interp([r["dw"] for r in cur], [r["early"]["beta"] for r in cur], target["early"])
            below_grid = dws is None and b0 >= target["early"] >= cur[0]["early"]["beta"]
            out["dw_star"][f"{name}/p={p:g}"] = {
                "dw": cur[0]["dw"] / 2 if below_grid else dws,     # crossing in (0, first grid dw)
                "below_grid": bool(below_grid),
                "beta_dw0": next(r["early"]["beta"] for r in rows if r["p"] == p and r["dw"] == 0),
                "beta_min": min(b), "beta_max": max(b)}
        z = sorted((r for r in rows if r["dw"] == 0 and r["p"] > 0), key=lambda r: r["p"])
        out["p_star_dw0"][name] = log_interp([r["p"] for r in z], [r["early"]["beta"] for r in z],
                                             target["early"])
    save("fit", out)
    for k, v in out["dw_star"].items():
        print(f"  {k:24s} beta(dw=0)={v['beta_dw0']:.3f} range [{v['beta_min']:.3f}, {v['beta_max']:.3f}]"
              f" dw*={v['dw']}")
    print("  target", target, "p*(dw=0)", out["p_star_dw0"])


# ---------------------------------------------------------------- order

def literature_rank(labels) -> np.ndarray:
    first = {}
    for x in base.sequence("distinct"):
        first.setdefault(x, len(first))
    return np.array([first[v] for v in labels])


def _order(args):
    k, name, p, dw = args
    labels, g, start, _ = graph(name)
    lit = literature_rank(labels)
    strength = g.strengths
    rng = np.random.default_rng(500 + k)
    rho, rho_s, found = [], [], []
    for _ in range(ORDER_WALKS):
        steps = ORDER_STEPS or round(LENGTH_FACTOR * len(base.sequence("distinct"))) - 1
        path, _ = walk(g, steps, dw, p, rng, start)
        order = np.array(list(dict.fromkeys(path.tolist())))
        found.append(len(order))
        if len(order) < 3:
            continue
        rho.append(stats.spearmanr(np.arange(len(order)), lit[order])[0])
        sr = np.empty(len(order))
        sr[np.lexsort((rng.random(len(order)), -strength[order]))] = np.arange(len(order))
        rho_s.append(stats.spearmanr(sr, lit[order])[0])
    d = np.array(rho) - np.array(rho_s)
    return {"substrate": name, "p": p, "dw": dw, "N": g.n, "found_mean": float(np.mean(found)),
            "rho": float(np.mean(rho)), "rho_se": float(np.std(rho) / np.sqrt(len(rho))),
            "rho_strength_same_set": float(np.mean(rho_s)),
            "rho_minus_strength": float(d.mean()), "rho_minus_strength_se": float(d.std() / np.sqrt(len(d)))}


def stage_order():
    fit = load("fit")
    settings = [(n, p, 0.0) for n in SUBSTRATES for p in P_GRID]
    for key, v in fit["dw_star"].items():
        if v["dw"] is not None:
            n, p = key.split("/p=")
            settings.append((n, float(p), v["dw"]))
    for n, ps in fit["p_star_dw0"].items():
        if ps is not None:
            settings.append((n, ps, 0.0))
    with ProcessPoolExecutor() as ex:
        rows = list(ex.map(_order, [(k, *s) for k, s in enumerate(settings)], chunksize=1))
    steps = ORDER_STEPS or round(LENGTH_FACTOR * len(base.sequence("distinct"))) - 1
    save("order", {"steps": steps, "tokens": steps + 1, "factor": LENGTH_FACTOR, "walks": ORDER_WALKS, "rows": rows})
    for r in rows:
        print(f"  {r['substrate']:12s} p={r['p']:<8.4g} dw={r['dw']:<8.4g} found {r['found_mean']:7.0f}/{r['N']}"
              f"  rho={r['rho']:+.3f}  strength={r['rho_strength_same_set']:+.3f}")


# ---------------------------------------------------------------- io

def save(name, obj):
    os.makedirs(RESULTS, exist_ok=True)
    json.dump(obj, open(os.path.join(RESULTS, name + SUFFIX + ".json"), "w"), indent=1)


def load(name):
    return json.load(open(os.path.join(RESULTS, name + SUFFIX + ".json")))


if __name__ == "__main__":
    stages = sys.argv[1:] or ["sweep", "fit", "order"]
    for s in stages:
        print(f"[{DOMAIN}] {s}")
        globals()[f"stage_{s}"]()
