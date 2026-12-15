"""Directed multigraph ERRW: the claim graph exactly as extracted, walked along claim direction.

Substrate: every KG edge (subject -> object) is its own directed edge with initial weight 1,
so a pair stated by 5 claims has 5 parallel edges, and A -> B does not imply B -> A. All
1,982 concepts are kept (not just the largest component), because teleportation can reach
any of them. Self-loops (33 KG edges, e.g. autophosphorylation) are dropped as in the other
variants: a step along one never reaches a new concept.

Dynamics: a walker at i picks one of i's out-edges with probability proportional to its
weight; the traversed edge (that copy, in that direction only) gains dw. A sink is a node
the walk can never leave: one with no out-edge, or more generally any node of a closed
strongly connected component (no edge leaves it). On the full graph every closed component
is a single node (731 sinks); frozen graphs can have closed pairs (2005: CBL <-> SYK,
NLRP1 <-> PYCARD) that would otherwise trap the walk forever. The next step from a sink is
a forced teleport, which reinforces nothing:
  uniform   jump to a uniformly random concept (all 1,982 reachable)
  restart   jump back to the walk's own start node (only nodes reachable from it)
  recent    jump to a concept the walk visited among its last W tokens (recent.py)
A teleport landing is a token like any other step.

Reinforcing one copy of a parallel edge is the same as reinforcing the pair: the step
probability to j depends only on the summed weight of the i -> j copies.

Shared code: the base experiment's sequences, Heaps' fitter and correlation measures
(errw, correlations, common), and the weighted variant's stage helpers (`wrun`) and
frozen-graph tools (`wfrozen`), loaded from their directories.
"""
from __future__ import annotations

import importlib.util
import json
import os
import sys

import networkx as nx
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WEIGHTED_DIR = os.path.abspath(os.path.join(HERE, "..", "signaling-innovation-errw-weighted"))
sys.path.append(WEIGHTED_DIR)            # appended: this directory's modules shadow its run/plots

import substrate as wsub                 # noqa: E402  weighted variant (puts the base dir on the path)
import errw                              # noqa: E402  base: heaps_curve, fit_beta
import frozen as wfrozen                 # noqa: E402  weighted: papers, window_targets, auc, ...

base = wsub.base


def _load(name: str, path: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


wrun = _load("wrun", os.path.join(WEIGHTED_DIR, "run.py"))   # betas, invert, corr_block, order helpers

RESULTS = base.outdir(HERE, "results")      # results/domains/<d>/ for non-signaling domains
FIGURES = base.outdir(HERE, "figures")
TELEPORTS = ["uniform", "restart"]


# ---------------------------------------------------------------- substrate

def claim_edges() -> tuple[list[str], list[tuple[int, int]], int]:
    """(labels of all concepts, directed edges (i, j) one per KG edge, number of dropped
    self-loops)."""
    raw = [json.loads(line) for line in open(base.EDGES)]
    labels = sorted({x for e in raw for x in (e["subject"], e["object"])})
    idx = {v: i for i, v in enumerate(labels)}
    edges = [(idx[e["subject"]], idx[e["object"]]) for e in raw if e["subject"] != e["object"]]
    return labels, edges, len(raw) - len(edges)


def earliest_start(labels) -> tuple[str, str]:
    return wsub.earliest_start(labels)


class DGraph:
    """Out-edge lists with one entry per parallel edge."""

    def __init__(self, n: int, edges):
        outs = [[] for _ in range(n)]
        for a, b in edges:
            outs[a].append(b)
        self.n = n
        self.out = [np.array(x, dtype=np.int64) for x in outs]
        self.outdeg = np.array([len(x) for x in outs])
        self.indeg = np.bincount(np.array([b for _, b in edges], dtype=np.int64), minlength=n)
        self.sink = self.outdeg == 0                 # no out-edge, or in a closed SCC (below)
        D = nx.DiGraph()
        D.add_nodes_from(range(n))
        D.add_edges_from(edges)
        C = nx.condensation(D)
        for c in C:
            if C.out_degree(c) == 0:
                self.sink[list(C.nodes[c]["members"])] = True

    @property
    def strengths(self) -> np.ndarray:
        """Claim edges touching each node, either direction (the undirected strength)."""
        return (self.outdeg + self.indeg).astype(float)


# ---------------------------------------------------------------- walks

RECENT_TRIES = 50


def walk(g: DGraph, T: int, dw: float, rng: np.random.Generator, start: int | None = None,
         teleport: str = "uniform", count: bool = False, window: int | None = None):
    """T+1 visited nodes (start included). With count=True also the number of teleports.

    teleport="recent": jump to the concept at a uniformly random position among the walk's
    last `window` tokens (None = its whole history), so a concept is weighted by how often
    it was visited recently. Tokens that are sinks are skipped (landing on one would force
    another teleport at once), by rejection sampling; if none of RECENT_TRIES draws is a
    non-sink, the walk restarts at its start node. Every such target was reached before, so
    the walk never leaves the set reachable from its start."""
    w = [np.ones(len(x)) for x in g.out]
    tot = g.outdeg.astype(float)
    i0 = int(rng.integers(g.n)) if start is None else start
    i = i0
    out = np.empty(T + 1, dtype=np.int64)
    out[0] = i
    u = rng.random(T)
    tele = 0
    for t in range(T):
        if g.sink[i]:
            if teleport == "uniform":
                j = int(rng.integers(g.n))
            elif teleport == "restart":
                j = i0
            else:
                lo = 0 if window is None else max(0, t + 1 - window)
                j = i0
                for p in rng.integers(lo, t + 1, size=RECENT_TRIES):
                    if not g.sink[out[p]]:
                        j = int(out[p])
                        break
            tele += 1
        else:
            wi = w[i]
            if dw == 0:          # all weights 1: same pick as the cumsum search, faster
                k = int(u[t] * len(wi))
            else:
                k = min(int(np.searchsorted(np.cumsum(wi), u[t] * tot[i], side="right")), len(wi) - 1)
                wi[k] += dw
                tot[i] += dw
            j = int(g.out[i][k])
        out[t + 1] = i = j
    return (out, tele) if count else out


def simulate(g: DGraph, T: int, dw: float, reps: int, seed: int, start: int | None = None,
             teleport: str = "uniform", window: int | None = None):
    """Mean S(t), per-walk S(t) (t = 1..T tokens, start included) and mean teleport share."""
    rng = np.random.default_rng(seed)
    curves, tele = [], []
    for _ in range(reps):
        path, k = walk(g, T - 1, dw, rng, start, teleport, count=True, window=window)
        curves.append(errw.heaps_curve(path))
        tele.append(k / (T - 1))
    curves = np.array(curves, dtype=float)
    return curves.mean(axis=0), curves, float(np.mean(tele))


def cover_order(g: DGraph, reps: int, rng: np.random.Generator, start: int | None = None,
                max_steps: int = 5_000_000) -> np.ndarray:
    """Discovery rank of every node for `reps` dw = 0 walks with uniform teleport, run in
    parallel until each has visited all nodes (rank = distinct nodes seen before it)."""
    indptr = np.concatenate([[0], np.cumsum(g.outdeg)])
    flat = np.concatenate(g.out)
    ar = np.arange(reps)
    pos = rng.integers(g.n, size=reps) if start is None else np.full(reps, start)
    rank = np.full((reps, g.n), g.n, dtype=np.int64)
    rank[ar, pos] = 0
    cnt = np.ones(reps, dtype=np.int64)
    for _ in range(max_steps):
        if cnt.min() == g.n:
            break
        d = g.outdeg[pos]
        k = np.minimum(indptr[pos] + (rng.random(reps) * d).astype(np.int64), len(flat) - 1)
        pos = np.where(g.sink[pos], rng.integers(g.n, size=reps), flat[k])
        new = rank[ar, pos] == g.n
        rank[ar[new], pos[new]] = cnt[new]
        cnt += new
    return rank


def transition_T(g: DGraph, teleport: str, start: int | None):
    """(P^T as a sparse matrix over the non-sink rows, sink mask, teleport vector) for the
    dw = 0 chain: p_{t+1} = P^T p_t + (sink mass) * tele."""
    from scipy import sparse
    rows = np.repeat(np.arange(g.n), g.outdeg)
    cols = np.concatenate(g.out)
    keep = ~g.sink[rows]                        # a sink's mass goes to the teleport instead
    vals = 1.0 / g.outdeg[rows[keep]]
    PT = sparse.csr_matrix((vals, (cols[keep], rows[keep])), shape=(g.n, g.n))
    if teleport == "uniform":
        tele = np.full(g.n, 1.0 / g.n)
    else:
        tele = np.zeros(g.n)
        tele[start] = 1.0
    return PT, g.sink, tele


def step_dist(PT, sink, tele, p):
    return PT @ p + p[sink].sum() * tele


def stationary(g: DGraph, teleport: str = "uniform", start: int | None = None, iters: int = 5000) -> np.ndarray:
    PT, sink, tele = transition_T(g, teleport, start)
    p = np.full(g.n, 1.0 / g.n) if teleport == "uniform" else tele.copy()
    for _ in range(iters):
        p = step_dist(PT, sink, tele, p)
    return p


# ---------------------------------------------------------------- io

def save_json(name: str, obj) -> str:
    os.makedirs(RESULTS, exist_ok=True)
    path = os.path.join(RESULTS, name)
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
    return path


def load_json(name: str):
    return json.load(open(os.path.join(RESULTS, f"{name}.json")))
