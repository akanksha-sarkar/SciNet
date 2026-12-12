"""ERRW with heterogeneous initial edge weights and an optional fixed start node.

Same dynamics as the base errw.walk (paper Eqs. 1-2) except that w_ij starts at w0_ij
instead of 1: a walker at i steps to j with probability w_ij / sum_l w_il, then
w_ij <- w_ij + dw. With all w0 = 1 and start=None this is exactly the base model.
"""
from __future__ import annotations

import numpy as np

from substrate import base  # noqa: F401  (puts the base experiment on sys.path)
import errw


class WGraph(errw.Graph):
    """errw.Graph plus per-node initial weights aligned with g.nbr."""

    def __init__(self, n: int, wedges):
        super().__init__(n, [(a, b) for a, b, _ in wedges])
        pos = [{v: k for k, v in enumerate(x)} for x in self.nbr]
        self.w0 = [np.zeros(len(x)) for x in self.nbr]
        for a, b, w in wedges:
            self.w0[a][pos[a][b]] = w
            self.w0[b][pos[b][a]] = w

    @property
    def strengths(self) -> np.ndarray:
        return np.array([x.sum() for x in self.w0])


def walk(g: WGraph, T: int, dw: float, rng: np.random.Generator, start: int | None = None) -> np.ndarray:
    """Return the T+1 visited nodes (including the start) of one realisation."""
    w = [x.copy() for x in g.w0]
    tot = g.strengths.astype(float)
    i = int(rng.integers(g.n)) if start is None else start
    out = np.empty(T + 1, dtype=np.int64)
    out[0] = i
    u = rng.random(T)
    for t in range(T):
        wi = w[i]
        k = min(int(np.searchsorted(np.cumsum(wi), u[t] * tot[i], side="right")), len(wi) - 1)
        j = int(g.nbr[i][k])
        wi[k] += dw
        w[j][g.rev[i][k]] += dw
        tot[i] += dw
        tot[j] += dw
        out[t + 1] = i = j
    return out


def cover_order(g: WGraph, reps: int, rng: np.random.Generator, start: int | None = None,
                max_steps: int = 5_000_000) -> np.ndarray:
    """Discovery rank of every node for `reps` unreinforced (dw = 0) walks run until each
    has visited all nodes: out[r, v] = number of distinct nodes walk r had visited before
    first reaching v (the start has rank 0). Walks run in parallel; with dw = 0 the
    transition probabilities are fixed, so one global cumulative-weight array serves all
    of them. Nodes not reached within max_steps get rank n."""
    sizes = np.array([len(x) for x in g.nbr])
    indptr = np.concatenate([[0], np.cumsum(sizes)])
    nbr, w = np.concatenate(g.nbr), np.concatenate(g.w0)
    cw = np.cumsum(w)
    lo = np.concatenate([[0.0], cw])[indptr[:-1]]  # cumulative weight before each node's block
    strength = np.add.reduceat(w, indptr[:-1])  # every LCC node has >= 1 neighbour
    ar = np.arange(reps)
    pos = rng.integers(g.n, size=reps) if start is None else np.full(reps, start)
    rank = np.full((reps, g.n), g.n, dtype=np.int64)
    rank[ar, pos] = 0
    cnt = np.ones(reps, dtype=np.int64)
    for _ in range(max_steps):
        if cnt.min() == g.n:
            break
        k = np.searchsorted(cw, lo[pos] + rng.random(reps) * strength[pos], side="right")
        pos = nbr[np.clip(k, indptr[pos], indptr[pos + 1] - 1)]
        new = rank[ar, pos] == g.n
        rank[ar[new], pos[new]] = cnt[new]
        cnt += new
    return rank


def simulate(g: WGraph, T: int, dw: float, reps: int, seed: int, start: int | None = None):
    """Mean S(t) over `reps` walks and the per-walk S(t) curves (t = 1..T), where S(t)
    counts distinct nodes among the first t visited, start included, so a walk is scored
    on exactly as many tokens as the literature sequence (S(1) = 1 for both).

    The base errw.simulate uses heaps_curve(walk(T))[1:], i.e. t+1 nodes at time t. That
    extra token inflates S at small t and lowers the fitted beta by ~0.02."""
    rng = np.random.default_rng(seed)
    curves = np.array([errw.heaps_curve(walk(g, T - 1, dw, rng, start)) for _ in range(reps)],
                      dtype=float)
    return curves.mean(axis=0), curves
