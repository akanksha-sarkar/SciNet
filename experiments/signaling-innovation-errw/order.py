"""Does the fitted ERRW predict the *order* in which concepts first appear?

Heaps' law (run.py) only checks how many concepts have appeared by time t. Here each walk's
own discovery sequence is compared with the literature's, concept by concept. The setup is
the original model's: unit weights, a random start node, and the walk run for exactly the
literature's length (T = 4,471 tokens of the distinct sequence), at dw = 0 and at the dw*
fitted to the early-window beta (fit.json), on both substrates.

Literature order: rank of each substrate node's first appearance in the distinct sequence
(papers by year, then PMID; concepts in first-mention order within a paper).
Walk order: rank of first visit. A walk of T tokens finds only part of the graph; nodes it
never reaches share the last rank (tied).

Metrics (WALKS walks per setting):
  rho (single walk)     Spearman rho between the literature rank and one walk's rank, all nodes
  rho (expected order)  same with the walk rank averaged over walks
  rho (found only)      Spearman rho over the nodes a walk found, ranked among themselves
  overlap@n             |first n concepts of the literature ∩ first n found by the walk| / n
  baselines             rank by degree (ties random), random order
  partial rho           expected order vs literature, controlling for degree

Usage:  python3 order.py      (writes results/order.json)
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy import stats

import common
import errw
import run

WALKS = 200
OVERLAP_AT = [10, 30, 100, 300, 600]


def literature_rank(labels) -> np.ndarray:
    idx = {v: i for i, v in enumerate(labels)}
    rank, r = np.full(len(labels), -1), 0
    for x in common.sequence("distinct"):
        i = idx.get(x)
        if i is not None and rank[i] < 0:
            rank[i], r = r, r + 1
    assert (rank >= 0).all()
    return rank


def first_visit_rank(path, n) -> tuple[np.ndarray, int]:
    """Rank of first visit per node (unfound = number found, i.e. tied last), and S(T)."""
    rank = np.full(n, -1)
    r = 0
    for x in path:
        if rank[x] < 0:
            rank[x], r = r, r + 1
    rank[rank < 0] = r
    return rank, r


def overlap(lit, rank, found, ns) -> dict:
    """|first n of literature ∩ first n of the walk| / n, for n <= found."""
    out = {}
    for n in ns:
        if n <= found:
            out[n] = float(np.sum((lit < n) & (rank < n)) / n)
    return out


def _walks(args):
    name, dw, seed = args
    labels, edges = run.substrates()[name]
    g = errw.Graph(len(labels), edges)
    lit = literature_rank(labels)
    T = len(common.sequence("distinct"))
    rng = np.random.default_rng(seed)
    ranks, found, rho, rho_found, ov = [], [], [], [], []
    for _ in range(WALKS):
        rank, S = first_visit_rank(errw.walk(g, T - 1, dw, rng), g.n)
        ranks.append(rank)
        found.append(S)
        rho.append(stats.spearmanr(lit, rank)[0])
        m = rank < S
        rho_found.append(stats.spearmanr(lit[m], rank[m])[0])
        ov.append(overlap(lit, rank, S, OVERLAP_AT))
    return name, dw, np.array(ranks), found, rho, rho_found, ov


def summary(lit, ranks, found, rho, rho_found, ov, degree) -> dict:
    mean_rank = ranks.mean(axis=0)
    Z = np.column_stack([np.ones(len(lit)), stats.rankdata(-degree)])
    res = [stats.rankdata(v) - Z @ np.linalg.lstsq(Z, stats.rankdata(v), rcond=None)[0] for v in (lit, mean_rank)]
    return {
        "found_mean": float(np.mean(found)),
        "rho_single": float(np.mean(rho)), "rho_single_sd": float(np.std(rho)),
        "rho_expected": float(stats.spearmanr(lit, mean_rank)[0]),
        "rho_found_only": float(np.mean(rho_found)), "rho_found_only_sd": float(np.std(rho_found)),
        "partial_rho_given_degree": float(np.corrcoef(*res)[0, 1]),
        "overlap_at": {n: float(np.mean([o[n] for o in ov if n in o])) for n in OVERLAP_AT
                       if any(n in o for o in ov)},
    }


def main():
    fit = run.load("fit")
    subs = run.substrates()
    settings = [(name, dw) for name in subs                     # dw* is None when the
                for dw in (0.0, fit[f"{name}/distinct/early"]["dw"])  # target beta is out of
                if dw is not None]                                    # the sweep's range
    out = {"T": len(common.sequence("distinct")), "walks": WALKS, "results": {}}
    with ProcessPoolExecutor() as ex:
        for name, dw, ranks, found, rho, rho_found, ov in ex.map(
                _walks, [(name, dw, 100 + k) for k, (name, dw) in enumerate(settings)]):
            labels, edges = subs[name]
            lit = literature_rank(labels)
            degree = np.bincount(np.array(edges).ravel(), minlength=len(labels)).astype(float)
            out["results"][f"{name}/dw={dw:.4g}"] = summary(lit, ranks, found, rho, rho_found, ov, degree) | {
                "substrate": name, "dw": dw, "N": len(labels)}
    rng = np.random.default_rng(5)
    for name, (labels, edges) in subs.items():
        lit = literature_rank(labels)
        n = len(labels)
        degree = np.bincount(np.array(edges).ravel(), minlength=n).astype(float)
        for bname, score in [("degree", -degree), ("random", np.zeros(n))]:
            rows = []
            for _ in range(100):
                rank = np.empty(n, dtype=int)
                rank[np.lexsort((rng.random(n), score))] = np.arange(n)
                rows.append((stats.spearmanr(lit, rank)[0], overlap(lit, rank, n, OVERLAP_AT)))
            out["results"][f"{name}/{bname}"] = {
                "substrate": name, "N": n, "rho_single": float(np.mean([r for r, _ in rows])),
                "overlap_at": {k: float(np.mean([o[k] for _, o in rows])) for k in OVERLAP_AT if k in rows[0][1]}}
    for key, r in out["results"].items():
        extra = (f"  found {r['found_mean']:6.0f}/{r['N']}  rho expected {r['rho_expected']:+.3f}  "
                 f"rho found-only {r['rho_found_only']:+.3f}±{r['rho_found_only_sd']:.3f}  "
                 f"partial|degree {r['partial_rho_given_degree']:+.3f}") if "found_mean" in r else ""
        print(f"{key:28s} rho single {r['rho_single']:+.3f}{extra}  overlap@" +
              " ".join(f"{k}={v:.2f}" for k, v in r["overlap_at"].items()))
    common.save_json("order.json", out)


if __name__ == "__main__":
    main()
