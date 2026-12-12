"""Leak-free (frozen-graph) test of the walk's discovery predictions.

The order comparison in run.py (stage `order`) walks on the graph built from all papers
through 2026. Concepts introduced early have had longer to accumulate edges there, so part
of the walk's agreement with the literature is the future leaking back through degree.

This script freezes the graph at a cutoff year t and uses only what was known by then:

  G_t      weighted claim graph from papers with year <= t (multiplicity weights, undirected,
           no self-loops, all components)
  K_t      concepts known at t = nodes of G_t
  window   papers with year in (t, t + HORIZON]

A concept first mentioned in the window does not exist in G_t, so no walk on G_t can
reach it. What can be tested without leakage is *where* new concepts attach. A new
concept u's entry points are the K_t concepts that the paper introducing u links to u by
a claim edge. New concepts with no such link (they attach only to other new concepts) are
counted but have no entry point.

Prediction: in the ERRW picture, the walker's position is the field's current focus, and
discoveries happen next to where it walks. So the walk starts where the literature is at
t (a uniformly random concept token from year-t papers), runs as many steps as the
literature produces concept tokens in the window, and scores each known node by its
expected visit count. Compared against graph-only and attention-only baselines computed on
G_t:
  strength, degree     preferential attachment (also the walk's long-run visit rate)
  recent attention     papers mentioning the concept in years t-2..t
  hops from focus      shortest-path distance from the nearest year-t concept (closer = higher)
  random

Metrics over K_t: AUC for "is an entry point", Spearman rho with the number of new concepts
entering via each node, and hit@k = share of anchored new concepts with an entry point
among the predictor's top-k nodes.

Usage:  python3 frozen.py      (writes results/frozen.json; plots.py draws fig6_frozen.png)
"""
from __future__ import annotations

import json
from collections import defaultdict

import networkx as nx
import numpy as np
from scipy import stats

import substrate as sub
import werrw

CUTOFFS = [2005, 2010, 2015]
HORIZON = 5
RECENT = 3          # years of "recent attention", t-2..t
REPS = 300
DWS = [0.0, 0.3, 3.0, 30.0]
HIT_K = [10, 25, 50, 100, 200]
N_BOOT = 1000


def papers() -> tuple[list[str], dict[str, int], dict[str, list[tuple[str, str]]]]:
    """Chronological paper keys, year per paper, and each paper's claim edges in order."""
    order = sub.base.paper_order()
    edges = defaultdict(list)
    for line in open(sub.base.EDGES):
        e = json.loads(line)
        pk = sub.base.paper_key(e["claim_id"])
        if pk in order:
            edges[pk].append((e["subject"], e["object"]))
    keys = sorted(edges, key=lambda k: order[k])
    return keys, {k: order[k][0] for k in keys}, edges


def concepts(es) -> list[str]:
    return list(dict.fromkeys(x for e in es for x in e))


def frozen_graph(keys, year, edges, t):
    """(labels, [(i, j, multiplicity)]) for papers with year <= t, all components."""
    mult = defaultdict(int)
    for k in keys:
        if year[k] <= t:
            for a, b in edges[k]:
                if a != b:
                    mult[(min(a, b), max(a, b))] += 1
    labels = sorted({x for e in mult for x in e})
    idx = {v: i for i, v in enumerate(labels)}
    return labels, [(idx[a], idx[b], float(m)) for (a, b), m in mult.items()]


def window_targets(keys, year, edges, t, idx):
    """Walk length (concept tokens in the window, distinct per paper), per-node count of
    new concepts entering through it, and each new concept's entry-point set (empty if
    it attaches to no K_t concept)."""
    seen = set(idx)
    count = np.zeros(len(idx))
    entries, tokens = [], 0
    for k in keys:
        if not (t < year[k] <= t + HORIZON):
            continue
        ms = concepts(edges[k])
        tokens += len(ms)
        for u in ms:
            if u in seen:
                continue
            ent = {idx[b] for a, b in edges[k] if a == u and b in idx} | \
                  {idx[a] for a, b in edges[k] if b == u and a in idx}
            entries.append(sorted(ent))
            for v in ent:
                count[v] += 1
        seen |= set(ms)
    return tokens, count, entries


def auc(score, positive) -> float:
    """Mann-Whitney AUC with tied scores counted as half."""
    r = stats.rankdata(score)
    n1, n0 = positive.sum(), (~positive).sum()
    return float((r[positive].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def hit_curve(score, entries, rng) -> np.ndarray:
    """out[k-1] = share of anchored new concepts with an entry point among the top-k
    nodes by score (ties broken at random)."""
    n = len(score)
    rank = np.empty(n, dtype=int)
    rank[np.lexsort((rng.random(n), -score))] = np.arange(n)
    best = np.array([min(rank[v] for v in ent) for ent in entries if ent])
    return np.cumsum(np.bincount(best, minlength=n)) / len(best)


def run_cutoff(t, keys, year, edges, rng) -> dict:
    labels, wedges = frozen_graph(keys, year, edges, t)
    idx = {v: i for i, v in enumerate(labels)}
    n = len(labels)
    g = werrw.WGraph(n, wedges)
    T, count, entries = window_targets(keys, year, edges, t, idx)
    positive = count > 0

    # the field's focus at t: concept tokens of year-t papers (distinct per paper)
    focus = [idx[x] for k in keys if year[k] == t for x in concepts(edges[k]) if x in idx]
    recent = np.zeros(n)
    for k in keys:
        if t - RECENT < year[k] <= t:
            for x in concepts(edges[k]):
                if x in idx:
                    recent[idx[x]] += 1
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from((a, b) for a, b, _ in wedges)
    dist = nx.multi_source_dijkstra_path_length(G, set(focus))
    hops = np.array([dist.get(i, np.inf) for i in range(n)])

    scores = {}
    for dw in DWS:
        visits = np.zeros(n)
        for _ in range(REPS):
            path = werrw.walk(g, T, dw, rng, start=int(rng.choice(focus)))
            visits += np.bincount(path, minlength=n)
        scores[f"walk δw={dw:g}"] = visits / REPS
    scores |= {"strength": g.strengths, "degree": g.degrees.astype(float),
               "recent attention": recent, "hops from focus": -hops,
               "random": rng.random(n)}

    out = {"t": t, "window": f"{t + 1}-{t + HORIZON}", "N_t": n, "K_t_edges": len(wedges),
           "walk_T": T, "focus_tokens": len(focus), "new_concepts": len(entries),
           "anchored": sum(1 for e in entries if e), "entry_points": int(positive.sum()),
           "predictors": {}}
    for name, s in scores.items():
        hc = hit_curve(s, entries, rng)
        out["predictors"][name] = {
            "auc": auc(s, positive),
            "rho_count": float(stats.spearmanr(s, count)[0]),
            "hit_at": {k: float(hc[k - 1]) for k in HIT_K},
            "hit_curve": hc.tolist(),
        }
    # paired bootstrap over nodes: AUC(predictor) - AUC(strength), 95% interval
    boot = {name: [] for name in scores if name != "strength"}
    for _ in range(N_BOOT):
        b = rng.integers(n, size=n)
        if positive[b].all() or not positive[b].any():
            continue
        base = auc(scores["strength"][b], positive[b])
        for name in boot:
            boot[name].append(auc(scores[name][b], positive[b]) - base)
    for name, d in boot.items():
        out["predictors"][name]["auc_minus_strength"] = {
            "mean": float(np.mean(d)), "lo": float(np.percentile(d, 2.5)),
            "hi": float(np.percentile(d, 97.5)), "draws": d}
    # how much of the walk's signal is the strength ordering vs the start location
    w0 = scores["walk δw=0"]
    out["rho_walk0_vs_strength"] = float(stats.spearmanr(w0, g.strengths)[0])
    out["rho_walk0_vs_recent"] = float(stats.spearmanr(w0, recent)[0])
    return out


def main():
    keys, year, edges = papers()
    rng = np.random.default_rng(2024)
    res = []
    for t in CUTOFFS:
        r = run_cutoff(t, keys, year, edges, rng)
        res.append(r)
        print(f"\nt = {t}  N_t = {r['N_t']}  walk T = {r['walk_T']}  new = {r['new_concepts']} "
              f"(anchored {r['anchored']})  entry points = {r['entry_points']}  "
              f"rho(walk0, strength) = {r['rho_walk0_vs_strength']:.2f}  "
              f"rho(walk0, recent) = {r['rho_walk0_vs_recent']:.2f}")
        for name, p in r["predictors"].items():
            d = p.get("auc_minus_strength")
            ci = f"  ΔAUC vs strength {d['mean']:+.3f} [{d['lo']:+.3f}, {d['hi']:+.3f}]" if d else ""
            print(f"  {name:18s} AUC {p['auc']:.3f}{ci}  rho {p['rho_count']:+.3f}  hit@" +
                  " ".join(f"{k}={v:.2f}" for k, v in p["hit_at"].items()))
    # pooled over cutoffs: mean of the per-cutoff differences (bootstrap draws paired by index)
    pooled = {}
    for name, d in res[0]["predictors"].items():
        if "auc_minus_strength" not in d:
            continue
        draws = [r["predictors"][name]["auc_minus_strength"]["draws"] for r in res]
        m = min(map(len, draws))
        avg = np.mean([x[:m] for x in draws], axis=0)
        pooled[name] = {"mean": float(np.mean([r["predictors"][name]["auc"] for r in res])
                                      - np.mean([r["predictors"]["strength"]["auc"] for r in res])),
                        "lo": float(np.percentile(avg, 2.5)), "hi": float(np.percentile(avg, 97.5))}
        print(f"pooled ΔAUC vs strength  {name:18s} {pooled[name]['mean']:+.3f} "
              f"[{pooled[name]['lo']:+.3f}, {pooled[name]['hi']:+.3f}]")
    for r in res:
        for p in r["predictors"].values():
            p.get("auc_minus_strength", {}).pop("draws", None)
    sub.save_json("frozen.json", {"cutoffs": res, "pooled_auc_minus_strength": pooled,
                                  "horizon": HORIZON, "reps": REPS, "recent_years": RECENT})


if __name__ == "__main__":
    main()
