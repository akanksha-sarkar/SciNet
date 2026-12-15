"""Literature-order match for every ERRW variant, with walks as long as the literature.

Every walk has T tokens, the length of the literature's distinct sequence (T - 1 steps,
start included; T = 4,471 for signaling). Per walk:

  found      the concepts it visited
  rho        Spearman rho, over the found concepts only, between the order of the walk's
             first visit to each concept and the order of that concept's first
             appearance in the literature (the distinct sequence: papers by year then
             PMID, concepts in claim order). Concepts the walk never reached are left out.
  strength   the same rho for a walk-free ordering of the *same* found concepts by node
             strength (degree on unit-weight substrates, undirected in + out claim edges
             on the directed one), ties broken at random. It separates "the walk orders
             concepts like the literature" from "the walk found a set whose hubs the
             literature also named early".

Variants (start, weights and teleport as in each experiment; dw = 0 and the dw* each
experiment fitted to the early-window beta of the distinct sequence):

  base       co-occurrence network and claim graph, unit weights, random start
  weighted   claim graph LCC; weighted/earliest, weighted/random, unweighted/earliest
             (unweighted/random is the base claim-graph setup, so it is not repeated)
  directed   exact directed multigraph; teleport uniform or restart, earliest or random
             start; teleport to recent visits (W = 100, whole history), earliest start

Usage:  python3 first_visit.py     (writes results/first_visit.json; figure via plots.py)
        SCINET_DOMAIN=<domain> python3 first_visit.py   (results/domains/<domain>/)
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
DIRS = {k: os.path.join(EXP, d) for k, d in [("base", "signaling-innovation-errw"),
                                             ("weighted", "signaling-innovation-errw-weighted"),
                                             ("directed", "signaling-innovation-errw-directed")]}
for d in DIRS.values():                 # appended in this order: base modules win name clashes
    sys.path.append(d)

import common                            # noqa: E402  base data loading (domain via SCINET_DOMAIN)

T = len(common.sequence("distinct"))   # literature length in tokens
STEPS = T - 1                           # so each walk has T tokens, start included
WALKS = 200
RESULTS = common.outdir(HERE, "results")


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fits():
    load = lambda k: json.load(open(os.path.join(common.outdir(DIRS[k], "results"), "fit.json")))
    return {k: load(k) for k in DIRS}


def settings() -> list[dict]:
    f = fits()
    out = []
    for sub, key in [("cooccurrence", "cooccurrence"), ("kg", "kg")]:
        for dw in (0.0, f["base"][f"{key}/distinct/early"]["dw"]):
            if dw is None:                  # target beta outside the sweep (other domains)
                continue
            out.append({"exp": "base", "variant": f"{sub}, random start", "sub": sub, "dw": dw})
    for v in ["weighted/earliest", "weighted/random", "unweighted/earliest"]:
        for dw in (0.0, f["weighted"][f"{v}/distinct/early"]["dw"]):
            if dw is None:
                continue
            out.append({"exp": "weighted", "variant": v, "dw": dw})
    for v in ["uniform/earliest", "uniform/random", "restart/earliest", "restart/random"]:
        dws = [0.0] + ([f["directed"][f"{v}/distinct/early"]["dw"]]
                       if f["directed"][f"{v}/distinct/early"]["dw"] is not None else [])
        for dw in dws:
            out.append({"exp": "directed", "variant": v, "dw": dw})
    for W in (100, None):
        out.append({"exp": "directed", "variant": f"recent/W={'all' if W is None else W}", "dw": 0.0, "W": W})
    return out


def build(s):
    """(labels, strength, walk function rng -> path) for a setting."""
    if s["exp"] == "base":
        brun = _load("base_run", os.path.join(DIRS["base"], "run.py"))
        import errw
        labels, edges = brun.substrates()[s["sub"]]
        g = errw.Graph(len(labels), edges)
        strength = g.degrees.astype(float)
        return labels, strength, lambda rng: errw.walk(g, STEPS, s["dw"], rng)
    if s["exp"] == "weighted":
        import substrate as wsub
        import werrw
        weighting, start = s["variant"].split("/")
        labels, wedges = wsub.claim_graph(weighted=(weighting == "weighted"))
        g = werrw.WGraph(len(labels), wedges)
        s0 = labels.index(wsub.earliest_start(labels)[1]) if start == "earliest" else None
        return labels, g.strengths, lambda rng: werrw.walk(g, STEPS, s["dw"], rng, s0)
    import dgraph as dg
    labels, edges, _ = dg.claim_edges()
    g = dg.DGraph(len(labels), edges)
    tele, start = s["variant"].split("/")
    if tele == "recent":
        tele, start = "recent", "earliest"
    s0 = labels.index(dg.earliest_start(labels)[1]) if start == "earliest" else None
    return labels, g.strengths, lambda rng: dg.walk(g, STEPS, s["dw"], rng, s0, tele, window=s.get("W"))


def literature_rank(labels) -> np.ndarray:
    import common
    first = {}
    for x in common.sequence("distinct"):
        first.setdefault(x, len(first))
    return np.array([first[v] for v in labels])


def _run(args):
    k, s = args
    labels, strength, walk = build(s)
    lit = literature_rank(labels)
    rng = np.random.default_rng(500 + k)
    rho, rho_s, found = [], [], []
    for _ in range(WALKS):
        order = np.array(list(dict.fromkeys(walk(rng).tolist())))   # concepts in first-visit order
        found.append(len(order))
        if len(order) < 3:
            continue
        rho.append(stats.spearmanr(np.arange(len(order)), lit[order])[0])
        sr = np.empty(len(order))
        sr[np.lexsort((rng.random(len(order)), -strength[order]))] = np.arange(len(order))
        rho_s.append(stats.spearmanr(sr, lit[order])[0])
    return k, s | {
        "N": len(labels), "found_mean": float(np.mean(found)), "found_sd": float(np.std(found)),
        "walks_scored": len(rho),
        "rho": float(np.mean(rho)), "rho_sd": float(np.std(rho)),
        "rho_se": float(np.std(rho) / np.sqrt(len(rho))),
        "rho_strength_same_set": float(np.mean(rho_s)), "rho_strength_sd": float(np.std(rho_s)),
        "rho_minus_strength": float(np.mean(np.array(rho) - np.array(rho_s))),
        "rho_minus_strength_sd": float(np.std(np.array(rho) - np.array(rho_s))),
    }


def main():
    ss = settings()
    with ProcessPoolExecutor() as ex:
        res = dict(ex.map(_run, enumerate(ss)))
    rows = [res[k] for k in range(len(ss))]
    for r in rows:
        print(f"{r['exp']:9s} {r['variant']:26s} dw={r['dw']:<7.3g} found {r['found_mean']:6.0f}/{r['N']}  "
              f"rho {r['rho']:+.3f}±{r['rho_sd']:.3f}  strength on same set {r['rho_strength_same_set']:+.3f}"
              f"±{r['rho_strength_sd']:.3f}  walk - strength {r['rho_minus_strength']:+.3f}±{r['rho_minus_strength_sd']:.3f}")
    os.makedirs(RESULTS, exist_ok=True)
    json.dump({"tokens": T, "steps": STEPS, "walks": WALKS, "rows": rows},
              open(os.path.join(RESULTS, "first_visit.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
