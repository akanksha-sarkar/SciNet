"""Large synthetic graphs (N = 50,000): how clustering, mean degree and degree spread shape
discovery once finite size is out of the way.

The N = 1,773 graphs in synthetic.py saturate: a walk of the literature's length visits a
large share of the graph, which bends S(t) down and makes the full-curve fit impossible.
At N = 50,000, in the range of the paper's networks (48k-289k concepts), a 4,471-step walk
covers a few percent, and 10^5-step walks show the unsaturated long-run behaviour.

Six topologies, a small factorial (largest component kept):
  HK <k>=4 / 16, low / high clustering     scale-free degrees (Holme-Kim)
  WS <k>=16, low / high clustering         homogeneous degrees (Watts-Strogatz)
each with unit weights and with Zipf integer weights (P(w) ∝ w^-2 on 1..100), placed at random.

Per (graph, weighting):
  long     10^5-step walks at dw ∈ {0, 0.3, 3, 30} (16 walks each): S(t), local slope
           d log S / d log t, beta on [10, 10^3], [10^3, 10^5], [10, 10^5], P(new node)
           early and late, final coverage S(T)/N
  fit      walks of the literature's length T = 4,471 (50 per dw) on a dw grid; dw* for the
           literature's full-curve beta 0.862 and early-window beta 0.868
  burst    median return time vs loc null and repeated pairs, at dw = 0 and dw*_full

Usage:  python3 synthetic_large.py   (writes results/synthetic_large.json; plots.py draws fig9/fig10)
"""
from __future__ import annotations

import time
from concurrent.futures import ProcessPoolExecutor

import networkx as nx
import numpy as np

import substrate as sub
import werrw
import errw  # base experiment, on sys.path via substrate
from synthetic import burstiness, lcc, zipf_weights

N = 50_000
T_LIT = 4471
TARGET = {"full": 0.862, "early": 0.868}
T_LONG = 100_000
LONG_DWS = [0.0, 0.3, 3.0, 30.0]
LONG_REPS = 16
FIT_DWS = [0.0] + np.geomspace(1e-2, 1e3, 11).round(6).tolist()
FIT_REPS = 50
CHECK = np.unique(np.geomspace(1, T_LONG, 200).astype(int))  # where S(t) is stored
LONG_WINDOWS = {"t10_1e3": (10, 1000), "t1e3_1e5": (1000, T_LONG), "t10_1e5": (10, T_LONG)}
FIT_WINDOWS = {"full": (10, None), "early": (10, 1000)}

TOPOLOGIES = [  # key, label, family, <k>, clustering
    ("hk4_lo", "HK ⟨k⟩=4 low C", "hk", 4, "lo"),
    ("hk4_hi", "HK ⟨k⟩=4 high C", "hk", 4, "hi"),
    ("hk16_lo", "HK ⟨k⟩=16 low C", "hk", 16, "lo"),
    ("hk16_hi", "HK ⟨k⟩=16 high C", "hk", 16, "hi"),
    ("ws16_lo", "WS ⟨k⟩=16 low C", "ws", 16, "lo"),
    ("ws16_hi", "WS ⟨k⟩=16 high C", "ws", 16, "hi"),
]
WEIGHTINGS = ["unit", "zipf"]


def topology(key: str) -> nx.Graph:
    fam, k, lvl = next((f, k, c) for kk, _, f, k, c in TOPOLOGIES if kk == key)
    if fam == "ws":
        return lcc(nx.watts_strogatz_graph(N, k, 1.0 if lvl == "lo" else 0.05, seed=1))
    return lcc(nx.powerlaw_cluster_graph(N, k // 2, 0.0 if lvl == "lo" else 1.0, seed=1))


def structure(key: str) -> dict:
    """Degree stats, clustering on 3,000 sampled nodes, mean distance from 30 BFS sources."""
    G = topology(key)
    rng = np.random.default_rng(0)
    nodes = list(G.nodes())
    d = np.array([x for _, x in G.degree()])
    C = nx.average_clustering(G, nodes=rng.choice(nodes, 3000, replace=False).tolist())
    dists = []
    for s in rng.choice(nodes, 30, replace=False):
        dists += list(nx.single_source_shortest_path_length(G, int(s)).values())[1:]
    return {"key": key, "N": G.number_of_nodes(), "K": G.number_of_edges(), "k_mean": float(d.mean()),
            "k_cv": float(d.std() / d.mean()), "k_max": int(d.max()), "C": float(C),
            "L": float(np.mean(dists))}


def heaps_at(path: np.ndarray, T: int) -> np.ndarray:
    """S(t) for t = 1..T: distinct nodes among the first t visited."""
    return errw.heaps_curve(path[:T])


def invert(curve, window, target):
    pts = [(c["dw"], c[window]) for c in curve if c["dw"] > 0]
    if curve[0][window] < target:
        return None
    for (d0, b0), (d1, b1) in zip(pts, pts[1:]):
        if (b0 - target) * (b1 - target) <= 0 and b0 != b1:
            return float(np.exp(np.log(d0) + (target - b0) / (b1 - b0) * (np.log(d1) - np.log(d0))))
    return None


def measure(args) -> dict:
    key, scheme, seed = args
    t0 = time.time()
    rng = np.random.default_rng(seed)
    G = topology(key)
    m = G.number_of_edges()
    w = np.ones(m) if scheme == "unit" else zipf_weights(m, rng)
    g = werrw.WGraph(G.number_of_nodes(), [(a, b, x) for (a, b), x in zip(G.edges(), w)])

    long = {}
    for dw in LONG_DWS:
        S = np.mean([heaps_at(werrw.walk(g, T_LONG - 1, dw, rng), T_LONG) for _ in range(LONG_REPS)], axis=0)
        logt, logS = np.log(CHECK), np.log(S[CHECK - 1])
        long[f"{dw:g}"] = {
            "beta": {k: errw.fit_beta(S, lo, hi) for k, (lo, hi) in LONG_WINDOWS.items()},
            "p_new_early": float((S[999] - S[99]) / 900), "p_new_late": float((S[-1] - S[-10001]) / 10000),
            "coverage": float(S[-1] / g.n), "S": S[CHECK - 1].tolist(),
            "local_slope": np.gradient(logS, logt).tolist(),
        }

    curve = []
    for i, dw in enumerate(FIT_DWS):
        mean, _ = werrw.simulate(g, T_LIT, dw, FIT_REPS, seed * 100 + i)
        curve.append({"dw": dw, **{k: errw.fit_beta(mean, lo, hi) for k, (lo, hi) in FIT_WINDOWS.items()},
                      "coverage": float(mean[-1] / g.n)})
    dw_star = {k: invert(curve, k, TARGET[k]) for k in FIT_WINDOWS}
    return {"topology": key, "weights": scheme, "long": long, "fit_curve": curve, "dw_star": dw_star,
            "burst0": burstiness(g, 0.0, rng),
            "burst_star": burstiness(g, dw_star["full"], rng) if dw_star["full"] is not None else None,
            "seconds": time.time() - t0}


def main():
    jobs = [(k, w, 10 * i + j + 1) for i, (k, *_) in enumerate(TOPOLOGIES) for j, w in enumerate(WEIGHTINGS)]
    with ProcessPoolExecutor() as ex:
        structs = list(ex.map(structure, [t[0] for t in TOPOLOGIES]))
        for s in structs:
            print(f"{s['key']:8s} N={s['N']} <k>={s['k_mean']:.2f} CV={s['k_cv']:.2f} kmax={s['k_max']} "
                  f"C={s['C']:.3f} L={s['L']:.2f}")
        rows = []
        for r in ex.map(measure, jobs):
            rows.append(r)
            l0 = r["long"]["0"]
            print(f"{r['topology']:8s} {r['weights']:5s} dw=0: beta " + " ".join(
                f"{k}={v:.3f}" for k, v in l0["beta"].items()) +
                f"  P(new) {l0['p_new_early']:.2f}->{l0['p_new_late']:.2f}  cov {l0['coverage']:.2f} | "
                f"T=4471 beta0 full={r['fit_curve'][0]['full']:.3f} early={r['fit_curve'][0]['early']:.3f} "
                f"cov={r['fit_curve'][0]['coverage']:.3f} dw*={r['dw_star']} | "
                f"dt0 {r['burst0']['median_dt']:.0f}/{r['burst0']['median_dt_loc']:.0f}" +
                (f" dt* {r['burst_star']['median_dt']:.0f}/{r['burst_star']['median_dt_loc']:.0f}"
                 if r["burst_star"] else "") + f"  ({r['seconds']:.0f}s)")
    labels = {k: lab for k, lab, *_ in TOPOLOGIES}
    sub.save_json("synthetic_large.json", {
        "topologies": [{**s, "label": labels[s["key"]]} for s in structs], "runs": rows,
        "checkpoints": CHECK.tolist(), "T_long": T_LONG, "T_lit": T_LIT, "target": TARGET,
        "long_dws": LONG_DWS})


if __name__ == "__main__":
    main()
