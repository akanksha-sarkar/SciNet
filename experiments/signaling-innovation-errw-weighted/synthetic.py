"""Synthetic control graphs: which ERRW results come from clustering, average degree,
degree heterogeneity or edge weights, rather than from the claim graph itself?

Topologies, all with N = 1,773 nodes (the claim graph's component), largest component kept.
They form a 2x2x2 design:
  degree spread  homogeneous (Watts-Strogatz) | heterogeneous (Holme-Kim, scale-free)
  mean degree    <k> = 4 (claim graph) | <k> = 16
  clustering     low (WS rewiring p = 1; HK triad prob 0) | high (WS p = 0.05; HK triad prob 1)
plus two references: the claim graph's own topology, and a configuration-model rewiring of
its degree sequence (same degrees, clustering removed).

Edge weights, positive integers, used as the walk's initial weights w0:
  unit          every w0 = 1
  claim iid     drawn from the claim graph's multiplicity distribution (81% ones, max 23),
                placed at random
  claim + deg   same distribution, placed so Spearman(w, k_i k_j) matches the claim graph's
                (0.24; Gaussian-copula placement; homogeneous graphs cannot reach it because
                k_i k_j barely varies, and the value achieved is reported)
  zipf          heavier tail: P(w) ∝ w^-2 on 1..100 (61% ones, mean ≈ 3.2), placed at random
The claim graph also gets "actual", its real multiplicities.

Measurements per (topology, weighting), all with random start nodes:
  beta(dw)     Heaps' exponent on t ∈ [10, 1000] ("early") and [10, T] ("full"),
               T = 4,471 (the literature's length), 100 walks per dw; dw* = the dw at which
               the early beta matches the literature's 0.868, if any
  burstiness   at dw = 0 and at dw*: median return time of the walk vs its loc reshuffle,
               and repeated length-2 windows (5 walks); the literature's values are
               282 vs 291 and 214 vs 26
  order        dw = 0 walks run to cover (capped): Spearman rho between the expected
               discovery order and node strength, for whole-walk and single-walk orders

Usage:  python3 synthetic.py      (writes results/synthetic.json; plots.py draws fig7/fig8)
"""
from __future__ import annotations

from concurrent.futures import ProcessPoolExecutor

import networkx as nx
import numpy as np
from scipy import stats

import substrate as sub
import werrw
import errw  # base experiment, on sys.path via substrate
import correlations as cr

N = 1773
T = 4471
TARGET_EARLY = 0.868
DW_GRID = [0.0] + np.geomspace(1e-2, 1e3, 11).round(6).tolist()
REPS = 100
WINDOWS = {"full": (10, None), "early": (10, 1000)}
BURST_WALKS = 5
ORDER_REPS, ORDER_MAX_STEPS = 100, 300_000
ZIPF_A, ZIPF_MAX = 2.0, 100

TOPOLOGIES = [  # key, label, homogeneous?, <k>, clustering level
    ("ws4_lo", "WS  ⟨k⟩=4  low C", "homog", 4, "low"),
    ("ws4_hi", "WS  ⟨k⟩=4  high C", "homog", 4, "high"),
    ("ws16_lo", "WS  ⟨k⟩=16 low C", "homog", 16, "low"),
    ("ws16_hi", "WS  ⟨k⟩=16 high C", "homog", 16, "high"),
    ("hk4_lo", "HK  ⟨k⟩=4  low C", "hetero", 4, "low"),
    ("hk4_hi", "HK  ⟨k⟩=4  high C", "hetero", 4, "high"),
    ("hk16_lo", "HK  ⟨k⟩=16 low C", "hetero", 16, "low"),
    ("hk16_hi", "HK  ⟨k⟩=16 high C", "hetero", 16, "high"),
    ("claim_cm", "claim degrees, rewired", "ref", 4, "low"),
    ("claim", "claim graph", "ref", 4, "real"),
]
WEIGHTINGS = ["unit", "claim iid", "claim + deg", "zipf"]


def lcc(G: nx.Graph) -> nx.Graph:
    return nx.convert_node_labels_to_integers(G.subgraph(max(nx.connected_components(G), key=len)).copy())


def topology(key: str) -> tuple[nx.Graph, np.ndarray | None]:
    """(graph on 0..n-1, real multiplicities aligned with G.edges() or None)."""
    if key in ("claim", "claim_cm"):
        labels, we = sub.claim_graph(True)
        G = nx.Graph()
        G.add_weighted_edges_from(we)
        if key == "claim":
            return G, np.array([G[a][b]["weight"] for a, b in G.edges()])
        degs = [d for _, d in sorted(G.degree())]
        H = nx.Graph(nx.configuration_model(degs, seed=5))
        H.remove_edges_from(nx.selfloop_edges(H))
        return lcc(H), None
    fam, k, lvl = key[:2], int(key[2:].split("_")[0]), key.split("_")[1]
    if fam == "ws":
        return lcc(nx.watts_strogatz_graph(N, k, 1.0 if lvl == "lo" else 0.05, seed=1)), None
    return lcc(nx.powerlaw_cluster_graph(N, k // 2, 0.0 if lvl == "lo" else 1.0, seed=1)), None


def claim_rho_w_kk() -> float:
    """The claim graph's Spearman(multiplicity, k_i k_j), the target for "claim + deg"."""
    G, actual = topology("claim")
    deg = dict(G.degree())
    return float(stats.spearmanr(actual, [deg[a] * deg[b] for a, b in G.edges()])[0])


def claim_marginal() -> np.ndarray:
    _, we = sub.claim_graph(True)
    return np.array([w for _, _, w in we])


def zipf_weights(m: int, rng) -> np.ndarray:
    w = np.arange(1, ZIPF_MAX + 1)
    p = w ** -ZIPF_A
    return rng.choice(w, size=m, p=p / p.sum()).astype(float)


def degree_linked(G: nx.Graph, w: np.ndarray, rng, target: float) -> tuple[np.ndarray, float]:
    """Place the multiset w on G's edges so Spearman(w, k_i k_j) ≈ target: edges are
    sorted by r * z(rank k_i k_j) + sqrt(1 - r^2) * noise, with r found by bisection."""
    deg = dict(G.degree())
    kk = np.array([deg[a] * deg[b] for a, b in G.edges()], dtype=float)
    z = stats.norm.ppf((stats.rankdata(kk) - 0.5) / len(kk))
    noise = rng.standard_normal(len(kk))
    ws = np.sort(w)

    def place(r):
        out = np.empty(len(kk))
        out[np.argsort(r * z + np.sqrt(1 - r * r) * noise, kind="stable")] = ws
        return out, stats.spearmanr(out, kk)[0]

    lo, hi = 0.0, 1.0
    for _ in range(30):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if place(mid)[1] < target else (lo, mid)
    return place(hi)


def weights(key: str, scheme: str, G: nx.Graph, actual, rng) -> tuple[np.ndarray, float]:
    """Edge weights aligned with G.edges(), and their Spearman with k_i k_j."""
    m = G.number_of_edges()
    deg = dict(G.degree())
    kk = np.array([deg[a] * deg[b] for a, b in G.edges()], dtype=float)
    if scheme == "unit":
        w = np.ones(m)
    elif scheme == "actual":
        w = actual.astype(float)
    elif scheme == "claim iid":
        w = rng.choice(claim_marginal(), size=m)
    elif scheme == "claim + deg":
        return degree_linked(G, rng.choice(claim_marginal(), size=m), rng, claim_rho_w_kk())
    elif scheme == "zipf":
        w = zipf_weights(m, rng)
    else:
        raise ValueError(scheme)
    rho = stats.spearmanr(w, kk)[0] if w.std() > 0 else float("nan")
    return w, float(rho)


def structure(G: nx.Graph) -> dict:
    d = np.array([x for _, x in G.degree()])
    return {"N": G.number_of_nodes(), "K": G.number_of_edges(), "k_mean": float(d.mean()),
            "k_cv": float(d.std() / d.mean()), "k_max": int(d.max()),
            "C": nx.average_clustering(G), "L": nx.average_shortest_path_length(G)}


def invert(curve, target):
    """First dw > 0 where the early beta(dw) crosses target (log-linear interpolation)."""
    pts = [(c["dw"], c["early"]) for c in curve if c["dw"] > 0]
    if curve[0]["early"] < target:
        return None
    for (d0, b0), (d1, b1) in zip(pts, pts[1:]):
        if (b0 - target) * (b1 - target) <= 0 and b0 != b1:
            return float(np.exp(np.log(d0) + (target - b0) / (b1 - b0) * (np.log(d1) - np.log(d0))))
    return None


def burstiness(g, dw: float, rng) -> dict:
    """Median return time and repeated length-2 windows of BURST_WALKS walks of length T,
    each against one loc reshuffle (same first appearances, repeats redrawn)."""
    rows = []
    for _ in range(BURST_WALKS):
        s = werrw.walk(g, T - 1, dw, rng).tolist()
        loc = cr.reshuffle_local(s, rng)
        rows.append((np.median(cr.interevent_times(s)), np.median(cr.interevent_times(loc)),
                     (T - 1) - len(set(zip(s, s[1:]))), (T - 1) - len(set(zip(loc, loc[1:])))))
    b = np.mean(rows, axis=0)
    return {"dw": dw, "median_dt": float(b[0]), "median_dt_loc": float(b[1]),
            "repeat_pairs": float(b[2]), "repeat_pairs_loc": float(b[3])}


def measure(args) -> dict:
    key, scheme, seed = args
    rng = np.random.default_rng(seed)
    G, actual = topology(key)
    w, rho_wkk = weights(key, scheme, G, actual, rng)
    g = werrw.WGraph(G.number_of_nodes(), [(a, b, x) for (a, b), x in zip(G.edges(), w)])
    n = g.n

    curve = []
    for i, dw in enumerate(DW_GRID):
        mean, _ = werrw.simulate(g, T, dw, REPS, seed * 100 + i)
        curve.append({"dw": dw, **{k: errw.fit_beta(mean, lo, hi) for k, (lo, hi) in WINDOWS.items()}})

    dw_star = invert(curve, TARGET_EARLY)
    burst0 = burstiness(g, 0.0, rng)
    burst_star = burstiness(g, dw_star, rng) if dw_star is not None else None

    ranks = werrw.cover_order(g, ORDER_REPS, rng, None, ORDER_MAX_STEPS)
    covered = float((ranks < n).mean())
    strength = g.strengths
    per = [stats.spearmanr(r, -strength)[0] for r in ranks[:20]]

    return {"topology": key, "weights": scheme, "w_mean": float(w.mean()),
            "w_frac1": float((w == 1).mean()), "w_max": int(w.max()), "rho_w_kk": rho_wkk,
            "beta_curve": curve, "beta0": {k: curve[0][k] for k in WINDOWS},
            "dw_star_early": dw_star, "burst": burst0, "burst_at_dw_star": burst_star,
            "order": {"rho_expected_vs_strength": float(stats.spearmanr(ranks.mean(axis=0), -strength)[0]),
                      "rho_single_vs_strength": float(np.mean(per)), "covered": covered}}


def main():
    jobs, seed = [], 0
    for key, *_ in TOPOLOGIES:
        for scheme in WEIGHTINGS + (["actual"] if key == "claim" else []):
            seed += 1
            jobs.append((key, scheme, seed))
    with ProcessPoolExecutor() as ex:
        structs = dict(zip([t[0] for t in TOPOLOGIES], ex.map(structure, [topology(t[0])[0] for t in TOPOLOGIES])))
        for key, s in structs.items():
            print(f"{key:9s} N={s['N']} <k>={s['k_mean']:.2f} CV={s['k_cv']:.2f} kmax={s['k_max']} "
                  f"C={s['C']:.3f} L={s['L']:.2f}")
        rows = []
        for r in ex.map(measure, jobs):
            rows.append(r)
            print(f"{r['topology']:9s} {r['weights']:12s} rho(w,kk)={r['rho_w_kk']:+.2f}  "
                  f"beta0 early={r['beta0']['early']:.3f} full={r['beta0']['full']:.3f}  "
                  f"dw*={r['dw_star_early'] if r['dw_star_early'] is None else round(r['dw_star_early'], 3)}  "
                  f"dt {r['burst']['median_dt']:.0f}/{r['burst']['median_dt_loc']:.0f}  "
                  f"pairs {r['burst']['repeat_pairs']:.0f}/{r['burst']['repeat_pairs_loc']:.0f}  " +
                  (f"@dw* dt {r['burst_at_dw_star']['median_dt']:.0f}/{r['burst_at_dw_star']['median_dt_loc']:.0f}  "
                   if r['burst_at_dw_star'] else "") +
                  f"rho(order,strength) {r['order']['rho_expected_vs_strength']:.2f} "
                  f"(single {r['order']['rho_single_vs_strength']:.2f}, cov {r['order']['covered']:.2f})")
    sub.save_json("synthetic.json", {
        "topologies": [{"key": k, "label": lab, "degree": h, "k": kk, "clustering": c, **structs[k]}
                       for k, lab, h, kk, c in TOPOLOGIES],
        "runs": rows, "T": T, "target_early": TARGET_EARLY, "reps": REPS,
        "weightings": WEIGHTINGS + ["actual"]})


if __name__ == "__main__":
    main()
