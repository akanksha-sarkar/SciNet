"""Network archaeology: recover the order in which concepts first appeared from the final
graph alone (no dates), and compare with ordering by node strength.

The target is each concept's first paper: papers are indexed chronologically, and a
concept's time is the index of the first paper that mentions it. Concepts introduced by
the same paper are tied, because no snapshot method can order them. The concepts scored
are those in the claim graph's largest connected component, as in the weighted
experiment. Every method returns an estimated arrival time (lower = earlier). The score is
Spearman rho with the target, with ties averaged. The table reports the difference from
strength, with a paired bootstrap over concepts.

Method groups
  baseline   strength (claim graph, multiplicity weights), degree, random
  seriation  1-D spectral ordering (Fiedler vector of the normalized Laplacian) of
               - the claim graph,
               - the concept co-occurrence hypergraph (each paper is a hyperedge, and a
                 shared paper adds 1/(paper size - 1) to a concept pair),
               - the papers, by shared concepts; a concept's time is its earliest paper's
                 position.
             A Fiedler vector has no direction. It is oriented so that high-strength
             concepts come first, which uses no dates. A second version is oriented
             so that the oldest paper's concepts come first; it uses one date. The best
             orientation is also reported as an upper bound.
  peeling    k-core number, onion layer, min-degree peeling round (Sreedharan et al.
             2019): removed later = older. Ties are broken by strength.
  centrality closeness, PageRank, hop distance from the Jordan centre (the node with the
             smallest eccentricity)
  history    approximate posterior mean arrival time under preferential attachment
             (PA). The graph is taken apart one node at a time: a node is drawn as the
             most recent arrival with probability proportional to the PA likelihood of
             its edges having attached to its neighbours, times a geometric prior on its
             number of edges. This is the proposal of Young et al. 2019's sampler, used
             without importance weights. (Importance weights were tried: the effective
             sample size is about 1, and neither version beats degree even on synthetic PA
             graphs. So this is a weak test of full Bayesian history inference.)

The model ceiling simulates PA graphs of the same size and mean degree, and measures how
well degree and the history sampler recover their true arrival order.

    SCINET_DOMAIN=<domain> python3 archaeology.py      # writes results/<domain>.json
"""
from __future__ import annotations

import json
import os
import sys
import time

import networkx as nx
import numpy as np
import scipy.sparse as sp
from scipy import stats
from scipy.sparse.csgraph import connected_components, shortest_path
from scipy.sparse.linalg import eigsh

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(HERE)
sys.path.append(os.path.join(EXP, "signaling-innovation-errw-weighted"))
import substrate as wsub  # noqa: E402  (puts the base experiment on the path)

base = wsub.base
RESULTS = os.path.join(HERE, "results")
PA_A = 1.0            # PA kernel k + a
SAMPLES = 20          # history-sampler draws
SYN_REPS = 3          # synthetic PA graphs for the model ceiling
N_BOOT = 1000


# ---------------------------------------------------------------- data

def load():
    labels, wedges = wsub.claim_graph(weighted=True)
    n = len(labels)
    idx = {v: i for i, v in enumerate(labels)}
    papers = [list(dict.fromkeys(ms)) for _, ms in base.paper_concepts()]
    t = np.full(n, -1)
    for p, ms in enumerate(papers):
        for x in ms:
            i = idx.get(x)
            if i is not None and t[i] < 0:
                t[i] = p
    assert (t >= 0).all()
    i, j, w = (np.array(c) for c in zip(*wedges))
    W = sp.coo_matrix((np.r_[w, w], (np.r_[i, j], np.r_[j, i])), shape=(n, n)).tocsr()
    A = (W > 0).astype(float)
    return labels, t, W, A, papers


# ---------------------------------------------------------------- spectral seriation

def fiedler(W: sp.csr_matrix) -> np.ndarray:
    """Random-walk Fiedler vector on W's largest component (NaN elsewhere)."""
    n = W.shape[0]
    _, comp = connected_components(W, directed=False)
    keep = np.flatnonzero(comp == np.bincount(comp).argmax())
    Wk = W[keep][:, keep]
    d = np.asarray(Wk.sum(axis=1)).ravel()
    Dm = sp.diags(1 / np.sqrt(d))
    M = Dm @ Wk @ Dm
    vals, vecs = eigsh(M, k=2, which="LA")
    u = vecs[:, np.argsort(vals)[0]] / np.sqrt(d)      # second largest of M = Fiedler of L_sym
    out = np.full(n, np.nan)
    out[keep] = u
    return out


def incidence(labels, papers):
    """Concept x paper incidence over all concepts; returns (H, row index of each graph label)."""
    vocab = {}
    rows, cols = [], []
    for p, ms in enumerate(papers):
        for x in ms:
            rows.append(vocab.setdefault(x, len(vocab)))
            cols.append(p)
    H = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(vocab), len(papers))).tocsr()
    return H, np.array([vocab[x] for x in labels])


def seriation_scores(labels, papers, W, strength, anchor):
    """{name: (estimated time, |rho| oracle flag info)}; orientation by strength."""
    H, rows = incidence(labels, papers)
    size = np.asarray(H.sum(axis=0)).ravel()
    out = {}
    # claim graph
    out["spectral, claim graph"] = fiedler(W)
    # concept hypergraph: shared paper adds 1/(size-1)
    He = H @ sp.diags(1 / np.maximum(size - 1, 1))
    C = (He @ H.T).tocsr()
    C.setdiag(0)
    C.eliminate_zeros()
    out["spectral, co-occurrence hypergraph"] = fiedler(C)[rows]
    # papers by shared concepts, concept freq-normalised; concept time = earliest paper position
    deg = np.asarray(H.sum(axis=1)).ravel()
    P = (H.T @ sp.diags(1 / np.maximum(deg, 1)) @ H).tocsr()
    P.setdiag(0)
    P.eliminate_zeros()
    pos = fiedler(P)
    Hg = H[rows]                                        # graph concepts x papers
    est = {}
    for sgn in (1, -1):
        e = np.full(len(labels), np.nan)
        for i in range(len(labels)):
            ps = Hg.indices[Hg.indptr[i]:Hg.indptr[i + 1]]
            v = sgn * pos[ps]
            v = v[~np.isnan(v)]
            if len(v):
                e[i] = v.min()
        est[sgn] = e
    out["paper seriation, earliest paper"] = est
    oriented = {}
    for name, v in out.items():
        cands = v if isinstance(v, dict) else {1: v, -1: -v}
        best = None
        for sgn, e in cands.items():
            e = np.where(np.isnan(e), np.nanmax(e), e)     # outside the component: last
            r = stats.spearmanr(e, -strength)[0]             # high strength should be early
            if best is None or r > best[0]:
                best = (r, e, sgn)
        # alternative: one bit of date information, namely which paper is the oldest.
        # Its concepts should sit at the early end.
        anc = None
        for sgn, e in cands.items():
            e = np.where(np.isnan(e), np.nanmax(e), e)
            m = stats.rankdata(e)[anchor].mean()
            if anc is None or m < anc[0]:
                anc = (m, e)
        oriented[name] = {"est": best[1], "est_anchor": anc[1], "all": cands,
                          "covered": float(np.mean(~np.isnan(cands[1])))}
    return oriented


def spectral_time_signal(labels, papers, k=10) -> dict:
    """Diagnostic only (uses dates to choose): the largest |Spearman rho| between paper
    index and any of the top k non-trivial eigenvectors of the paper-similarity graph.
    This is an upper bound on how much time is encoded in the spectral structure."""
    H, _ = incidence(labels, papers)
    deg = np.asarray(H.sum(axis=1)).ravel()
    P = (H.T @ sp.diags(1 / np.maximum(deg, 1)) @ H).tocsr()
    P.setdiag(0)
    P.eliminate_zeros()
    _, comp = connected_components(P, directed=False)
    keep = np.flatnonzero(comp == np.bincount(comp).argmax())
    Pk = P[keep][:, keep]
    d = np.asarray(Pk.sum(axis=1)).ravel()
    Dm = sp.diags(1 / np.sqrt(d))
    vals, vecs = eigsh(Dm @ Pk @ Dm, k=k + 1, which="LA")
    r = [abs(stats.spearmanr(vecs[:, i] / np.sqrt(d), keep)[0]) for i in np.argsort(-vals)[1:]]
    return {"max_abs_rho": float(max(r)), "eigvec": int(np.argmax(r)) + 2, "fiedler_abs_rho": float(r[0]),
            "papers": int(len(keep))}


# ---------------------------------------------------------------- peeling

def min_degree_peeling(A: sp.csr_matrix) -> np.ndarray:
    """Round in which each node is removed when every round removes all current
    minimum-degree nodes. Later rounds = older."""
    n = A.shape[0]
    alive = np.ones(n, bool)
    deg = np.asarray(A.sum(axis=1)).ravel()
    rnd = np.zeros(n)
    r = 0
    while alive.any():
        m = deg[alive].min()
        out = alive & (deg == m)
        rnd[out] = r
        alive &= ~out
        deg = A @ alive.astype(float)
        r += 1
    return rnd


def with_ties_by(primary, secondary):
    """Estimated time from `primary` (lower = earlier), ties broken by `secondary`."""
    return stats.rankdata(primary) + 1e-3 * stats.rankdata(secondary) / len(primary)


# ---------------------------------------------------------------- PA history sampler

def pa_history(A: sp.csr_matrix, rng, samples=SAMPLES, a=PA_A) -> np.ndarray:
    """Mean arrival time over `samples` reverse-PA removal sequences (0 = first)."""
    A = A.tocsr()
    n = A.shape[0]
    deg0 = np.asarray(A.sum(axis=1)).ravel()
    q = min(1.0, n / max(deg0.sum() / 2, 1))             # geometric on m >= 1, mean E/n
    logq, log1q = np.log(q), np.log1p(-q) if q < 1 else -np.inf
    times = np.zeros(n)
    for _ in range(samples):
        alive = np.ones(n, bool)
        deg = deg0.copy()
        E2 = deg.sum()
        for s in range(n):
            na = n - s
            g = np.where(alive, np.log(np.maximum(deg - 1 + a, 1e-12)), 0.0)
            ll = A @ g                                     # sum over alive neighbours
            Z = (E2 - 2 * deg) + a * (na - 1)
            prior = np.where(deg >= 1, logq + (deg - 1) * log1q, np.log(1.0 / n))
            lw = ll - deg * np.log(np.maximum(Z, 1e-12)) + prior
            lw[~alive] = -np.inf
            p = np.exp(lw - lw.max())
            v = rng.choice(n, p=p / p.sum())
            times[v] += n - 1 - s                         # removed s-th from the end
            alive[v] = False
            nb = A.indices[A.indptr[v]:A.indptr[v + 1]]
            deg[nb] -= 1
            E2 -= 2 * deg[v] + 0                           # deg[v] edges to alive neighbours
            deg[v] = 0
    return times / samples


def pa_graph(n, mean_m, rng, a=PA_A) -> sp.csr_matrix:
    """Node t attaches to m ~ geometric(mean mean_m) distinct earlier nodes, prob ∝ k + a."""
    q = min(1.0, 1 / mean_m)
    deg = np.zeros(n)
    rows, cols = [], []
    for t in range(1, n):
        m = min(t, rng.geometric(q))
        w = deg[:t] + a
        nb = rng.choice(t, size=m, replace=False, p=w / w.sum())
        deg[nb] += 1
        deg[t] += m
        rows += [t] * m
        cols += nb.tolist()
    A = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    return (A + A.T).tocsr()


def model_ceiling(n, mean_m, rng) -> dict:
    out = {"degree": [], "PA history sampler": [], "k-core, ties by degree": []}
    for _ in range(SYN_REPS):
        A = pa_graph(n, mean_m, rng)
        true = np.arange(n)
        deg = np.asarray(A.sum(axis=1)).ravel()
        core = np.array(list(nx.core_number(nx.from_scipy_sparse_array(A)).values()))
        out["degree"].append(stats.spearmanr(-deg, true)[0])
        out["k-core, ties by degree"].append(stats.spearmanr(with_ties_by(-core, -deg), true)[0])
        out["PA history sampler"].append(stats.spearmanr(pa_history(A, rng, samples=5), true)[0])
    return {k: {"mean": float(np.mean(v)), "sd": float(np.std(v))} for k, v in out.items()}


# ---------------------------------------------------------------- main

def main():
    rng = np.random.default_rng(0)
    t0 = time.time()
    labels, t, W, A, papers = load()
    n = len(labels)
    strength = np.asarray(W.sum(axis=1)).ravel()
    degree = np.asarray(A.sum(axis=1)).ravel()
    G = nx.from_scipy_sparse_array(A)

    est = {"strength": -strength, "degree": -degree, "random": rng.random(n)}
    group = {"strength": "baseline", "degree": "baseline", "random": "baseline"}
    idx = {v: i for i, v in enumerate(labels)}
    anchor = next(a for a in ([idx[x] for x in ms if x in idx] for ms in papers) if a)  # oldest paper
    ser = seriation_scores(labels, papers, W, strength, anchor)
    for k, v in ser.items():
        est[k], group[k] = v["est"], "seriation"
        est[k + " [oldest-paper orientation]"] = v["est_anchor"]
        group[k + " [oldest-paper orientation]"] = "seriation (1 date)"
    est["paper seriation + strength (rank mean)"] = (stats.rankdata(ser["paper seriation, earliest paper"]["est"])
                                                     + stats.rankdata(-strength))
    group["paper seriation + strength (rank mean)"] = "seriation"
    est["paper seriation [oldest-paper orientation] + strength (rank mean)"] = (
        stats.rankdata(ser["paper seriation, earliest paper"]["est_anchor"]) + stats.rankdata(-strength))
    group["paper seriation [oldest-paper orientation] + strength (rank mean)"] = "seriation (1 date)"
    core = np.array([nx.core_number(G)[i] for i in range(n)], dtype=float)
    onion = nx.onion_layers(G)
    onion = np.array([onion[i] for i in range(n)], dtype=float)
    peel = min_degree_peeling(A)
    est |= {"k-core, ties by strength": with_ties_by(-core, -strength),
            "onion layer, ties by strength": with_ties_by(-onion, -strength),
            "min-degree peeling, ties by strength": with_ties_by(-peel, -strength)}
    group |= {k: "peeling" for k in ("k-core, ties by strength", "onion layer, ties by strength",
                                     "min-degree peeling, ties by strength")}
    D = shortest_path(A, unweighted=True, directed=False)
    close = (n - 1) / D.sum(axis=1)
    ecc = D.max(axis=1)
    centre = int(np.argmin(ecc + 1e-6 * stats.rankdata(-strength)))
    pr = nx.pagerank(nx.from_scipy_sparse_array(W), weight="weight")
    est |= {"closeness": -close, "PageRank": -np.array([pr[i] for i in range(n)]),
            "hops from Jordan centre, ties by strength": with_ties_by(D[centre], -strength)}
    group |= {"closeness": "centrality", "PageRank": "centrality",
              "hops from Jordan centre, ties by strength": "centrality"}
    est["PA history sampler"] = pa_history(A, rng)
    group["PA history sampler"] = "history"

    rho = {k: float(stats.spearmanr(v, t)[0]) for k, v in est.items()}
    # paired bootstrap over concepts: rho(method) - rho(strength)
    ranks = {k: stats.rankdata(v) for k, v in est.items()}
    tr = stats.rankdata(t)
    boot = {k: [] for k in est if k != "strength"}
    for _ in range(N_BOOT):
        b = rng.integers(n, size=n)
        rs = stats.spearmanr(ranks["strength"][b], tr[b])[0]
        for k in boot:
            boot[k].append(stats.spearmanr(ranks[k][b], tr[b])[0] - rs)
    methods = {}
    for k in est:
        d = np.array(boot.get(k, [0.0]))
        methods[k] = {"group": group[k], "rho": rho[k],
                      "d_vs_strength": float(rho[k] - rho["strength"]),
                      "lo": float(np.percentile(d, 2.5)), "hi": float(np.percentile(d, 97.5))}
    for k, v in ser.items():
        methods[k]["covered"] = v["covered"]
        methods[k]["rho_best_orientation"] = float(max(
            stats.spearmanr(np.where(np.isnan(e), np.nanmax(e), e), t)[0] for e in v["all"].values()))
    out = {"domain": base.DOMAIN, "N": n, "papers": len(papers), "distinct_times": int(len(np.unique(t))),
           "edges": int(A.nnz // 2), "methods": methods,
           "rho_strength_vs_degree": float(stats.spearmanr(strength, degree)[0]),
           "spectral_time_signal": spectral_time_signal(labels, papers),
           "model_ceiling": model_ceiling(n, A.nnz / 2 / n, rng), "seconds": time.time() - t0}
    os.makedirs(RESULTS, exist_ok=True)
    json.dump(out, open(os.path.join(RESULTS, f"{base.DOMAIN}.json"), "w"), indent=1)
    print(f"{base.DOMAIN}: N={n}, {out['seconds']:.0f}s")
    for k, m in sorted(methods.items(), key=lambda kv: -kv[1]["rho"]):
        print(f"  {k:45s} rho={m['rho']:+.3f}  vs strength {m['d_vs_strength']:+.3f} [{m['lo']:+.3f}, {m['hi']:+.3f}]")
    print("  model ceiling:", out["model_ceiling"])


if __name__ == "__main__":
    main()
