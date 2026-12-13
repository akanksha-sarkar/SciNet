"""Does anything beyond strength predict where new concepts attach?

The frozen-graph test (frozen.py) found that the walk ties strength, and that this has to
happen: an unreinforced walk on an undirected weighted graph visits nodes in proportion to
strength in the long run. This script asks whether any other node property adds to strength.
It uses the same setup as frozen.py: G_t from papers with year <= t; target = entry points
of new concepts in (t, t + 5]; cutoffs 2005 / 2010 / 2015.

1. Incremental value over strength. Each candidate feature f is scored two ways:
   - dAUC: cross-validated AUC of an L2 logistic regression on [log strength, f] minus that
     of strength (stratified 5-fold CV repeated 5 times; AUC computed inside each test fold
     and averaged, see cv_auc). Paired bootstrap over nodes gives a 95% interval; pooled
     over cutoffs by averaging the per-cutoff draws by index. A pure-noise feature is run
     through the same pipeline as a calibration check.
   - AUC within strength bins: AUC of f alone inside each of 10 strength-quantile bins,
     averaged with weights n_pos * n_neg. 0.5 = no information once strength is fixed;
     < 0.5 = lower values of f go with entry points. Model-free and gives the direction.
   Feature groups (temporal, structural, all) are also fitted together, and the group
   models are checked out of time: fit at cutoff t, test at t + 5.

2. Growth over time (temporal features, all known at t):
   growth            log(1 + strength gained in papers from t-2..t)
   growth share      that gain / strength at t
   age               t - year the concept was first mentioned
   years since last  t - year it was last mentioned
   recent attention  log(1 + papers mentioning it in t-2..t)
   Plus the attachment kernel: for every year y, which nodes of G_{y-1} new concepts of year
   y attach to. Poisson regression of the per-node count on year fixed effects, alpha*log k
   and age-bin effects gives the preferential-attachment exponent alpha and the aging curve
   (Jeong, Neda & Barabasi 2003; Wang, Song & Barabasi 2013).

3. Local structure (unweighted topology of G_t):
   degree, clustering, Burt's constraint, betweenness, core number, participation
   coefficient (Louvain communities), mean neighbour degree.
   Null: the same features on degree-preserving rewirings of G_t (N_NULL double-edge-swap
   rewirings, labels and strength kept). A structural feature whose signal survives
   rewiring was only measuring degree.

Usage:  python3 frozen_features.py     (writes results/frozen_features.json)
"""
from __future__ import annotations

import numpy as np
import networkx as nx
from scipy import optimize, stats

import frozen as fz
import substrate as sub
import werrw

CUTOFFS = fz.CUTOFFS
GROWTH = 3            # years of growth / recent attention, t-2..t
FOLDS, CV_REPS = 5, 5
L2 = 1.0              # ridge penalty on standardized coefficients
N_BINS = 10           # strength-quantile bins for the within-bin AUC
N_BOOT = 1000
N_NULL = 20
TEMPORAL = ["growth", "growth share", "age", "years since last", "recent attention"]
STRUCTURAL = ["degree", "clustering", "constraint", "betweenness", "core number",
              "participation", "neighbour degree"]
GROUPS = {"temporal": TEMPORAL, "structural": STRUCTURAL, "all": TEMPORAL + STRUCTURAL}
AGE_BINS = [0, 1, 3, 6, 11]   # age-bin lower edges (years) for the kernel: 0, 1-2, 3-5, 6-10, 11+
KERNEL_MIN_NODES = 50


# ---------------------------------------------------------------- features

def temporal_features(keys, year, edges, t, idx, strength) -> dict[str, np.ndarray]:
    n = len(idx)
    first, last = np.full(n, np.nan), np.full(n, np.nan)
    recent = np.zeros(n)
    for k in keys:                      # chronological
        if year[k] > t:
            break
        for x in fz.concepts(edges[k]):
            if x in idx:
                i = idx[x]
                if np.isnan(first[i]):
                    first[i] = year[k]
                last[i] = year[k]
                if year[k] > t - GROWTH:
                    recent[i] += 1
    lab0, w0 = fz.frozen_graph(keys, year, edges, t - GROWTH)
    s0 = np.zeros(n)
    for a, b, w in w0:
        for v in (lab0[a], lab0[b]):
            s0[idx[v]] += w
    gain = strength - s0
    return {"growth": np.log1p(gain), "growth share": gain / strength, "age": t - first,
            "years since last": t - last, "recent attention": np.log1p(recent)}


def structural_features(G: nx.Graph, seed: int) -> dict[str, np.ndarray]:
    n = G.number_of_nodes()
    deg = np.array([G.degree(i) for i in range(n)], float)
    comm = nx.community.louvain_communities(G, seed=seed)
    cid = np.empty(n, int)
    for c, members in enumerate(comm):
        cid[list(members)] = c
    part = np.zeros(n)
    for i in range(n):
        k_c = np.bincount(cid[list(G[i])], minlength=len(comm))
        part[i] = 1 - np.sum((k_c / deg[i]) ** 2)
    cl, con = nx.clustering(G), nx.constraint(G)
    bc, core, nd = nx.betweenness_centrality(G, normalized=False), nx.core_number(G), \
        nx.average_neighbor_degree(G)
    get = lambda d: np.array([d[i] for i in range(n)], float)
    return {"degree": np.log(deg), "clustering": get(cl), "constraint": get(con),
            "betweenness": np.log1p(get(bc)), "core number": get(core),
            "participation": part, "neighbour degree": np.log(get(nd))}


# ---------------------------------------------------------------- models / metrics

def fit_logit(X, y) -> np.ndarray:
    Xs = np.column_stack([np.ones(len(X)), X])

    def f(b):
        z = Xs @ b
        g = Xs.T @ (1 / (1 + np.exp(-z)) - y)
        g[1:] += L2 * b[1:]
        return np.sum(np.logaddexp(0, z) - y * z) + 0.5 * L2 * np.sum(b[1:] ** 2), g
    return optimize.minimize(f, np.zeros(Xs.shape[1]), jac=True, method="L-BFGS-B").x


def standardize(tr, te):
    mu, sd = tr.mean(0), tr.std(0)
    sd[sd == 0] = 1
    return (tr - mu) / sd, (te - mu) / sd


def predict(Xtr, ytr, Xte) -> np.ndarray:
    a, b = standardize(Xtr, Xte)
    beta = fit_logit(a, ytr)
    return beta[0] + b @ beta[1:]


def cv_folds(y, seed) -> np.ndarray:
    """(CV_REPS, n) fold labels, stratified by class; shared by every model at a cutoff."""
    rng = np.random.default_rng(seed)
    folds = np.empty((CV_REPS, len(y)), int)
    for r in range(CV_REPS):
        for cls in (0, 1):
            ids = np.flatnonzero(y == cls)
            rng.shuffle(ids)
            folds[r, ids] = np.arange(len(ids)) % FOLDS
    return folds


def oof(X, y, folds) -> np.ndarray:
    """(CV_REPS, n) out-of-fold logits."""
    S = np.zeros(folds.shape)
    for r in range(len(folds)):
        for f in range(FOLDS):
            tr, te = folds[r] != f, folds[r] == f
            S[r, te] = predict(X[tr], y[tr], X[te])
    return S


def fold_sets(folds, pos, b=None) -> list[tuple[int, np.ndarray]]:
    """(rep, node indices) for every test fold, optionally restricted to a bootstrap sample
    b (indices with repeats); folds with only one class are skipped."""
    out = []
    for r in range(len(folds)):
        nodes = np.arange(folds.shape[1]) if b is None else b
        f = folds[r][nodes]
        for k in range(FOLDS):
            m = nodes[f == k]
            if pos[m].any() and not pos[m].all():
                out.append((r, m))
    return out


def cv_auc(S, sets, pos) -> float:
    """Mean AUC over test folds, each fold scored on its own. Pooling out-of-fold scores
    across folds would mix models with different intercepts: that costs a strength-only
    model ~0.015 AUC and lets any added feature, even pure noise, win ~0.007 back."""
    return float(np.mean([fz.auc(S[r][m], pos[m]) for r, m in sets]))


def strength_bins(strength) -> np.ndarray:
    edges = np.unique(np.quantile(strength, np.linspace(0, 1, N_BINS + 1)[1:-1]))
    return np.searchsorted(edges, strength, side="right")


def within_bin_auc(f, pos, bins) -> float:
    num = den = 0.0
    for k in np.unique(bins):
        m = bins == k
        p = pos[m].sum()
        q = m.sum() - p
        if p and q:
            num += fz.auc(f[m], pos[m]) * p * q
            den += p * q
    return num / den


def interval(d) -> dict:
    return {"lo": float(np.percentile(d, 2.5)), "hi": float(np.percentile(d, 97.5))}


# ---------------------------------------------------------------- per cutoff

def run_cutoff(t, keys, year, edges, boot_seed) -> dict:
    labels, wedges = fz.frozen_graph(keys, year, edges, t)
    idx = {v: i for i, v in enumerate(labels)}
    n = len(labels)
    g = werrw.WGraph(n, wedges)
    _, count, entries = fz.window_targets(keys, year, edges, t, idx)
    pos = count > 0
    y = pos.astype(float)
    strength = g.strengths
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from((a, b) for a, b, _ in wedges)

    feats = temporal_features(keys, year, edges, t, idx, strength) | structural_features(G, seed=t)
    ls = np.log(strength)[:, None]
    bins = strength_bins(strength)
    brng = np.random.default_rng(boot_seed)
    boots = [b for b in (brng.integers(n, size=n) for _ in range(N_BOOT)) if pos[b].any() and not pos[b].all()]

    folds = cv_folds(y, seed=t)
    sets = fold_sets(folds, pos)
    boot_sets = [fold_sets(folds, pos, b) for b in boots]
    S0 = np.tile(strength, (CV_REPS, 1))       # within a fold, [log strength] alone ranks as strength
    base_auc = cv_auc(S0, sets, pos)
    base_draws = np.array([cv_auc(S0, bs, pos) for bs in boot_sets])
    out = {"t": t, "N_t": n, "entry_points": int(pos.sum()),
           "strength_auc": fz.auc(strength, pos), "base_auc": base_auc,
           "strength_within_bin_auc": within_bin_auc(strength, pos, bins),
           "rho_with_strength": {k: float(stats.spearmanr(v, strength)[0]) for k, v in feats.items()},
           "features": {}, "groups": {}, "X": {k: v.tolist() for k, v in feats.items()},
           "y": y.tolist(), "log_strength": np.log(strength).tolist()}

    def score_model(cols):
        X = np.column_stack([ls] + [feats[c][:, None] for c in cols])
        S = oof(X, y, folds)
        d = np.array([cv_auc(S, bs, pos) for bs in boot_sets]) - base_draws
        a, _ = standardize(X, X)
        coef = fit_logit(a, y)[2:]
        auc_ = cv_auc(S, sets, pos)
        return {"auc": auc_, "d_auc": auc_ - base_auc, **interval(d), "coef": coef.tolist()}, d

    draws = {}
    for name, f in feats.items():
        r, draws[name] = score_model([name])
        wb = within_bin_auc(f, pos, bins)
        wbd = [within_bin_auc(f[b], pos[b], bins[b]) for b in boots[:300]]
        out["features"][name] = r | {"within_bin_auc": wb, "within_bin_lo": interval(wbd)["lo"],
                                     "within_bin_hi": interval(wbd)["hi"]}
        print(f"  {name:17s} dAUC {r['d_auc']:+.3f} [{r['lo']:+.3f}, {r['hi']:+.3f}]  "
              f"coef {r['coef'][0]:+.2f}  within-bin AUC {wb:.3f} "
              f"[{out['features'][name]['within_bin_lo']:.3f}, {out['features'][name]['within_bin_hi']:.3f}]  "
              f"rho(f, strength) {out['rho_with_strength'][name]:+.2f}")
    for gname, cols in GROUPS.items():
        r, draws["group:" + gname] = score_model(cols)
        out["groups"][gname] = r
        print(f"  [strength + {gname:10s}] dAUC {r['d_auc']:+.3f} [{r['lo']:+.3f}, {r['hi']:+.3f}]")

    # calibration of the CV score: a pure-noise feature should add nothing
    noise = [cv_auc(oof(np.column_stack([ls, np.random.default_rng(r).normal(size=n)]), y, folds), sets, pos)
             - base_auc for r in range(N_NULL)]
    out["noise_d_auc"] = {"mean": float(np.mean(noise)), "sd": float(np.std(noise))}
    print(f"  noise feature     dAUC {np.mean(noise):+.4f} ± {np.std(noise):.4f} (should be ~0)")

    # degree-preserving rewiring null for the structural features
    null = {name: {"d_auc": [], "within_bin_auc": []} for name in STRUCTURAL + ["group:structural"]}
    m = G.number_of_edges()
    for r in range(N_NULL):
        Gr = nx.double_edge_swap(G.copy(), nswap=10 * m, max_tries=1000 * m, seed=1000 * t + r)
        nf = structural_features(Gr, seed=t)
        for name in STRUCTURAL:
            X = np.column_stack([ls, nf[name]])
            null[name]["d_auc"].append(cv_auc(oof(X, y, folds), sets, pos) - base_auc)
            null[name]["within_bin_auc"].append(within_bin_auc(nf[name], pos, bins))
        X = np.column_stack([ls] + [nf[c] for c in STRUCTURAL])
        null["group:structural"]["d_auc"].append(cv_auc(oof(X, y, folds), sets, pos) - base_auc)
    out["null"] = null
    for name in STRUCTURAL:
        z = null[name]
        print(f"  null {name:17s} dAUC {np.mean(z['d_auc']):+.3f} (real {out['features'][name]['d_auc']:+.3f})  "
              f"within-bin {np.mean(z['within_bin_auc']):.3f} (real {out['features'][name]['within_bin_auc']:.3f})")
    out["_draws"] = draws
    out["_feats"], out["_pos"] = feats, pos
    return out


def transfer(res) -> tuple[list[dict], dict]:
    """Models fitted at one cutoff, tested at the next (coefficients learned on an earlier
    window only), as dAUC vs strength with a node bootstrap on the test cutoff. Every single
    feature and every group; pooled over the two test cutoffs."""
    rows, draws = [], {}
    models = {f: [f] for f in TEMPORAL + STRUCTURAL} | {"group:" + g: c for g, c in GROUPS.items()}
    for tr, te in zip(res, res[1:]):
        pos = te["_pos"]
        n = len(pos)
        rng = np.random.default_rng(9000 + te["t"])
        boots = [b for b in (rng.integers(n, size=n) for _ in range(N_BOOT)) if pos[b].any() and not pos[b].all()]
        s_te = np.array(te["log_strength"])
        base = np.array([fz.auc(s_te[b], pos[b]) for b in boots])
        for name, cols in models.items():
            Xtr = np.column_stack([tr["log_strength"]] + [tr["_feats"][c] for c in cols])
            Xte = np.column_stack([s_te] + [te["_feats"][c] for c in cols])
            s = predict(Xtr, np.array(tr["y"]), Xte)
            d = np.array([fz.auc(s[b], pos[b]) for b in boots]) - base
            draws.setdefault(name, []).append(d)
            rows.append({"train": tr["t"], "test": te["t"], "model": name,
                         "d_auc": fz.auc(s, pos) - fz.auc(s_te, pos), **interval(d)})
    pooled = {}
    for name in models:
        m = min(map(len, draws[name]))
        avg = np.mean([x[:m] for x in draws[name]], axis=0)
        per = [r["d_auc"] for r in rows if r["model"] == name]
        pooled[name] = {"d_auc": float(np.mean(per)), "per_test": per, **interval(avg)}
        print(f"  transfer {name:19s} " + " / ".join(f"{x:+.3f}" for x in per) +
              f"   pooled {pooled[name]['d_auc']:+.3f} [{pooled[name]['lo']:+.3f}, {pooled[name]['hi']:+.3f}]")
    return rows, pooled


# ---------------------------------------------------------------- attachment kernel

def kernel(keys, year, edges) -> dict:
    """For each year y: nodes of G_{y-1} with degree k, strength s, age, and the number of
    new concepts of year-y papers that attach to them."""
    rows = []
    for yr in range(min(year.values()) + 1, max(year.values()) + 1):
        labels, wedges = fz.frozen_graph(keys, year, edges, yr - 1)
        if len(labels) < KERNEL_MIN_NODES:
            continue
        idx = {v: i for i, v in enumerate(labels)}
        g = werrw.WGraph(len(labels), wedges)
        _, count, _ = fz.window_targets(keys, year, edges, yr - 1, idx, horizon=1)
        if count.sum() == 0:
            continue
        first = {}
        for k in keys:
            if year[k] < yr:
                for x in fz.concepts(edges[k]):
                    first.setdefault(x, year[k])
        age = np.array([yr - 1 - first[v] for v in labels])
        rows += [(yr, d, s, a, c) for d, s, a, c in zip(g.degrees, g.strengths, age, count)]
    R = np.array(rows, float)
    yr, k, s, age, c = R.T
    years = np.unique(yr)

    # descriptive: observed / expected-under-uniform per log-degree bin (per-year uniform share)
    tot = {y: c[yr == y].sum() / (yr == y).sum() for y in years}
    expect = np.array([tot[y] for y in yr])
    kb_edges = np.array([1, 2, 3, 4, 6, 10, 16, 26, 41, 66, 106, 1e9])
    kb = np.searchsorted(kb_edges, k, side="right") - 1
    desc = []
    for b in np.unique(kb):
        m = kb == b
        desc.append({"k_lo": float(kb_edges[b]), "k_mean": float(k[m].mean()), "nodes": int(m.sum()),
                     "observed": float(c[m].sum()), "ratio": float(c[m].sum() / expect[m].sum()),
                     "ratio_se": float(np.sqrt(max(c[m].sum(), 1)) / expect[m].sum())})

    def poisson(logx, with_age):
        cols = [(yr == y).astype(float) for y in years] + [logx]
        ab = np.searchsorted(AGE_BINS, age, side="right") - 1
        if with_age:
            cols += [(ab == j).astype(float) for j in range(1, len(AGE_BINS))]
        X = np.column_stack(cols)

        def f(b):
            z = X @ b
            mu = np.exp(z)
            return np.sum(mu - c * z), X.T @ (mu - c)
        b = optimize.minimize(f, np.r_[np.log(np.maximum([tot[y] for y in years], 1e-3)),
                                       np.zeros(X.shape[1] - len(years))], jac=True, method="L-BFGS-B").x
        mu = np.exp(X @ b)
        Hinv = np.linalg.pinv(X.T @ (X * mu[:, None]))
        V = Hinv @ (X.T @ (X * ((c - mu) ** 2)[:, None])) @ Hinv      # sandwich (overdispersion-robust)
        se = np.sqrt(np.diag(V))
        ny = len(years)
        res = {"alpha": float(b[ny]), "alpha_se": float(se[ny])}
        if with_age:
            res["age_bins"] = AGE_BINS
            res["age_mult"] = [1.0] + np.exp(b[ny + 1:]).tolist()
            res["age_lo"] = [1.0] + np.exp(b[ny + 1:] - 1.96 * se[ny + 1:]).tolist()
            res["age_hi"] = [1.0] + np.exp(b[ny + 1:] + 1.96 * se[ny + 1:]).tolist()
        return res

    out = {"years": [int(years[0]), int(years[-1])], "node_years": len(R),
           "attachments": float(c.sum()), "degree_bins": desc,
           "degree": poisson(np.log(k), False), "degree_age": poisson(np.log(k), True),
           "strength": poisson(np.log(s), False), "strength_age": poisson(np.log(s), True)}
    print(f"kernel: years {out['years']}  node-years {len(R)}  attachments {c.sum():.0f}")
    for key in ["degree", "degree_age", "strength", "strength_age"]:
        r = out[key]
        extra = ("  age mult " + " ".join(f"{a}+:{m:.2f}" for a, m in zip(AGE_BINS, r["age_mult"]))
                 if "age_mult" in r else "")
        print(f"  {key:13s} alpha = {r['alpha']:.3f} ± {r['alpha_se']:.3f}{extra}")
    for d in desc:
        print(f"  k >= {d['k_lo']:4.0f}  nodes {d['nodes']:6d}  obs {d['observed']:5.0f}  "
              f"obs/uniform {d['ratio']:.2f} ± {d['ratio_se']:.2f}")
    return out


# ---------------------------------------------------------------- main

def pool(res, get_draws, get_val, name) -> dict:
    d = [get_draws(r) for r in res]
    m = min(map(len, d))
    avg = np.mean([x[:m] for x in d], axis=0)
    return {"d_auc": float(np.mean([get_val(r) for r in res])), **interval(avg)}


def main():
    keys, year, edges = fz.papers()
    res = []
    for t in CUTOFFS:
        print(f"\nt = {t}")
        res.append(run_cutoff(t, keys, year, edges, boot_seed=8000 + t))

    pooled = {}
    for name in TEMPORAL + STRUCTURAL:
        pooled[name] = pool(res, lambda r: r["_draws"][name], lambda r: r["features"][name]["d_auc"], name) | {
            "within_bin_auc": float(np.mean([r["features"][name]["within_bin_auc"] for r in res]))}
        if name in STRUCTURAL:
            nd = np.mean([r["null"][name]["d_auc"] for r in res], axis=0)
            nw = np.mean([r["null"][name]["within_bin_auc"] for r in res], axis=0)
            pooled[name] |= {"null_d_auc": float(nd.mean()), "null_d_lo": float(np.percentile(nd, 2.5)),
                             "null_d_hi": float(np.percentile(nd, 97.5)),
                             "null_within_bin_auc": float(nw.mean()),
                             "null_within_lo": float(np.percentile(nw, 2.5)),
                             "null_within_hi": float(np.percentile(nw, 97.5))}
    for gname in GROUPS:
        pooled["group:" + gname] = pool(res, lambda r: r["_draws"]["group:" + gname],
                                        lambda r: r["groups"][gname]["d_auc"], gname)
    nd = np.mean([r["null"]["group:structural"]["d_auc"] for r in res], axis=0)
    pooled["group:structural"] |= {"null_d_auc": float(nd.mean()), "null_d_lo": float(np.percentile(nd, 2.5)),
                                   "null_d_hi": float(np.percentile(nd, 97.5))}
    print("\npooled over cutoffs (dAUC vs strength; within-strength-bin AUC)")
    for name, p in pooled.items():
        nl = (f"   null dAUC {p['null_d_auc']:+.3f} [{p['null_d_lo']:+.3f}, {p['null_d_hi']:+.3f}]"
              if "null_d_auc" in p else "")
        wb = f"  within-bin {p['within_bin_auc']:.3f}" if "within_bin_auc" in p else ""
        print(f"  {name:19s} {p['d_auc']:+.3f} [{p['lo']:+.3f}, {p['hi']:+.3f}]{wb}{nl}")

    print("\nout-of-time (fit 2005 -> test 2010 / fit 2010 -> test 2015)")
    tr, tr_pooled = transfer(res)
    print()
    ker = kernel(keys, year, edges)

    for r in res:
        for k in ["_draws", "_feats", "_pos", "X", "y", "log_strength"]:
            r.pop(k)
    sub.save_json("frozen_features.json", {
        "cutoffs": res, "pooled": pooled, "transfer": tr, "transfer_pooled": tr_pooled, "kernel": ker,
        "temporal": TEMPORAL, "structural": STRUCTURAL, "growth_years": GROWTH,
        "folds": FOLDS, "cv_reps": CV_REPS, "l2": L2, "n_bins": N_BINS, "n_null": N_NULL})


if __name__ == "__main__":
    main()
