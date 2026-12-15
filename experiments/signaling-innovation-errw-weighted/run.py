"""Structure-preserving ERRW on the signaling claim graph.

Four walk variants on the claim graph's largest component, a 2x2 ablation:

  weighted/earliest    w0 = edge multiplicity, start at the earliest paper's concept  (primary)
  weighted/random      w0 = edge multiplicity, random start node
  unweighted/earliest  w0 = 1, start at the earliest paper's concept
  unweighted/random    w0 = 1, random start  (= the base experiment's `kg` substrate)

Stages (each writes results/<stage>.json; later stages read earlier ones):
  table1  substrate stats, multiplicity distribution, start node, empirical beta
  sweep   beta(dw) for every variant x sequence mode at the empirical length T
  fit     dw* matching the empirical beta per variant/mode/window, re-verified at dw*,
          plus the dw = 0 curve for each variant
  corr    f(dt), M_l, H(n) for the literature and the primary variant vs glob/loc nulls
  order   discovery order of every node (dw = 0 walks run to cover) vs the order concepts
          first appear in the literature, with graph-only baseline orderings

Usage:  python3 run.py [stage ...]      (no args = all stages)
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor

import networkx as nx
import numpy as np
from scipy import stats

import substrate as sub
import werrw
import errw  # base experiment (on sys.path via substrate)
import correlations as cr

SEQ_MODES = ["distinct", "mentions"]
DW_GRID = [0.0] + np.geomspace(1e-2, 1e3, 31).round(6).tolist()
REPS = 50
WINDOWS = {"full": (10, None), "early": (10, sub.base.early_t())}   # early: t <= 1000 on signaling
VARIANTS = [("weighted", "earliest"), ("weighted", "random"),
            ("unweighted", "earliest"), ("unweighted", "random")]
PRIMARY = "weighted/earliest"


def vkey(weighting: str, start: str) -> str:
    return f"{weighting}/{start}"


def graphs() -> dict[str, tuple[list[str], list[tuple[int, int, float]]]]:
    return {w: sub.claim_graph(weighted=(w == "weighted")) for w in ("weighted", "unweighted")}


def start_index(labels, start: str) -> int | None:
    return labels.index(sub.earliest_start(labels)[1]) if start == "earliest" else None


def betas(mean: np.ndarray, curves: np.ndarray) -> dict:
    """{window: {beta of the mean curve, sd of per-walk betas}}."""
    return {w: {"beta": errw.fit_beta(mean, lo, hi),
                "beta_sd": float(np.std([errw.fit_beta(c, lo, hi) for c in curves]))}
            for w, (lo, hi) in WINDOWS.items()}


# ---------------------------------------------------------------- table1

def stage_table1():
    gs = graphs()
    labels, wedges = gs["weighted"]
    G = nx.Graph()
    G.add_weighted_edges_from(wedges)
    w = np.array([x for _, _, x in wedges])
    strength = np.array([d for _, d in G.degree(weight="weight")])
    pk, node = sub.earliest_start(labels)
    s0 = labels.index(node)
    sub_stats = {
        "N": G.number_of_nodes(),
        "K_pairs": G.number_of_edges(),
        "K_kg_edges": int(w.sum()),
        "frac_pairs_multi": float((w > 1).mean()),
        "frac_weight_on_multi": float(w[w > 1].sum() / w.sum()),
        "w_max": int(w.max()),
        "w_hist": {int(k): int(v) for k, v in zip(*np.unique(w, return_counts=True))},
        "k_mean": 2 * G.number_of_edges() / G.number_of_nodes(),
        "s_mean": float(strength.mean()),
        "C": nx.average_clustering(G),
        "C_weighted": nx.average_clustering(G, weight="weight"),
        "L": nx.average_shortest_path_length(G),
    }
    start = {"paper": pk, "node": node, "degree": G.degree(s0),
             "strength": G.degree(s0, weight="weight"),
             "degree_rank": int((np.array([d for _, d in G.degree()]) > G.degree(s0)).sum()) + 1}
    print(sub_stats)
    print("start", start)
    seqs = {}
    for mode in SEQ_MODES:
        s = sub.base.sequence(mode)
        S = errw.heaps_curve(s)
        seqs[mode] = {"T": len(s), "distinct": int(S[-1]),
                      "beta": {w_: errw.fit_beta(S, lo, hi) for w_, (lo, hi) in WINDOWS.items()},
                      "first_token": s[0], "S": S.tolist()}
        print(mode, {k: v for k, v in seqs[mode].items() if k != "S"})
    sub.save_json("table1.json", {"substrate": sub_stats, "start": start, "sequences": seqs})


# ---------------------------------------------------------------- sweep

def _sim(args):
    key, wedges, n, T, dw, reps, seed, start = args
    mean, curves = werrw.simulate(werrw.WGraph(n, wedges), T, dw, reps, seed, start)
    return key, T, dw, betas(mean, curves), mean


def jobs_for(gs, T, dw, seed, variants=VARIANTS):
    out = []
    for weighting, start in variants:
        labels, wedges = gs[weighting]
        out.append((vkey(weighting, start), wedges, len(labels), T, dw, REPS, seed,
                    start_index(labels, start)))
    return out


def stage_sweep():
    t1 = sub.load_json("table1")
    gs = graphs()
    # common random numbers: every variant sees the same seed at a given (T, dw)
    jobs = [j for mode in SEQ_MODES for k, dw in enumerate(DW_GRID)
            for j in jobs_for(gs, t1["sequences"][mode]["T"], dw, 1000 + k)]
    out = {}
    with ProcessPoolExecutor() as ex:
        for key, T, dw, b, _ in ex.map(_sim, jobs):
            out.setdefault(f"{key}/T={T}", []).append({"dw": dw, **b})
            print(f"{key:20s} T={T:5d} dw={dw:<10g} " + "  ".join(
                f"{w}: {b[w]['beta']:.3f} ±{b[w]['beta_sd']:.3f}" for w in WINDOWS))
    for v in out.values():
        v.sort(key=lambda c: c["dw"])
    sub.save_json("sweep.json", out)


# ---------------------------------------------------------------- fit

def invert(curve: list[dict], window: str, target: float) -> float | None:
    """dw at which the beta(dw) curve first crosses target, by log-linear interpolation
    over dw > 0. None if target is out of range."""
    pts = [(c["dw"], c[window]["beta"]) for c in curve if c["dw"] > 0]
    for (d0, b0), (d1, b1) in zip(pts, pts[1:]):
        if (b0 - target) * (b1 - target) <= 0 and b0 != b1:
            x = np.log(d0) + (target - b0) / (b1 - b0) * (np.log(d1) - np.log(d0))
            return float(np.exp(x))
    return None


def stage_fit():
    t1, sw = sub.load_json("table1"), sub.load_json("sweep")
    gs = graphs()
    jobs, keys, out = [], [], {}
    for weighting, start in VARIANTS:
        v = vkey(weighting, start)
        for mode in SEQ_MODES:
            T = t1["sequences"][mode]["T"]
            curve = sw[f"{v}/T={T}"]
            for w in WINDOWS:
                target = t1["sequences"][mode]["beta"][w]
                dw = invert(curve, w, target)
                key = f"{v}/{mode}/{w}"
                if dw is None:
                    top = max(curve, key=lambda c: c[w]["beta"])
                    out[key] = {"T": T, "beta_target": target, "dw": None,
                                "beta_max": top[w]["beta"], "beta_max_dw": top["dw"]}
                    print(f"{key}: target {target:.3f} unreachable "
                          f"(max beta {top[w]['beta']:.3f} at dw={top['dw']:g})")
                    continue
                jobs += jobs_for(gs, T, dw, 7, [(weighting, start)])
                keys.append((key, w, target))
    # dw = 0 reference per variant and mode, with enough walks to pin down beta(0)
    rw_jobs = [j for mode in SEQ_MODES
               for j in jobs_for(gs, t1["sequences"][mode]["T"], 0.0, 3)]
    with ProcessPoolExecutor() as ex:
        for (key, w, target), (_, T_, dw, b, mean) in zip(keys, ex.map(_sim, jobs)):
            out[key] = {"T": T_, "beta_target": target, "dw": dw, "beta_sim": b[w]["beta"],
                        "beta_sd": b[w]["beta_sd"], "beta_sim_all": b, "S_mean": mean.tolist()}
            print(f"{key}: target {target:.3f}  dw*={dw:.4g}  "
                  f"sim beta={b[w]['beta']:.3f} ±{b[w]['beta_sd']:.3f}")
        for v, T_, b, mean in ex.map(_rw, rw_jobs):
            mode = next(m for m in SEQ_MODES if t1["sequences"][m]["T"] == T_)
            out[f"{v}/{mode}/rw"] = {"T": T_, "dw": 0.0, "reps": RW_REPS, "beta": b,
                                     "S_mean": mean.tolist()}
            print(f"{v}/{mode} dw=0 ({RW_REPS} walks): " + "  ".join(
                f"{w}: {b[w]['beta']:.3f} ±{b[w]['beta_se']:.3f} (target "
                f"{t1['sequences'][mode]['beta'][w]:.3f})" for w in WINDOWS))
    sub.save_json("fit.json", out)


RW_REPS, N_BOOT = 500, 200


def _rw(args):
    """dw = 0 walks: beta of the mean S(t) with a bootstrap-over-walks standard error."""
    key, wedges, n, T, dw, _, seed, start = args
    mean, curves = werrw.simulate(werrw.WGraph(n, wedges), T, dw, RW_REPS, seed, start)
    rng = np.random.default_rng(seed)
    boot = [curves[rng.integers(len(curves), size=len(curves))].mean(axis=0) for _ in range(N_BOOT)]
    b = {w: {"beta": errw.fit_beta(mean, lo, hi),
             "beta_se": float(np.std([errw.fit_beta(m, lo, hi) for m in boot]))}
         for w, (lo, hi) in WINDOWS.items()}
    return key, T, b, mean


# ---------------------------------------------------------------- corr

LS = list(range(1, 31))
N_NULL = 10


def corr_block(seq, rng) -> dict:
    """Measures for seq plus mean-of-N_NULL scalar summaries for each null (curves from
    the first null draw). Same as the base experiment's run.corr_block."""
    out = {"real": cr.summarize(seq, LS)}
    for null, fn in [("glob", cr.reshuffle_global), ("loc", cr.reshuffle_local)]:
        draws = [cr.summarize(fn(seq, rng), LS) for _ in range(N_NULL)]
        d = dict(draws[0])
        for k in ("interevent_median", "interevent_mean", "entropy_mean"):
            d[k] = float(np.mean([x[k] for x in draws]))
            d[k + "_sd"] = float(np.std([x[k] for x in draws]))
        out[null] = d
    return out


def stage_corr():
    fit = sub.load_json("fit")
    rng = np.random.default_rng(42)
    labels, wedges = graphs()["weighted"]
    g = werrw.WGraph(len(labels), wedges)
    s0 = start_index(labels, "earliest")
    out = {}
    for mode in SEQ_MODES:
        data = sub.base.sequence(mode)
        out[f"data/{mode}"] = corr_block(data, rng)
        f = fit[f"{PRIMARY}/{mode}/early"]
        if f["dw"] is not None:
            out[f"errw/{mode}"] = corr_block(werrw.walk(g, len(data) - 1, f["dw"], rng, s0).tolist(), rng)
            out[f"errw/{mode}"]["dw"] = f["dw"]
        out[f"rw/{mode}"] = corr_block(werrw.walk(g, len(data) - 1, 0.0, rng, s0).tolist(), rng)
        for src in ("data", "errw", "rw"):
            if f"{src}/{mode}" not in out:
                continue
            b = out[f"{src}/{mode}"]
            print(f"{src:5s}/{mode:9s}", "  ".join(
                f"{n}: med dt={b[n]['interevent_median']:.0f} H={b[n]['entropy_mean']:.3f} "
                f"M2={b[n]['M_l'][1]} M30={b[n]['M_l'][-1]}" for n in ("real", "loc", "glob")))
    out["ls"] = LS
    sub.save_json("corr.json", out)


# ---------------------------------------------------------------- order

ORDER_REPS = 500
OVERLAP_AT = [10, 30, 100, 300, 1000]


def literature_order(labels) -> tuple[np.ndarray, np.ndarray]:
    """Per node: rank of first appearance in the literature among the graph's nodes
    (0 = SRC@orth), and the year of that first appearance."""
    idx = {v: k for k, v in enumerate(labels)}
    years = sub.base.paper_order()
    rank, year, r = np.full(len(labels), -1), np.zeros(len(labels), dtype=int), 0
    for pk, ms in sub.base.paper_concepts():
        for x in ms:
            i = idx.get(x)
            if i is not None and rank[i] < 0:
                rank[i], year[i], r = r, years[pk][0], r + 1
    assert r == len(labels), "every graph node should appear in the dated literature"
    return rank, year


def overlap_curve(lit_rank: np.ndarray, ranks: np.ndarray) -> np.ndarray:
    """ranks: (reps, n) permutations. out[r, n-1] = |first n of literature ∩ first n of
    ordering r| / n, via: v is in both iff max(lit_rank[v], ranks[r, v]) < n."""
    n = len(lit_rank)
    m = np.maximum(ranks, lit_rank[None, :])
    hits = np.cumsum(np.apply_along_axis(np.bincount, 1, m, minlength=n), axis=1)
    return hits / np.arange(1, n + 1)


def tie_broken(score: np.ndarray, rng, reps: int) -> np.ndarray:
    """(reps, n) orderings by ascending score with ties broken at random."""
    out = np.empty((reps, len(score)), dtype=np.int64)
    for r in range(reps):
        o = np.lexsort((rng.random(len(score)), score))
        out[r, o] = np.arange(len(score))
    return out


def partial_spearman(x, y, z) -> float:
    """Spearman rho(x, y) controlling for z (rank-based first-order partial correlation)."""
    rxy, rxz, ryz = (stats.spearmanr(a, b)[0] for a, b in [(x, y), (x, z), (y, z)])
    return float((rxy - rxz * ryz) / np.sqrt((1 - rxz**2) * (1 - ryz**2)))


def partial_spearman_multi(x, y, zs) -> float:
    """Spearman rho(x, y) controlling for several covariates: Pearson correlation of the
    rank residuals after regressing each rank vector on the covariates' ranks."""
    Z = np.column_stack([np.ones(len(x))] + [stats.rankdata(z) for z in zs])
    res = [stats.rankdata(v) - Z @ np.linalg.lstsq(Z, stats.rankdata(v), rcond=None)[0] for v in (x, y)]
    return float(np.corrcoef(*res)[0, 1])


def order_summary(lit_rank, ranks, strength) -> dict:
    """Agreement between the literature's discovery order and `ranks` (reps, n)."""
    mean_rank = ranks.mean(axis=0)
    per = np.array([stats.spearmanr(lit_rank, r)[0] for r in ranks])
    ov = overlap_curve(lit_rank, ranks)
    return {
        "rho_mean_rank": float(stats.spearmanr(lit_rank, mean_rank)[0]),
        "rho_per_order": float(per.mean()), "rho_per_order_sd": float(per.std()),
        "partial_rho_given_strength": partial_spearman(lit_rank, mean_rank, -strength),
        "overlap_mean": ov.mean(axis=0).tolist(),
        "overlap_lo": np.percentile(ov, 5, axis=0).tolist(),
        "overlap_hi": np.percentile(ov, 95, axis=0).tolist(),
        "overlap_at": {n: float(ov[:, n - 1].mean()) for n in OVERLAP_AT if n <= ov.shape[1]},
        "mean_rank": mean_rank.tolist(),
    }


def stage_order():
    rng = np.random.default_rng(11)
    gs = graphs()
    labels, wedges = gs["weighted"]
    g = werrw.WGraph(len(labels), wedges)
    lit_rank, lit_year = literature_order(labels)
    strength, degree = g.strengths, g.degrees.astype(float)
    s0 = start_index(labels, "earliest")
    hops = nx.single_source_shortest_path_length(nx.Graph([(a, b) for a, b, _ in wedges]), s0)
    hop = np.array([hops[i] for i in range(g.n)], dtype=float)
    out = {"labels": labels, "lit_rank": lit_rank.tolist(), "lit_year": lit_year.tolist(),
           "strength": strength.tolist(), "variants": {}, "baselines": {}}

    for weighting, start in VARIANTS:
        lab, we = gs[weighting]
        gg = werrw.WGraph(len(lab), we)
        ranks = werrw.cover_order(gg, ORDER_REPS, rng, start_index(lab, start))
        assert (ranks < gg.n).all(), "a walk failed to cover the graph"
        out["variants"][vkey(weighting, start)] = order_summary(lit_rank, ranks, strength)
    # graph-only orderings; ties (many nodes share a degree) broken at random, 100 draws
    for name, score in [("strength", -strength), ("degree", -degree),
                        ("hops, ties by strength", hop - 1e-6 * strength)]:
        out["baselines"][name] = order_summary(lit_rank, tie_broken(score, rng, 100), strength)
    out["baselines"]["random"] = order_summary(lit_rank, tie_broken(np.zeros(g.n), rng, 100), strength)

    # what the primary walk's expected order is made of, and what it adds beyond that
    mr = np.array(out["variants"][PRIMARY]["mean_rank"])
    out["decomposition"] = {
        "rho_walk_vs_strength": float(stats.spearmanr(mr, -strength)[0]),
        "rho_walk_vs_hops": float(stats.spearmanr(mr, hop)[0]),
        "rho_lit_vs_hops": float(stats.spearmanr(lit_rank, hop)[0]),
        "rho_lit_vs_strength": float(stats.spearmanr(lit_rank, -strength)[0]),
        "rho_lit_vs_strength_plus_hops": float(stats.spearmanr(
            lit_rank, stats.rankdata(-strength) + stats.rankdata(hop))[0]),
        "partial_rho_given_strength_and_hops": partial_spearman_multi(lit_rank, mr, [-strength, hop]),
        "rho_year_vs_walk": float(stats.spearmanr(lit_year, mr)[0]),
    }
    out["by_period"] = []
    for lo, hi in [(1988, 2000), (2000, 2008), (2008, 2014), (2014, 2020), (2020, 2027)]:
        m = (lit_year >= lo) & (lit_year < hi)
        out["by_period"].append({"years": f"{lo}-{hi - 1}", "n": int(m.sum()),
                                 "median_walk_rank": float(np.median(mr[m])),
                                 "median_strength": float(np.median(strength[m])),
                                 "median_hops": float(np.median(hop[m]))})
    print(out["decomposition"])
    for r in out["by_period"]:
        print(r)

    # concepts the primary walk most over- / under-anticipates, by log rank ratio
    lr = np.log((mr + 1) / (lit_rank + 1))
    row = lambda i: {"node": labels[i], "lit_rank": int(lit_rank[i]), "year": int(lit_year[i]),
                     "walk_mean_rank": float(mr[i]), "strength": float(strength[i]),
                     "degree": int(degree[i])}
    out["walk_late"] = [row(i) for i in np.argsort(-lr)[:12]]
    out["walk_early"] = [row(i) for i in np.argsort(lr)[:12]]
    out["rho_year_vs_walk"] = float(stats.spearmanr(lit_year, mr)[0])

    for name, d in [*out["variants"].items(), *out["baselines"].items()]:
        print(f"{name:22s} rho(mean rank)={d['rho_mean_rank']:+.3f}  rho per order="
              f"{d['rho_per_order']:+.3f}±{d['rho_per_order_sd']:.3f}  partial|strength="
              f"{d['partial_rho_given_strength']:+.3f}  overlap@" + " ".join(
                  f"{n}={v:.2f}" for n, v in d["overlap_at"].items()))
    for k in ("walk_late", "walk_early"):
        print(k)
        for r in out[k]:
            print("  ", r)
    sub.save_json("order.json", out)


STAGES = {"table1": stage_table1, "sweep": stage_sweep, "fit": stage_fit, "corr": stage_corr,
          "order": stage_order}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stages", nargs="*", help=" | ".join(STAGES))
    stages = ap.parse_args().stages or list(STAGES)
    for s in stages:
        if s not in STAGES:
            ap.error(f"unknown stage {s!r}")
    for s in stages:
        STAGES[s]()
