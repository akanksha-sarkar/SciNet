"""Directed multigraph ERRW on the signaling claim graph (third variant).

Four walk variants, a 2x2 ablation of what happens at a sink and where the walk starts:

  uniform/earliest   teleport to a uniformly random concept; start at the earliest paper's concept (primary)
  uniform/random     teleport uniformly; random start node
  restart/earliest   jump back to the start (SRC@orth); only the 819 concepts reachable from it
  restart/random     jump back to the walk's own random start

Stages (each writes results/<stage>.json; later stages read earlier ones):
  table1  substrate stats (sinks, sources, parallel and reciprocated edges, reachability,
          dw = 0 teleport rate), empirical beta
  sweep   beta(dw) and teleport share for every variant x sequence mode at length T
  fit     dw* matching the empirical beta per variant/mode/window, re-verified at dw*,
          plus 500-walk dw = 0 references with bootstrap SE
  corr    f(dt), M_l, H(n) for the literature and the primary variant vs glob/loc nulls
  order   discovery order of every node (dw = 0 walks with uniform teleport, run to cover)
          vs the order concepts first appear in the literature, with graph-only baselines

Usage:  python3 run.py [stage ...]      (no args = all stages)
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor

import networkx as nx
import numpy as np
from scipy import stats

import dgraph as dg
from dgraph import errw, wrun

SEQ_MODES = wrun.SEQ_MODES
DW_GRID = wrun.DW_GRID
REPS = wrun.REPS
WINDOWS = wrun.WINDOWS
VARIANTS = [(tp, st) for tp in dg.TELEPORTS for st in ("earliest", "random")]
PRIMARY = "uniform/earliest"
RW_REPS, N_BOOT = 500, 200
ORDER_REPS = 500


def vkey(teleport: str, start: str) -> str:
    return f"{teleport}/{start}"


def graph():
    labels, edges, _ = dg.claim_edges()
    return labels, edges, dg.DGraph(len(labels), edges)


def start_index(labels, start: str) -> int | None:
    return labels.index(dg.earliest_start(labels)[1]) if start == "earliest" else None


# ---------------------------------------------------------------- table1

def stage_table1():
    labels, edges, g = graph()
    _, _, n_self = dg.claim_edges()
    n = len(labels)
    s0 = start_index(labels, "earliest")
    pairs = {}
    for a, b in edges:
        pairs[(a, b)] = pairs.get((a, b), 0) + 1
    D = nx.DiGraph()
    D.add_nodes_from(range(n))
    D.add_edges_from(pairs)
    reach = nx.descendants(D, s0) | {s0}
    pi_u = dg.stationary(g, "uniform")
    pi_r = dg.stationary(g, "restart", s0)
    U = D.to_undirected()
    sub_stats = {
        "N": n, "K_kg_edges": len(edges), "self_loops_dropped": n_self,
        "ordered_pairs": len(pairs),
        "frac_edges_parallel": float(sum(m for m in pairs.values() if m > 1) / len(edges)),
        "reciprocated_pairs": int(sum(1 for a, b in pairs if (b, a) in pairs)),
        "sinks": int(g.sink.sum()), "sources": int(((g.indeg == 0) & (g.outdeg > 0)).sum()),
        "isolated": int(((g.indeg == 0) & (g.outdeg == 0)).sum()),
        "out_deg_mean": float(g.outdeg.mean()),
        "weak_components": nx.number_weakly_connected_components(D),
        "largest_weak": len(max(nx.weakly_connected_components(D), key=len)),
        "largest_scc": len(max(nx.strongly_connected_components(D), key=len)),
        "nontrivial_sccs": sum(1 for c in nx.strongly_connected_components(D) if len(c) > 1),
        "reachable_from_start": len(reach),
        "teleport_share_uniform": float(pi_u[g.sink].sum()),
        "teleport_share_restart": float(pi_r[g.sink].sum()),
        "C_undirected": nx.average_clustering(U),
    }
    start = {"node": labels[s0], "paper": dg.earliest_start(labels)[0],
             "outdeg": int(g.outdeg[s0]), "indeg": int(g.indeg[s0])}
    print(sub_stats)
    print("start", start)
    seqs = {}
    for mode in SEQ_MODES:
        s = dg.base.sequence(mode)
        S = errw.heaps_curve(s)
        seqs[mode] = {"T": len(s), "distinct": int(S[-1]),
                      "beta": {w: errw.fit_beta(S, lo, hi) for w, (lo, hi) in WINDOWS.items()},
                      "S": S.tolist()}
        print(mode, {k: v for k, v in seqs[mode].items() if k != "S"})
    dg.save_json("table1.json", {"substrate": sub_stats, "start": start, "sequences": seqs})


# ---------------------------------------------------------------- sweep / fit

def _sim(args):
    key, T, dw, reps, seed, start, teleport = args
    labels, edges, g = graph()
    mean, curves, tele = dg.simulate(g, T, dw, reps, seed, start, teleport)
    return key, T, dw, wrun.betas(mean, curves), mean, tele


def jobs_for(labels, T, dw, seed, variants=VARIANTS, reps=REPS):
    return [(vkey(tp, st), T, dw, reps, seed, start_index(labels, st), tp) for tp, st in variants]


def stage_sweep():
    t1 = dg.load_json("table1")
    labels, _, _ = graph()
    jobs = [j for mode in SEQ_MODES for k, dw in enumerate(DW_GRID)
            for j in jobs_for(labels, t1["sequences"][mode]["T"], dw, 1000 + k)]
    out = {}
    with ProcessPoolExecutor() as ex:
        for key, T, dw, b, _, tele in ex.map(_sim, jobs):
            out.setdefault(f"{key}/T={T}", []).append({"dw": dw, "teleport_share": tele, **b})
            print(f"{key:18s} T={T:5d} dw={dw:<10g} tele={tele:.2f} " + "  ".join(
                f"{w}: {b[w]['beta']:.3f} ±{b[w]['beta_sd']:.3f}" for w in WINDOWS))
    for v in out.values():
        v.sort(key=lambda c: c["dw"])
    dg.save_json("sweep.json", out)


def _rw(args):
    key, T, dw, _, seed, start, teleport = args
    labels, edges, g = graph()
    mean, curves, tele = dg.simulate(g, T, 0.0, RW_REPS, seed, start, teleport)
    rng = np.random.default_rng(seed)
    boot = [curves[rng.integers(len(curves), size=len(curves))].mean(axis=0) for _ in range(N_BOOT)]
    b = {w: {"beta": errw.fit_beta(mean, lo, hi),
             "beta_se": float(np.std([errw.fit_beta(m, lo, hi) for m in boot]))}
         for w, (lo, hi) in WINDOWS.items()}
    return key, T, b, mean, tele


def stage_fit():
    t1, sw = dg.load_json("table1"), dg.load_json("sweep")
    labels, _, _ = graph()
    jobs, keys, out = [], [], {}
    for tp, st in VARIANTS:
        v = vkey(tp, st)
        for mode in SEQ_MODES:
            T = t1["sequences"][mode]["T"]
            curve = sw[f"{v}/T={T}"]
            for w in WINDOWS:
                target = t1["sequences"][mode]["beta"][w]
                dw = wrun.invert(curve, w, target)
                key = f"{v}/{mode}/{w}"
                if dw is None:
                    top = max(curve, key=lambda c: c[w]["beta"])
                    bot = min(curve, key=lambda c: c[w]["beta"])
                    out[key] = {"T": T, "beta_target": target, "dw": None,
                                "beta_max": top[w]["beta"], "beta_max_dw": top["dw"],
                                "beta_min": bot[w]["beta"], "beta_at_0": curve[0][w]["beta"]}
                    print(f"{key}: target {target:.3f} unreachable "
                          f"(beta range {bot[w]['beta']:.3f}-{top[w]['beta']:.3f})")
                    continue
                jobs += jobs_for(labels, T, dw, 7, [(tp, st)])
                keys.append((key, w, target))
    rw_jobs = [j for mode in SEQ_MODES for j in jobs_for(labels, t1["sequences"][mode]["T"], 0.0, 3)]
    with ProcessPoolExecutor() as ex:
        for (key, w, target), (_, T_, dw, b, mean, tele) in zip(keys, ex.map(_sim, jobs)):
            out[key] = {"T": T_, "beta_target": target, "dw": dw, "beta_sim": b[w]["beta"],
                        "beta_sd": b[w]["beta_sd"], "beta_sim_all": b, "teleport_share": tele,
                        "S_mean": mean.tolist()}
            print(f"{key}: target {target:.3f}  dw*={dw:.4g}  sim beta={b[w]['beta']:.3f} "
                  f"±{b[w]['beta_sd']:.3f}  tele={tele:.2f}")
        for v, T_, b, mean, tele in ex.map(_rw, rw_jobs):
            mode = next(m for m in SEQ_MODES if t1["sequences"][m]["T"] == T_)
            out[f"{v}/{mode}/rw"] = {"T": T_, "dw": 0.0, "reps": RW_REPS, "beta": b,
                                     "teleport_share": tele, "S_mean": mean.tolist()}
            print(f"{v}/{mode} dw=0 ({RW_REPS} walks): tele={tele:.2f}  " + "  ".join(
                f"{w}: {b[w]['beta']:.3f} ±{b[w]['beta_se']:.3f} (target "
                f"{t1['sequences'][mode]['beta'][w]:.3f})" for w in WINDOWS))
    dg.save_json("fit.json", out)


# ---------------------------------------------------------------- corr

def stage_corr():
    fit = dg.load_json("fit")
    rng = np.random.default_rng(42)
    labels, _, g = graph()
    s0 = start_index(labels, "earliest")
    out = {}
    for mode in SEQ_MODES:
        data = dg.base.sequence(mode)
        out[f"data/{mode}"] = wrun.corr_block(data, rng)
        f = fit[f"{PRIMARY}/{mode}/early"]
        if f["dw"] is not None:
            out[f"errw/{mode}"] = wrun.corr_block(dg.walk(g, len(data) - 1, f["dw"], rng, s0).tolist(), rng)
            out[f"errw/{mode}"]["dw"] = f["dw"]
        out[f"rw/{mode}"] = wrun.corr_block(dg.walk(g, len(data) - 1, 0.0, rng, s0).tolist(), rng)
        for src in ("data", "errw", "rw"):
            if f"{src}/{mode}" not in out:
                continue
            b = out[f"{src}/{mode}"]
            print(f"{src:5s}/{mode:9s}", "  ".join(
                f"{n}: med dt={b[n]['interevent_median']:.0f} H={b[n]['entropy_mean']:.3f} "
                f"M2={b[n]['M_l'][1]} M30={b[n]['M_l'][-1]}" for n in ("real", "loc", "glob")))
    out["ls"] = wrun.LS
    dg.save_json("corr.json", out)


# ---------------------------------------------------------------- order

def stage_order():
    rng = np.random.default_rng(11)
    labels, _, g = graph()
    lit_rank, lit_year = wrun.literature_order(labels)
    strength = g.strengths
    instr, outstr = g.indeg.astype(float), g.outdeg.astype(float)
    pi = dg.stationary(g, "uniform")
    out = {"labels": labels, "lit_rank": lit_rank.tolist(), "lit_year": lit_year.tolist(),
           "strength": strength.tolist(), "variants": {}, "baselines": {}}
    for st in ("earliest", "random"):
        ranks = dg.cover_order(g, ORDER_REPS, rng, start_index(labels, st))
        assert (ranks < g.n).all(), "a walk failed to cover the graph"
        out["variants"][vkey("uniform", st)] = wrun.order_summary(lit_rank, ranks, strength)
    for name, score in [("strength", -strength), ("in-strength", -instr), ("out-strength", -outstr),
                        ("stationary visit rate", -pi)]:
        out["baselines"][name] = wrun.order_summary(lit_rank, wrun.tie_broken(score, rng, 100), strength)
    out["baselines"]["random"] = wrun.order_summary(lit_rank, wrun.tie_broken(np.zeros(g.n), rng, 100), strength)
    mr = np.array(out["variants"][PRIMARY]["mean_rank"])
    out["decomposition"] = {
        "rho_walk_vs_strength": float(stats.spearmanr(mr, -strength)[0]),
        "rho_walk_vs_instrength": float(stats.spearmanr(mr, -instr)[0]),
        "rho_walk_vs_outstrength": float(stats.spearmanr(mr, -outstr)[0]),
        "rho_walk_vs_stationary": float(stats.spearmanr(mr, -pi)[0]),
        "partial_rho_given_strength": wrun.partial_spearman_multi(lit_rank, mr, [-strength]),
        "partial_rho_given_in_and_out": wrun.partial_spearman_multi(lit_rank, mr, [-instr, -outstr]),
        "rho_lit_vs_in": float(stats.spearmanr(lit_rank, -instr)[0]),
        "rho_lit_vs_out": float(stats.spearmanr(lit_rank, -outstr)[0]),
    }
    print(out["decomposition"])
    for name, d in [*out["variants"].items(), *out["baselines"].items()]:
        print(f"{name:22s} rho(mean rank)={d['rho_mean_rank']:+.3f}  rho per order="
              f"{d['rho_per_order']:+.3f}±{d['rho_per_order_sd']:.3f}  partial|strength="
              f"{d['partial_rho_given_strength']:+.3f}  overlap@" + " ".join(
                  f"{n}={v:.2f}" for n, v in d["overlap_at"].items()))
    dg.save_json("order.json", out)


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
