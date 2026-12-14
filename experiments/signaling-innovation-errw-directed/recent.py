"""Directed ERRW with teleport to recently active concepts.

At a sink the walker jumps to a concept it visited among its last W tokens (dgraph.walk,
teleport="recent"; W = None means its whole history). Recency is the walk's own: the
generative walk has no calendar, and teleporting to the literature's recent concepts would
feed it the literature's own discoveries. Start: the earliest paper's concept (SRC).

Stages (results/recent_<stage>.json):
  sweep   beta(dw) and teleport share for each window W, both sequence modes
  fit     dw* per W / mode / window, re-verified; 500-walk dw = 0 references
  corr    burstiness (f(dt), M_l, H(n)) at dw = 0 for each W, distinct sequence, plus
          the best-fitting W at its dw*

Usage:  python3 recent.py [stage ...]
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import dgraph as dg
import run
from dgraph import errw, wrun

WINDOWS_W = [10, 30, 100, 300, 1000, None]
RW_REPS, N_BOOT = 500, 200


def wkey(W) -> str:
    return "all" if W is None else str(W)


def _sim(args):
    W, T, dw, reps, seed = args
    labels, _, g = run.graph()
    s0 = run.start_index(labels, "earliest")
    mean, curves, tele = dg.simulate(g, T, dw, reps, seed, s0, "recent", W)
    return W, T, dw, wrun.betas(mean, curves), mean, tele, curves


def stage_sweep():
    t1 = dg.load_json("table1")
    jobs = [(W, t1["sequences"][m]["T"], dw, run.REPS, 1000 + k)
            for m in run.SEQ_MODES for k, dw in enumerate(run.DW_GRID) for W in WINDOWS_W]
    out = {}
    with ProcessPoolExecutor() as ex:
        for W, T, dw, b, mean, tele, _ in ex.map(_sim, jobs):
            out.setdefault(f"W={wkey(W)}/T={T}", []).append(
                {"dw": dw, "teleport_share": tele, "S_end": float(mean[-1]), **b})
            print(f"W={wkey(W):>4s} T={T:5d} dw={dw:<10g} tele={tele:.2f} S(T)={mean[-1]:6.0f} " + "  ".join(
                f"{w}: {b[w]['beta']:.3f}" for w in run.WINDOWS))
    for v in out.values():
        v.sort(key=lambda c: c["dw"])
    dg.save_json("recent_sweep.json", out)


def stage_fit():
    t1, sw = dg.load_json("table1"), dg.load_json("recent_sweep")
    jobs, keys, out = [], [], {}
    for W in WINDOWS_W:
        for mode in run.SEQ_MODES:
            T = t1["sequences"][mode]["T"]
            curve = sw[f"W={wkey(W)}/T={T}"]
            for w in run.WINDOWS:
                target = t1["sequences"][mode]["beta"][w]
                dw = wrun.invert(curve, w, target)
                key = f"W={wkey(W)}/{mode}/{w}"
                if dw is None:
                    out[key] = {"T": T, "beta_target": target, "dw": None,
                                "beta_max": max(c[w]["beta"] for c in curve),
                                "beta_at_0": curve[0][w]["beta"]}
                    print(f"{key}: target {target:.3f} unreachable (max {out[key]['beta_max']:.3f})")
                    continue
                jobs.append((W, T, dw, run.REPS, 7))
                keys.append((key, w, target))
    rw_jobs = [(W, t1["sequences"][m]["T"], 0.0, RW_REPS, 3) for m in run.SEQ_MODES for W in WINDOWS_W]
    with ProcessPoolExecutor() as ex:
        for (key, w, target), (_, T, dw, b, mean, tele, _) in zip(keys, ex.map(_sim, jobs)):
            out[key] = {"T": T, "beta_target": target, "dw": dw, "beta_sim": b[w]["beta"],
                        "beta_sd": b[w]["beta_sd"], "teleport_share": tele, "S_mean": mean.tolist()}
            print(f"{key}: target {target:.3f}  dw*={dw:.4g}  sim beta={b[w]['beta']:.3f} "
                  f"±{b[w]['beta_sd']:.3f}  tele={tele:.2f}")
        for W, T, _, _, mean, tele, curves in ex.map(_sim, rw_jobs):
            mode = next(m for m in run.SEQ_MODES if t1["sequences"][m]["T"] == T)
            rng = np.random.default_rng(3)
            boot = [curves[rng.integers(len(curves), size=len(curves))].mean(axis=0) for _ in range(N_BOOT)]
            b = {w: {"beta": errw.fit_beta(mean, lo, hi),
                     "beta_se": float(np.std([errw.fit_beta(m, lo, hi) for m in boot]))}
                 for w, (lo, hi) in run.WINDOWS.items()}
            out[f"W={wkey(W)}/{mode}/rw"] = {"T": T, "dw": 0.0, "reps": RW_REPS, "beta": b,
                                             "teleport_share": tele, "S_mean": mean.tolist()}
            print(f"W={wkey(W)}/{mode} dw=0 ({RW_REPS} walks): tele={tele:.2f} S(T)={mean[-1]:.0f}  " + "  ".join(
                f"{w}: {b[w]['beta']:.3f} ±{b[w]['beta_se']:.3f} (target {t1['sequences'][mode]['beta'][w]:.3f})"
                for w in run.WINDOWS))
    dg.save_json("recent_fit.json", out)


def _corr(args):
    W, dw, seed, data = args
    labels, _, g = run.graph()
    s0 = run.start_index(labels, "earliest")
    rng = np.random.default_rng(seed)
    return W, dw, wrun.corr_block(dg.walk(g, len(data) - 1, dw, rng, s0, "recent", window=W).tolist(), rng)


def stage_corr():
    fit = dg.load_json("recent_fit")
    data = dg.base.sequence("distinct")
    jobs = [(W, 0.0, 50 + i, data) for i, W in enumerate(WINDOWS_W)]
    jobs += [(W, fit[f"W={wkey(W)}/distinct/early"]["dw"], 80 + i, data) for i, W in enumerate(WINDOWS_W)
             if fit[f"W={wkey(W)}/distinct/early"]["dw"] is not None]
    out = {}
    with ProcessPoolExecutor() as ex:
        for W, dw, b in ex.map(_corr, jobs):
            out[f"W={wkey(W)}/dw={dw:.4g}"] = b | {"W": wkey(W), "dw": dw}
            T = len(data)
            print(f"W={wkey(W):>4s} dw={dw:<7.3g} med dt real/loc {b['real']['interevent_median']:.0f}/"
                  f"{b['loc']['interevent_median']:.0f}  H {b['real']['entropy_mean']:.3f}/{b['loc']['entropy_mean']:.3f}"
                  f"  repeated pairs {(T - 1) - b['real']['M_l'][1]}/{(T - 1) - b['loc']['M_l'][1]}")
    dg.save_json("recent_corr.json", out)


STAGES = {"sweep": stage_sweep, "fit": stage_fit, "corr": stage_corr}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stages", nargs="*", help=" | ".join(STAGES))
    for s in ap.parse_args().stages or list(STAGES):
        STAGES[s]()
