"""Frozen-graph test for the directed walk (same design as the weighted variant's frozen.py).

G_t = directed claim multigraph from papers with year <= t, on the same node set as the
weighted frozen test (concepts in non-self-loop claims up to t), so the targets are
identical: the known concepts that the next 5 years' new concepts attach to by a claim in
their introducing paper. Cutoffs 2005 / 2010 / 2015.

Walk scores are exact expected visit counts of the dw = 0 chain (start distribution =
concept tokens of the last 1 or 3 years of papers, as in frozen.py). A sink step teleports
uniformly, back to the start distribution ("restart"), or to the concepts of the last 1
or 3 years of papers ("recent1y" / "recent3y": teleport to recently active concepts). Lengths 0..10,000
plus the matched length (concept tokens in the window). Baselines: undirected strength
(in + out claim edges), in-strength, out-strength, and the stationary visit rate of the
uniform-teleport chain (the long-walk limit).

Direction of attachment: entry points are split into upstream (a known concept with a
claim pointing to the new concept, known -> new) and downstream (new -> known), to see
whether in- or out-strength predicts which side a node attaches on.

Usage:  python3 frozen_directed.py     (writes results/frozen.json)
"""
from __future__ import annotations

import numpy as np
from scipy import stats

import dgraph as dg
from dgraph import wfrozen as wf

CUTOFFS = wf.CUTOFFS
HORIZON = wf.HORIZON
N_BOOT = wf.N_BOOT
LENGTHS = wf.SWEEP_LENGTHS
START_YEARS = [1, 3]


def frozen_digraph(keys, year, edges, t):
    labels, _ = wf.frozen_graph(keys, year, edges, t)
    idx = {v: i for i, v in enumerate(labels)}
    de = [(idx[a], idx[b]) for k in keys if year[k] <= t for a, b in edges[k] if a != b]
    return labels, idx, dg.DGraph(len(labels), de)


def directed_targets(keys, year, edges, t, idx):
    """Per known node: counts of new concepts entering through it as upstream (known ->
    new) and downstream (new -> known) entry point, same new-concept rule as
    frozen.window_targets."""
    seen = set(idx)
    up, down = np.zeros(len(idx)), np.zeros(len(idx))
    for k in keys:
        if not (t < year[k] <= t + HORIZON):
            continue
        ms = wf.concepts(edges[k])
        for u in ms:
            if u in seen:
                continue
            for v in {idx[a] for a, b in edges[k] if b == u and a in idx}:
                up[v] += 1
            for v in {idx[b] for a, b in edges[k] if a == u and b in idx}:
                down[v] += 1
        seen |= set(ms)
    return up, down


def token_dist(tokens, n) -> np.ndarray:
    return np.bincount(tokens, minlength=n) / len(tokens)


def exact_sweep(g, focus, T, tele, pos, strength, boots, base) -> list[dict]:
    """tele: the teleport distribution (where a walker at a sink lands)."""
    PT, sink, _ = dg.transition_T(g, "uniform", None)
    p0 = token_dist(focus, g.n)
    lengths = sorted(set(LENGTHS) | {T})
    want = set(lengths)
    rows, p, v = [], p0.copy(), p0.copy()
    for L in range(lengths[-1] + 1):
        if L > 0:
            p = PT @ p + p[sink].sum() * tele
            v += p
        if L in want:
            rows.append({"L": L, "matched": L == T, "auc": wf.auc(v, pos),
                         "rho_strength": float(stats.spearmanr(v, strength)[0]),
                         "draws": [wf.auc(v[b], pos[b]) - s for b, s in zip(boots, base)]})
    return rows


def run_cutoff(t, keys, year, edges) -> dict:
    labels, idx, g = frozen_digraph(keys, year, edges, t)
    n = g.n
    T, count, entries = wf.window_targets(keys, year, edges, t, idx)
    pos = count > 0
    up, down = directed_targets(keys, year, edges, t, idx)
    strength = g.strengths
    rng = np.random.default_rng(6000 + t)
    boots = [b for b in (rng.integers(n, size=n) for _ in range(N_BOOT)) if pos[b].any() and not pos[b].all()]
    base = [wf.auc(strength[b], pos[b]) for b in boots]
    pi = dg.stationary(g, "uniform")
    scores = {"strength": strength, "in-strength": g.indeg.astype(float),
              "out-strength": g.outdeg.astype(float), "stationary (uniform)": pi}
    out = {"t": t, "N_t": n, "K_t": int(g.outdeg.sum()), "sinks": int(g.sink.sum()),
           "teleport_share": float(pi[g.sink].sum()), "walk_T": T,
           "entry_points": int(pos.sum()), "upstream": int((up > 0).sum()),
           "downstream": int((down > 0).sum()), "predictors": {}, "sweep": {}}
    for name, s in scores.items():
        d = [wf.auc(s[b], pos[b]) - b0 for b, b0 in zip(boots, base)]
        out["predictors"][name] = {
            "auc": wf.auc(s, pos), "auc_upstream": wf.auc(s, up > 0), "auc_downstream": wf.auc(s, down > 0),
            "d_auc": wf.auc(s, pos) - wf.auc(strength, pos), "draws": d}
    # start window x teleport target. "restart" = back to the start window's own tokens;
    # "recent{k}y" = to the concept tokens of the last k years of papers (data-defined
    # recent activity), whatever the start window
    toks = {yrs: wf.focus_tokens(keys, year, edges, idx, t, yrs) for yrs in START_YEARS}
    for yrs in START_YEARS:
        targets = {"uniform": np.full(n, 1.0 / n), "restart": token_dist(toks[yrs], n)}
        targets |= {f"recent{k}y": token_dist(toks[k], n) for k in START_YEARS if k != yrs}
        for name, tele in targets.items():
            out["sweep"][f"{yrs}y/{name}"] = exact_sweep(g, toks[yrs], T, tele, pos, strength, boots, base)
    m = next(r for r in out["sweep"]["1y/uniform"] if r["matched"])
    print(f"t = {t}  N_t = {n}  sinks = {out['sinks']}  teleport share = {out['teleport_share']:.2f}  "
          f"entry points = {out['entry_points']} (up {out['upstream']}, down {out['downstream']})  "
          f"walk 1y/uniform at matched L = {T}: AUC {m['auc']:.3f}")
    for name, p in out["predictors"].items():
        print(f"  {name:21s} AUC {p['auc']:.3f}  upstream {p['auc_upstream']:.3f}  downstream {p['auc_downstream']:.3f}")
    return out


def pool(res, get) -> dict:
    d = [get(r)["draws"] for r in res]
    m = min(map(len, d))
    avg = np.mean([x[:m] for x in d], axis=0)
    return {"lo": float(np.percentile(avg, 2.5)), "hi": float(np.percentile(avg, 97.5))}


def main():
    if not CUTOFFS:
        print(f"no usable cutoff for domain {dg.base.DOMAIN!r}")
        dg.save_json("frozen.json", {"cutoffs": [], "note": "no usable cutoff"})
        return
    keys, year, edges = wf.papers()
    res = [run_cutoff(t, keys, year, edges) for t in CUTOFFS]
    s_auc = np.mean([r["predictors"]["strength"]["auc"] for r in res])
    pooled = {"predictors": {}, "sweep": {}}
    for name in res[0]["predictors"]:
        pooled["predictors"][name] = {
            "d_auc": float(np.mean([r["predictors"][name]["auc"] for r in res]) - s_auc),
            **pool(res, lambda r: r["predictors"][name]),
            **{k: float(np.mean([r["predictors"][name][k] for r in res])) for k in ("auc", "auc_upstream", "auc_downstream")}}
        p = pooled["predictors"][name]
        print(f"pooled {name:21s} AUC {p['auc']:.3f}  ΔAUC vs strength {p['d_auc']:+.3f} [{p['lo']:+.3f}, {p['hi']:+.3f}]"
              f"  upstream {p['auc_upstream']:.3f}  downstream {p['auc_downstream']:.3f}")
    for key in res[0]["sweep"]:
        rows = []
        for L in LENGTHS:
            per = [next(x for x in r["sweep"][key] if x["L"] == L) for r in res]
            rows.append({"L": L, "auc": [x["auc"] for x in per], "rho_strength": [x["rho_strength"] for x in per],
                         "d_mean": float(np.mean([x["auc"] for x in per]) - s_auc), **pool(res, lambda r, L=L: next(
                             x for x in r["sweep"][key] if x["L"] == L))})
            print(f"sweep {key:12s} L={L:6d}  AUC " + " / ".join(f"{a:.3f}" for a in rows[-1]["auc"]) +
                  f"  ΔAUC {rows[-1]['d_mean']:+.3f} [{rows[-1]['lo']:+.3f}, {rows[-1]['hi']:+.3f}]  "
                  f"rho(visits, strength) " + " / ".join(f"{a:.2f}" for a in rows[-1]["rho_strength"]))
        pooled["sweep"][key] = rows
    for r in res:
        for p in r["predictors"].values():
            p.pop("draws")
        for rows in r["sweep"].values():
            for x in rows:
                x.pop("draws")
    dg.save_json("frozen.json", {"cutoffs": res, "pooled": pooled, "lengths": LENGTHS,
                                 "start_years": START_YEARS, "horizon": HORIZON})


if __name__ == "__main__":
    main()
