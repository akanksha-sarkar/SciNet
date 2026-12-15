"""Cross-domain summary of the random-walk experiments (run_all.sh must have run).

Reads each experiment's results/domains/<domain>/*.json (results/*.json for signaling) and
writes results/summary.json and results/summary.md here. It also runs one new check, the
within-year tie-break sensitivity. Papers are ordered by (year, tiebreak), and the
tiebreak is PMID for signaling, arXiv ID for llm-post-training and the paper key
(alphabetical) elsewhere. Reshuffling papers within each year 100 times shows how much
of the literature's concept order, and its Heaps exponent, depends on that choice. The
Spearman correlation between the baseline order and a reshuffled one is a ceiling on
how well any model could match the literature order on the available information.

    python3 summarize.py
"""

import importlib
import json
import os
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(HERE)
DIRS = {"base": "signaling-innovation-errw", "weighted": "signaling-innovation-errw-weighted",
        "directed": "signaling-innovation-errw-directed", "first_visit": "signaling-innovation-errw-first-visit"}
DOMAINS = ["signaling", "arxivdigestables", "llm-post-training", "immunology", "moire-materials",
           "scientific-computing", "superconductivity", "surfactants", "gwas-drug-targets",
           "collective-dynamics", "gene-regulatory-networks"]
RESULTS = os.path.join(HERE, "results")
SHUFFLES = 100
MAIN_FIRST_VISIT = ["cooccurrence, random start", "weighted/earliest", "uniform/earliest"]


def load(exp, domain, name):
    sub = "results" if domain == "signaling" else os.path.join("results", "domains", domain)
    p = os.path.join(EXP, DIRS[exp], sub, name + ".json")
    return json.load(open(p)) if os.path.exists(p) else None


def heaps_row(fit, sweep, key):
    """Literature-matching summary for one walk variant on the early window."""
    f = fit.get(f"{key}/distinct/early") if fit else None
    if f is None:
        return None
    T = f["T"]
    curve = sweep[f"{key}/T={T}"]
    b = [c["early"]["beta"] for c in curve]
    return {"target": f["beta_target"], "dw_star": f["dw"], "beta_dw0": b[0],
            "beta_min": min(b), "beta_max": max(b)}


def tiebreak_check(domain, rng):
    """Mean (sd) over within-year shuffles of: Spearman(baseline concept order, shuffled
    order); literature early and full beta."""
    os.environ["SCINET_DOMAIN"] = domain
    sys.path.insert(0, os.path.join(EXP, DIRS["base"]))
    import common
    import errw
    common = importlib.reload(common)
    papers = [(k, list(dict.fromkeys(ms))) for k, ms in common.paper_concepts()]  # distinct, in order
    year = {k: v[0] for k, v in common.paper_order().items()}
    early = common.early_t()

    def seq_of(order):
        out = []
        for k in order:
            out.extend(papers_d[k])
        return out

    def first_rank(seq):
        r = {}
        for x in seq:
            r.setdefault(x, len(r))
        return r

    papers_d = dict(papers)
    keys = [k for k, _ in papers]
    base_seq = seq_of(keys)
    base_rank = first_rank(base_seq)
    concepts = list(base_rank)
    base_r = np.array([base_rank[c] for c in concepts])
    rhos, be, bf = [], [], []
    years = sorted({year[k] for k in keys})
    for _ in range(SHUFFLES):
        order = []
        for y in years:
            ks = [k for k in keys if year[k] == y]
            order.extend(rng.permutation(ks).tolist())
        s = seq_of(order)
        r = first_rank(s)
        rhos.append(stats.spearmanr(base_r, [r[c] for c in concepts])[0])
        S = errw.heaps_curve(s).astype(float)
        be.append(errw.fit_beta(S, 10, early))
        bf.append(errw.fit_beta(S, 10, None))
    S0 = errw.heaps_curve(base_seq).astype(float)
    n_years = len(years)
    return {"papers": len(keys), "years": n_years,
            "papers_per_year_max": max(sum(1 for k in keys if year[k] == y) for y in years),
            "rho_order_mean": float(np.mean(rhos)), "rho_order_sd": float(np.std(rhos)),
            "beta_early_base": errw.fit_beta(S0, 10, early),
            "beta_early_mean": float(np.mean(be)), "beta_early_sd": float(np.std(be)),
            "beta_full_mean": float(np.mean(bf)), "beta_full_sd": float(np.std(bf))}


def summarize(domain, rng):
    b_t1, b_fit, b_sw, b_ord = (load("base", domain, n) for n in ("table1", "fit", "sweep", "order"))
    w_t1, w_fit, w_sw, w_ord, w_fz = (load("weighted", domain, n)
                                      for n in ("table1", "fit", "sweep", "order", "frozen"))
    d_t1, d_fit, d_sw, d_ord, d_fz = (load("directed", domain, n)
                                      for n in ("table1", "fit", "sweep", "order", "frozen"))
    o5 = load("first_visit", domain, "first_visit")
    seq = b_t1["sequences"]["distinct"]
    out = {"domain": domain,
           "data": {"T": seq["T"], "distinct": seq["distinct"], "novelty": seq["distinct"] / seq["T"],
                    "beta_early": seq["beta"]["early"], "beta_full": seq["beta"]["full"],
                    "cooc_lcc": b_t1["substrates"]["cooccurrence"]["N"],
                    "claim_lcc": w_t1["substrate"]["N"],
                    "claim_lcc_share": w_t1["substrate"]["N"] / seq["distinct"],
                    "directed_sinks": d_t1["substrate"]["sinks"], "directed_N": d_t1["substrate"]["N"]},
           "tiebreak": tiebreak_check(domain, rng)}
    out["heaps"] = {
        "base co-occurrence": heaps_row(b_fit, b_sw, "cooccurrence"),
        "base claim": heaps_row(b_fit, b_sw, "kg"),
        "weighted claim": heaps_row(w_fit, w_sw, "weighted/earliest"),
        "directed claim": heaps_row(d_fit, d_sw, "uniform/earliest"),
    }
    # discovery order, full-length (T-token) base walks and cover-time walks
    out["order_full"] = {
        "base co-occurrence": {"walk": b_ord["results"]["cooccurrence/dw=0"]["rho_single"],
                               "degree": b_ord["results"]["cooccurrence/degree"]["rho_single"]},
        "base claim": {"walk": b_ord["results"]["kg/dw=0"]["rho_single"],
                       "degree": b_ord["results"]["kg/degree"]["rho_single"]},
        "weighted claim": {"walk": w_ord["variants"]["weighted/earliest"]["rho_per_order"],
                           "degree": w_ord["baselines"]["strength"]["rho_per_order"]},
        "directed claim": {"walk": d_ord["variants"]["uniform/earliest"]["rho_per_order"],
                           "degree": d_ord["baselines"]["strength"]["rho_per_order"]},
    } if b_ord and w_ord and d_ord else None
    out["first_visit"] = [{k: r[k] for k in ("exp", "variant", "dw", "N", "found_mean", "walks_scored",
                                         "rho", "rho_se", "rho_strength_same_set", "rho_minus_strength",
                                         "rho_minus_strength_sd")}
                      for r in o5["rows"]] if o5 else None
    # frozen-graph test
    fz = {"cutoffs": [c["t"] for c in (w_fz or {}).get("cutoffs", [])]}
    if fz["cutoffs"]:
        fz["entry_points"] = [c["entry_points"] for c in w_fz["cutoffs"]]
        fz["auc_strength"] = float(np.mean([c["predictors"]["strength"]["auc"] for c in w_fz["cutoffs"]]))
        fz["weighted_walk_dw0"] = w_fz["pooled_auc_minus_strength"]["walk δw=0"]
        fz["recent_attention"] = w_fz["pooled_auc_minus_strength"]["recent attention"]
    if d_fz and d_fz.get("cutoffs"):
        e = d_fz["pooled"]["sweep"]["1y/uniform"][-1]
        fz["directed_walk_1y_uniform"] = {"L": e["L"], "mean": e["d_mean"], "lo": e["lo"], "hi": e["hi"]}
    out["frozen"] = fz
    return out


def fmt_heaps(h):
    if h is None:
        return "–"
    if h["dw_star"] is not None:
        return f"δw*={h['dw_star']:.3g}"
    side = "max" if h["target"] > h["beta_max"] else "min"
    return f"none (walk β {side} {h['beta_' + side]:.2f})"


def markdown(rows, alpha):
    L = ["# Random-walk experiments across domains", "",
         "Generated by `summarize.py`. Early-window β and fitted δw* use the walk's own",
         "early window (t ≤ T·1000/4471, i.e. the same fraction of the sequence as signaling's t ≤ 1000).", ""]
    L += ["## Data", "",
          "| domain | papers | years | T | distinct | distinct/T | lit β early | lit β full | co-occ LCC | claim LCC (share) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        d, t = r["data"], r["tiebreak"]
        L.append(f"| {r['domain']} | {t['papers']} | {t['years']} | {d['T']} | {d['distinct']} | {d['novelty']:.2f} | "
                 f"{d['beta_early']:.3f} | {d['beta_full']:.3f} | {d['cooc_lcc']} | {d['claim_lcc']} ({d['claim_lcc_share']:.0%}) |")
    L += ["", "## Within-year tie-break sensitivity", "",
          "| domain | max papers/year | ρ(order, reshuffled order) | lit β early: baseline → reshuffled |",
          "|---|---|---|---|"]
    for r in rows:
        t = r["tiebreak"]
        L.append(f"| {r['domain']} | {t['papers_per_year_max']} | {t['rho_order_mean']:.3f} ± {t['rho_order_sd']:.3f} | "
                 f"{t['beta_early_base']:.3f} → {t['beta_early_mean']:.3f} ± {t['beta_early_sd']:.3f} |")
    if alpha:
        L += ["", f"signaling with alphabetical instead of PMID tiebreak: lit β early "
                  f"{alpha['beta']['early']:.3f}, full {alpha['beta']['full']:.3f}."]
    L += ["", "## Can a walk reproduce the literature's early Heaps exponent?", "",
          "| domain | lit β early | base co-occ | base claim | weighted claim | directed claim |", "|---|---|---|---|---|---|"]
    for r in rows:
        h = r["heaps"]
        L.append(f"| {r['domain']} | {r['data']['beta_early']:.3f} | " + " | ".join(fmt_heaps(h[k]) for k in h) + " |")
    L += ["", "## Discovery order vs literature (Spearman ρ, single walk)", "",
          "Full-length walks (base: T tokens; weighted/directed: until every node is found).",
          "Each cell is walk ρ / degree-or-strength ρ.", "",
          "| domain | base co-occ | base claim | weighted claim | directed claim |", "|---|---|---|---|---|"]
    for r in rows:
        o = r["order_full"]
        L.append(f"| {r['domain']} | " + (" | ".join(f"{o[k]['walk']:.2f} / {o[k]['degree']:.2f}" for k in o)
                                          if o else "–") + " |")
    L += ["", "Walks of T tokens (the literature's length) at δw = 0, ρ over the concepts each walk found, vs the strength order of",
          "the same set (three main settings; all settings are in summary.json).", "",
          "| domain | setting | found / N | walk ρ | strength ρ | walk − strength |", "|---|---|---|---|---|---|"]
    for r in rows:
        for x in r["first_visit"] or []:
            if x["dw"] != 0.0 or x["variant"] not in MAIN_FIRST_VISIT or x["found_mean"] < 20:
                continue
            L.append(f"| {r['domain']} | {x['exp']} {x['variant']} | {x['found_mean']:.0f} / {x['N']} | "
                     f"{x['rho']:.2f} | {x['rho_strength_same_set']:.2f} | {x['rho_minus_strength']:+.2f} |")
    L += ["", "## Frozen-graph test (pooled ΔAUC vs strength, 95% CI)", "",
          "| domain | cutoffs | entry points | strength AUC | weighted walk δw=0 | recent attention | directed walk |",
          "|---|---|---|---|---|---|---|"]
    ci = lambda x: f"{x['mean']:+.3f} [{x['lo']:+.3f}, {x['hi']:+.3f}]" if x else "–"
    for r in rows:
        f = r["frozen"]
        if not f["cutoffs"]:
            L.append(f"| {r['domain']} | none usable | – | – | – | – | – |")
            continue
        L.append(f"| {r['domain']} | {', '.join(map(str, f['cutoffs']))} | {', '.join(map(str, f['entry_points']))} | "
                 f"{f['auc_strength']:.3f} | {ci(f['weighted_walk_dw0'])} | {ci(f['recent_attention'])} | "
                 f"{ci(f.get('directed_walk_1y_uniform'))} |")
    return "\n".join(L) + "\n"


def main():
    rng = np.random.default_rng(0)
    rows = []
    for d in DOMAINS:
        try:
            rows.append(summarize(d, rng))
        except Exception as e:                       # a domain whose runs are missing
            print(f"{d}: skipped ({type(e).__name__}: {e})")
    alpha = load("base", "signaling-alpha", "table1")
    alpha = alpha["sequences"]["distinct"] if alpha else None
    os.makedirs(RESULTS, exist_ok=True)
    json.dump({"domains": rows, "signaling_alpha": alpha}, open(os.path.join(RESULTS, "summary.json"), "w"), indent=1)
    md = markdown(rows, alpha)
    open(os.path.join(RESULTS, "summary.md"), "w").write(md)
    print(md)


if __name__ == "__main__":
    main()
