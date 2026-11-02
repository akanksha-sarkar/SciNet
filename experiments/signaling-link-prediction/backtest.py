"""M3 (part 2) — backtest with stratified K-fold CV x seeds, Table-4-style metrics.

Two modes:

  (default) Within-year CV.  For each (seed, fold): fit on the train folds, score
  the held-out fold. Unranked P/R/F1 use a threshold chosen on the TRAIN predictions
  (max-F1), applied to test. Per-fold ranked P@10/MAP use the raw test scores. In
  addition, the held-out scores are POOLED across folds (one full out-of-fold ranking
  per seed) and AUROC / AP / P@10 / enrichment@1% / recall@100 are computed on that
  pooled ranking and averaged over seeds. Pooled-OOF is the honest way to rank with
  only ~57 positives, and is what the "Link Prediction, Explained" dashboard reports.

  (--temporal) True forecast.  Train on the 2005 influence graph (links closing by
  2010), test on the 2012 graph (links closing by 2017). Train and test never share
  graph state — the honest test of whether the shape predicts the future. Averaged
  over seeds (reported mean +/- std) because the MLP is seed-sensitive at this scale.

Usage:  python3 backtest.py --t 2012 --folds 5 --seeds 5
        python3 backtest.py --temporal --seeds 10
Writes: results/<t>.json  or  results/temporal.json
Needs numpy + scikit-learn (see PLAN.md §7 for the /tmp venv).
"""
from __future__ import annotations

import argparse
import json
import os

import numpy as np
from sklearn.metrics import (
    average_precision_score,
    precision_recall_fscore_support,
    roc_auc_score,
)
from sklearn.model_selection import StratifiedKFold

import common
import features as featmod
import models

# train/test freeze years and the forecast horizon (years) for the temporal mode
TEMPORAL_TRAIN_T = 2005
TEMPORAL_TEST_T = 2012
TEMPORAL_HORIZON = 5  # a gap counts as closed if the link first appears within t+HORIZON


def load_xy(t: int):
    path = os.path.join(common.HERE, "features", f"{t}.jsonl")
    X, y, pairs = [], [], []
    for line in open(path):
        r = json.loads(line)
        X.append(r["feats"]); y.append(r["label"]); pairs.append((r["A"], r["C"]))
    return np.asarray(X, float), np.asarray(y, int), pairs


def _rev(g):
    rev = {}
    for u, vs in g.out.items():
        for v in vs:
            rev.setdefault(v, set()).add(u)
    return rev


def build_xy(t: int, horizon: int | None):
    """Featurize open-2-path candidates at cutoff t, in memory (no jsonl needed).
    Label = 1 iff the pair first appears in (t, t+horizon]; horizon=None => any
    future year (the within-year-CV convention). Used for the temporal split, where
    t=2005/2012 and we need a censored forecast window."""
    import build_dataset as bd
    edges = common.load_influence_edges()
    g = common.freeze(edges, t)
    rev = _rev(g)
    rows, _ = bd.generate_candidates(g)
    X, y = [], []
    for r in rows:
        X.append(featmod.featurize(g, rev, r))
        fy = g.first_year.get((r["A"], r["C"]))
        pos = fy is not None and fy > t and (horizon is None or fy <= t + horizon)
        y.append(1 if pos else 0)
    return np.asarray(X, float), np.asarray(y, int)


# ---- metrics -------------------------------------------------------------

def precision_at_k(y_true: np.ndarray, scores: np.ndarray, k: int = 10) -> float:
    order = np.argsort(-scores, kind="stable")[:k]
    return float(y_true[order].sum()) / k


def enrichment_at(y_true: np.ndarray, scores: np.ndarray, frac: float) -> float:
    """Hit density in the top `frac` of the ranking, over the base positive rate.
    1x = no better than random; Nx = N times as dense in real links up top."""
    order = np.argsort(-scores, kind="stable")
    k = max(1, int(len(scores) * frac))
    base = y_true.mean()
    return float(y_true[order[:k]].mean() / base) if base else 0.0


def recall_at(y_true: np.ndarray, scores: np.ndarray, k: int) -> float:
    order = np.argsort(-scores, kind="stable")[:k]
    return float(y_true[order].sum()) / float(y_true.sum())


def ranked_metrics(y_true: np.ndarray, scores: np.ndarray) -> dict:
    """Threshold-free ranking quality. AUROC via sklearn (tie-averaged
    Mann-Whitney); AP is area under the precision-recall curve."""
    return {
        "AUROC": float(roc_auc_score(y_true, scores)),
        "AP": float(average_precision_score(y_true, scores)),
        "P@10": precision_at_k(y_true, scores, 10),
        "enrich@1%": enrichment_at(y_true, scores, 0.01),
        "recall@100": recall_at(y_true, scores, 100),
    }


def best_f1_threshold(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Threshold on these (train) scores that maximizes F1. Vectorized O(n log n)."""
    P = int(y_true.sum())
    if P == 0:
        return float(scores.max()) + 1.0  # never predict positive
    order = np.argsort(-scores, kind="stable")
    ys = y_true[order]
    ss = scores[order]
    tp = np.cumsum(ys)
    fp = np.cumsum(1 - ys)
    f1 = 2 * tp / (2 * tp + fp + (P - tp))   # FN = P - TP
    valid = np.ones(len(ss), bool)
    valid[:-1] = ss[1:] != ss[:-1]
    f1 = np.where(valid, f1, -1.0)
    return float(ss[int(np.argmax(f1))])


def eval_scores(y_test, train_scores, test_scores, y_train, fixed_threshold=None):
    thr = fixed_threshold if fixed_threshold is not None else best_f1_threshold(y_train, train_scores)
    pred = (test_scores >= thr).astype(int)
    p, r, f, _ = precision_recall_fscore_support(y_test, pred, average="binary", zero_division=0)
    return {
        "F1": f, "precision": p, "recall": r,
        "P@10": precision_at_k(y_test, test_scores, 10),
        "MAP": average_precision_score(y_test, test_scores),
    }


def _agg(runs, keys):
    return {k: {"mean": float(np.mean([r[k] for r in runs])),
               "std": float(np.std([r[k] for r in runs]))} for k in keys}


# ---- within-year CV ------------------------------------------------------

def run(t: int, folds: int, seeds: int):
    X, y, _ = load_xy(t)
    rate = y.mean()
    acc = {m: [] for m in models.MODELS + ["random", "transitive"]}
    pooled = {m: [] for m in models.MODELS + ["random"]}   # pooled-OOF ranked metrics / seed

    for seed in range(seeds):
        skf = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed)
        rng = np.random.default_rng(seed)
        oof = {m: np.zeros(len(y)) for m in models.MODELS}
        oof_rand = np.zeros(len(y))
        for tr, te in skf.split(X, y):
            Xtr, Xte, ytr, yte = X[tr], X[te], y[tr], y[te]
            for name in models.MODELS:
                clf = models.make_model(name, seed)
                clf.fit(Xtr, ytr)
                s_tr = clf.predict_proba(Xtr)[:, 1]
                s_te = clf.predict_proba(Xte)[:, 1]
                acc[name].append(eval_scores(yte, s_tr, s_te, ytr))
                oof[name][te] = s_te
            # baselines (per-fold)
            s_te = models.scores_random(ytr, len(yte), rng)
            s_tr = rng.random(len(ytr))
            acc["random"].append(eval_scores(yte, s_tr, s_te, ytr))
            oof_rand[te] = s_te
            s_te = models.scores_all_positive(len(yte))
            acc["transitive"].append(
                eval_scores(yte, np.ones(len(ytr)), s_te, ytr, fixed_threshold=1.0)
            )
        # pooled out-of-fold ranking for this seed
        for name in models.MODELS:
            pooled[name].append(ranked_metrics(y, oof[name]))
        pooled["random"].append(ranked_metrics(y, oof_rand))

    thr_metrics = ["F1", "precision", "recall", "P@10", "MAP"]
    pool_metrics = ["AUROC", "AP", "P@10", "enrich@1%", "recall@100"]
    summary = {
        "t": t, "folds": folds, "seeds": seeds, "mode": "cv",
        "n_candidates": int(len(y)), "n_positives": int(y.sum()),
        "positive_rate": float(rate),
        "models": {},
    }
    for name, runs in acc.items():
        summary["models"][name] = {"perfold": _agg(runs, thr_metrics)}
        if name in pooled:
            summary["models"][name]["pooled"] = _agg(pooled[name], pool_metrics)
    return summary


# ---- temporal forecast ---------------------------------------------------

def run_temporal(seeds: int):
    Xtr, ytr = build_xy(TEMPORAL_TRAIN_T, TEMPORAL_HORIZON)   # closes by 2010
    Xte, yte = build_xy(TEMPORAL_TEST_T, TEMPORAL_HORIZON)    # closes by 2017
    per = {m: [] for m in models.MODELS + ["random"]}
    for seed in range(seeds):
        rng = np.random.default_rng(seed)
        for name in models.MODELS:
            clf = models.make_model(name, seed)
            clf.fit(Xtr, ytr)
            per[name].append(ranked_metrics(yte, clf.predict_proba(Xte)[:, 1]))
        per["random"].append(ranked_metrics(yte, rng.random(len(yte))))
    pool_metrics = ["AUROC", "AP", "P@10", "enrich@1%", "recall@100"]
    return {
        "mode": "temporal",
        "train_t": TEMPORAL_TRAIN_T, "test_t": TEMPORAL_TEST_T, "horizon": TEMPORAL_HORIZON,
        "seeds": seeds,
        "n_train": int(len(ytr)), "n_pos_train": int(ytr.sum()),
        "n_test": int(len(yte)), "n_pos_test": int(yte.sum()),
        "positive_rate": float(yte.mean()),
        "models": {name: _agg(runs, pool_metrics) for name, runs in per.items()},
    }


def _print_pooled(title, mdict, order):
    print(f"\n{title}")
    cols = ["AUROC", "AP", "P@10", "enrich@1%", "recall@100"]
    print(f"{'model':12s}" + "".join(f"{c:>14}" for c in cols))
    for name in order:
        if name not in mdict:
            continue
        m = mdict[name]
        print(f"{name:12s}" + "".join(f"{m[c]['mean']:.3f}±{m[c]['std']:.3f}".rjust(14) for c in cols))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--t", type=int, default=2012)
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--seeds", type=int, default=5)
    ap.add_argument("--temporal", action="store_true", help="run the 2005->2012 forecast instead of CV")
    args = ap.parse_args()

    outdir = os.path.join(common.HERE, "results")
    os.makedirs(outdir, exist_ok=True)

    if args.temporal:
        summary = run_temporal(args.seeds)
        path = os.path.join(outdir, "temporal.json")
        json.dump(summary, open(path, "w"), indent=2)
        print(f"temporal {summary['train_t']}->{summary['test_t']} (+{summary['horizon']}y)  "
              f"train {summary['n_train']}/{summary['n_pos_train']} pos   "
              f"test {summary['n_test']}/{summary['n_pos_test']} pos   x{args.seeds} seeds")
        _print_pooled("ranked (test set):", summary["models"], models.MODELS + ["random"])
        print(f"wrote {path}")
        return

    summary = run(args.t, args.folds, args.seeds)
    path = os.path.join(outdir, f"{args.t}.json")
    json.dump(summary, open(path, "w"), indent=2)
    print(f"t={args.t}  {summary['n_candidates']} candidates / {summary['n_positives']} positives"
          f"  (rate {summary['positive_rate']:.4f})  {args.folds}-fold x {args.seeds} seeds")
    _print_pooled("pooled out-of-fold ranking:", {k: v["pooled"] for k, v in summary["models"].items()
                                                   if "pooled" in v}, models.MODELS + ["random"])
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
