"""M4 — render results/<t>.json (and results/temporal.json) as markdown blocks.

Emits two tables for a CV cutoff — per-fold threshold metrics and pooled
out-of-fold ranking metrics (AUROC etc.) — and, with --temporal, the forecast table.

Usage:  python3 make_results_table.py --t 2012        (stdlib only)
        python3 make_results_table.py --temporal
"""
from __future__ import annotations

import argparse
import json
import os

import common

ORDER = ["adaboost", "rf", "mlp", "random", "transitive"]
LABEL = {"adaboost": "AdaBoost", "rf": "Random Forest", "mlp": "MLP (NN)",
         "random": "Baseline (random)", "transitive": "Baseline (transitive)"}
PERFOLD = ["F1", "precision", "recall", "P@10", "MAP"]
POOLED = ["AUROC", "AP", "P@10", "enrich@1%", "recall@100"]


def _table(models_dict, order, metrics, block):
    print("| model | " + " | ".join(metrics) + " |")
    print("|" + "---|" * (len(metrics) + 1))
    for name in order:
        if name not in models_dict or block not in models_dict[name]:
            continue
        m = models_dict[name][block]
        cells = [f"{m[k]['mean']:.3f} ± {m[k]['std']:.3f}" for k in metrics]
        print(f"| {LABEL[name]} | " + " | ".join(cells) + " |")


def cv(t: int) -> None:
    s = json.load(open(os.path.join(common.HERE, "results", f"{t}.json")))
    head = (f"t={s['t']} — {s['n_candidates']} candidates / {s['n_positives']} positives "
            f"(rate {s['positive_rate']:.4f}), {s['folds']}-fold CV x {s['seeds']} seeds")
    print(f"### Backtest {head}\n")
    print("**Pooled out-of-fold ranking** (threshold-free; the honest ranking at this scale):\n")
    _table(s["models"], ["adaboost", "rf", "mlp", "random"], POOLED, "pooled")
    print("\n**Per-fold threshold metrics** (operating point tuned on train folds):\n")
    _table(s["models"], ORDER, PERFOLD, "perfold")
    print("\n_Paper reference (not directly comparable — 2M-edge graph): "
          "AdaBoost F1 0.27, P 0.54, R 0.18, P@10 0.90, MAP 0.68._")


def temporal() -> None:
    s = json.load(open(os.path.join(common.HERE, "results", "temporal.json")))
    print(f"### Temporal forecast {s['train_t']}→{s['test_t']} (+{s['horizon']}y horizon) — "
          f"train {s['n_train']}/{s['n_pos_train']} pos, test {s['n_test']}/{s['n_pos_test']} pos "
          f"(rate {s['positive_rate']:.4f}), mean ± std over {s['seeds']} seeds\n")
    print("| model | " + " | ".join(POOLED) + " |")
    print("|" + "---|" * (len(POOLED) + 1))
    for name in ["adaboost", "rf", "mlp", "random"]:
        m = s["models"][name]
        cells = [f"{m[k]['mean']:.3f} ± {m[k]['std']:.3f}" for k in POOLED]
        print(f"| {LABEL[name]} | " + " | ".join(cells) + " |")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--t", type=int, default=2012)
    ap.add_argument("--temporal", action="store_true")
    args = ap.parse_args()
    temporal() if args.temporal else cv(args.t)


if __name__ == "__main__":
    main()
