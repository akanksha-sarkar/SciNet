# Signaling link prediction (Luo et al. 2018 recreation, IG-only)

Supervised, temporal link prediction on the SciVista `signaling` knowledge graph,
recreating **Luo, Valenzuela-Escárcega, Hahn-Powell & Surdeanu, "Scientific Discovery
as Link Prediction in Influence and Citation Graphs" (TextGraphs-12, 2018)**
(https://aclanthology.org/W18-1701/), using the **influence-graph + corpus** feature
blocks. See `PLAN.md` for the full design and the citation-graph v2 deferral.

## Idea in one paragraph

Freeze the signaling KG as an unsigned directed "influence" graph at a cutoff year `t`.
A *candidate* is an open 2-path: a pair `(A, C)` with some `B` where `A→B` and `B→C`
exist but `A→C` does not. Each candidate is labelled positive if `A→C` later appears in
a paper published after `t`. A classifier predicts those future links from graph-structure
features. This asks: does the shape of the graph around a gap predict that the gap gets
filled? (The paper's answer: yes, far better than assuming transitivity.)

## Pipeline

```
build_dataset.py   # freeze G_t, generate 2-path candidates + temporal labels
features.py        # 15 influence-graph + corpus features per candidate (Table 3)
backtest.py        # AdaBoost / RF / MLP vs baselines; stratified CV x seeds; P/R/F1, P@10, MAP
make_results_table.py
common.py          # data loading + frozen-graph construction
models.py          # classifier factory + baselines
```

Candidates, features, and results are written under `candidates/`, `features/`, `results/`.

## Running

The candidate and feature stages are pure stdlib:

```bash
python3 build_dataset.py --t 2012
python3 features.py      --t 2012
```

The model stage needs numpy + scikit-learn. This repo's `.venv` does not have them and
there is no `pip`/`uv` on PATH, so provision a scratch venv on local `/tmp` (NFS `$HOME`
stalls on heavy I/O — see the session env note):

```bash
VENV=/tmp/$USER-slp-venv
python3 -m venv "$VENV"
curl -sS https://bootstrap.pypa.io/get-pip.py | "$VENV/bin/python"   # no ensurepip here
"$VENV/bin/python" -m pip install numpy scipy scikit-learn
"$VENV/bin/python" backtest.py --t 2012 --folds 5 --seeds 5   # within-year CV
"$VENV/bin/python" backtest.py --temporal --seeds 10          # 2005->2012 forecast
python3 make_results_table.py --t 2012
python3 make_results_table.py --temporal
```

Primary cutoff `t=2012` (matches the paper); `t=2010` is the sensitivity run. The
`--temporal` run writes `results/temporal.json`. The published "Link Prediction,
Explained" dashboard reads the per-candidate scores in `viz/lp_viz_data.json` (CV) and
`viz/lp_temporal.json` (forecast); those are snapshots of a single-seed run and are kept
for reproducing the dashboard, while the tables below average over seeds.

## Data feasibility (current KG: 4,901 edges, 479 papers, full year coverage)

| cutoff `t` | pre-`t` edges | 2-path candidates | positives | neg:pos |
|---|---|---|---|---|
| 2010 | 1,632 | 5,152 | 58 | 88:1 |
| 2012 | 1,917 | 6,526 | 57 | 114:1 |

~100× smaller than the paper's 2M-edge graph, so absolute F1/MAP are not comparable;
the interest is relative — classifiers vs. the random and transitive-closure baselines.

## Results (v1, IG-only)

Two headline numbers were added in v1.1: **AUROC** (rank quality, unaffected by how
rare links are) and the **temporal forecast**. Ranked metrics are computed on the
*pooled out-of-fold* scores — each candidate scored once on its held-out fold, then one
full ranking per seed — which is the honest way to rank with only ~57 positives. The
per-fold threshold metrics (F1/precision/recall) still live in `results/<t>.json` under
`perfold`; regenerate any table with `make_results_table.py`.

> `enrich@1%` = how many times denser the top-1% of the ranking is in real links than the
> pool (1× = chance). `recall@100` = share of all real links caught in the top 100.
> AUROC 0.5 = coin flip. `AP` is area under the precision–recall curve (≈ the old MAP).

### Within-year CV — 5-fold × 5 seeds, pooled OOF, mean ± std

**t = 2010** (base rate 0.0113 — the cleaner cutoff):

| model | AUROC | AP | P@10 | enrich@1% | recall@100 |
|---|---|---|---|---|---|
| AdaBoost | 0.760 ± 0.012 | 0.060 ± 0.008 | 0.120 ± 0.098 | 11.5× ± 0.9 | 0.179 ± 0.030 |
| Random Forest | 0.773 ± 0.022 | 0.075 ± 0.012 | 0.260 ± 0.049 | 11.5× ± 2.6 | 0.159 ± 0.037 |
| MLP (NN) | 0.631 ± 0.031 | 0.061 ± 0.017 | 0.160 ± 0.049 | 13.9× ± 3.1 | 0.176 ± 0.035 |
| Baseline (random) | 0.499 ± 0.018 | 0.012 ± 0.001 | 0.000 ± 0.000 | 0.7× ± 0.9 | 0.007 ± 0.008 |

**t = 2012** (base rate 0.0087 — matches the paper's cutoff):

| model | AUROC | AP | P@10 | enrich@1% | recall@100 |
|---|---|---|---|---|---|
| AdaBoost | 0.777 ± 0.012 | 0.033 ± 0.006 | 0.060 ± 0.049 | 3.5× ± 1.9 | 0.077 ± 0.033 |
| Random Forest | 0.771 ± 0.010 | 0.042 ± 0.007 | 0.000 ± 0.000 | 10.6× ± 2.2 | 0.123 ± 0.025 |
| MLP (NN) | 0.615 ± 0.042 | 0.037 ± 0.013 | 0.160 ± 0.080 | 10.2× ± 3.0 | 0.126 ± 0.030 |
| Baseline (random) | 0.508 ± 0.011 | 0.009 ± 0.001 | 0.000 ± 0.000 | 1.1× ± 0.9 | 0.014 ± 0.007 |

### Temporal forecast — train on 2005 graph (closes by 2010) → test on 2012 graph (closes by 2017)

The honest test: train and test never share graph state. 13 training / 39 test positives;
mean ± std over 10 seeds.

| model | AUROC | AP | P@10 | enrich@1% | recall@100 |
|---|---|---|---|---|---|
| AdaBoost | 0.684 ± 0.000 | 0.028 ± 0.000 | 0.100 ± 0.000 | 10.3× ± 0.0 | 0.128 ± 0.000 |
| Random Forest | 0.719 ± 0.008 | 0.015 ± 0.000 | 0.000 ± 0.000 | 0.3× ± 0.8 | 0.005 ± 0.010 |
| MLP (NN) | 0.474 ± 0.055 | 0.016 ± 0.013 | 0.050 ± 0.067 | 5.1× ± 4.5 | 0.069 ± 0.049 |
| Baseline (random) | 0.522 ± 0.049 | 0.008 ± 0.004 | 0.010 ± 0.030 | 1.0× ± 1.7 | 0.018 ± 0.020 |

**Reading it.** The signal is real but modest, and AUROC is the clearest lens on it:
~0.76–0.78 for AdaBoost/RF under CV vs. 0.50 for random — a real link outranks a random
non-link ~77% of the time. Enrichment makes the same point in the user's language: the
top 1% of ranked gaps is ~10–14× denser in real links than the pool. Under the **temporal
forecast, AUROC drops to 0.68 (AdaBoost) / 0.72 (RF)** — that fall is the distribution
shift CV can't see, so the ~0.70 forecast number is the one to trust. Two caveats land
hard at this scale: (1) **RF ranks well on average but collapses at the top of the
forecast** (enrich@1% ≈ 0, recall@100 ≈ 0) — AdaBoost (enrich 10×, recall@100 0.13) is
the usable model there; (2) **the MLP does not survive the forecast** — averaged over 10
seeds its AUROC is 0.47, *below* chance, so the artifact's single-seed 0.556 was a lucky
draw. With only 13 training positives the MLP is seed noise; report AdaBoost/RF and treat
every temporal number as directional. The paper's AdaBoost MAP 0.68 is far above ours only
because its graph is ~100× larger (57 positives vs. ~5,000).

## Relationship to the LLM experiment

This is the classical / network-science counterpart to a separate LLM experiment
(orrery/rag/graphrag; not included in this repo), on the same substrate and the same
signaling@2018 split, but with engineered graph features + a supervised classifier
instead of an LLM ranker.
