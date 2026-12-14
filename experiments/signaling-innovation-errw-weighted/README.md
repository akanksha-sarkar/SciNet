# Structure-preserving ERRW on the claim graph

A variant of `../signaling-innovation-errw/` (the Iacopini, Milojević & Latora 2018
recreation). That experiment makes two simplifications. It treats the claim graph as a set
of unique, unit-weight edges, and it starts each walk at a random node. This variant
removes both:

| | base experiment (`kg` substrate) | this variant |
|---|---|---|
| graph | claim graph, undirected, LCC | same |
| parallel edges | collapsed to one edge, w⁰ = 1 | collapsed to one edge, **w⁰ = number of KG edges between the pair** |
| start node | uniform random per walk | **first concept of the earliest paper** (kremer1991 → `SRC@orth`) |
| dynamics | step ∝ w, traversed edge += δw | same |

The start node is also the literature sequence's first token, so walk and literature
begin at the same concept. The base experiment's sequence, Heaps' fitter, correlation
measures and nulls are imported unchanged (`substrate.py` puts that directory on the path).

To separate the two changes, every stage runs a 2×2 ablation: {weighted, unweighted} ×
{earliest start, random start}. `unweighted/random` is the base `kg` setup, and it
reproduces the base `sweep.json` exactly (bit for bit, same seeds), which validates the new
walk code.

## Pipeline

```bash
python3 run.py      # stages: table1 sweep fit corr order   (~4 min on 8 cores)
python3 frozen.py   # frozen-graph test, walk-length and start-window sweeps (~2.5 min)
python3 frozen_features.py  # features beyond strength + attachment kernel (~2 min)
python3 synthetic.py  # synthetic control graphs (~3 min on 8 cores)
python3 synthetic_large.py  # six N = 50,000 graphs (~3 min on 8 cores)
python3 plots.py    # figures/*.png
```

Needs numpy, scipy, networkx, matplotlib. `substrate.py` builds the weighted graph and
the start node, `werrw.py` holds the weighted walk, and `run.py` / `plots.py` follow the
base experiment's stage layout.

## Scoring convention (off-by-one fixed in both experiments)

The base `errw.simulate` used to score a walk with `heaps_curve(walk(T))[1:]`. Its S(t)
therefore counted t + 1 visited nodes, while the literature's S(t) counts t tokens. The
free token inflates S at small t and **lowers every fitted β by about 0.02** (0.851 → 0.865
for the primary walk at δw = 0). `werrw.simulate` scores the first t nodes, so S(1) = 1
for both walk and literature. The base experiment now uses the same convention, and its
results have been regenerated, so the numbers here and there are directly comparable.

## Substrate

| | value |
|---|---|
| nodes (LCC) | 1,773 |
| node pairs (edges) | 3,607 |
| KG edges collapsed into them | 4,732 (33 self-loops dropped) |
| pairs with multiplicity > 1 | 19% of pairs, 38% of total weight |
| max multiplicity | 23 (AKT–mTORC2); then AKT–TSC2 14, LATS2–YAP1 13 |
| ⟨k⟩ / ⟨strength⟩ | 4.07 / 5.34 |
| C / L | 0.073 / 4.62 |
| start node | `SRC@orth`, degree 13 (rank 88 of 1,773), strength 19 |

## Results

### Heaps' exponent (`figures/fig_beta_dw.png`, `figures/fig3_heaps.png`)

Literature, `distinct` sequence (T = 4,471): β = 0.862 on the full curve and 0.868 on the
unsaturated window t ∈ [10, 1000]. Plain random walk (δw = 0), mean of 500 walks, ± bootstrap SE:

| variant | β full | β early | δw* (early, 50-walk sweep) |
|---|---|---|---|
| **weighted / earliest** | 0.808 ± 0.001 | **0.865 ± 0.002** | **0.03, ≈ 0** |
| weighted / random | 0.820 ± 0.002 | 0.884 ± 0.002 | 0.45 |
| unweighted / earliest | 0.822 ± 0.001 | 0.878 ± 0.002 | 0.04 |
| unweighted / random (base setup) | 0.834 ± 0.002 | 0.896 ± 0.003 | 0.64 |

1. **The structure-preserving walk matches the literature's early β without reinforcement.**
   Its β(δw) is flat at about 0.86 (per-point SE ≈ 0.006) from δw = 0 to about 0.15, then
   falls. The interpolated δw* = 0.03 is a crossing within that noise. The data constrain it
   only to δw* ≲ 0.2.
2. **Both changes slow exploration, and their effects roughly add.** Weighting lowers β by
   about 0.013 and the earliest-paper start by about 0.018. Multiplicity concentrates the
   walk on heavily studied pairs (AKT–mTORC2, LATS–YAP), and those pairs are exactly the
   ones the literature keeps returning to. Starting in the SRC/RAS neighbourhood, which the
   field started from, keeps the walk near the well-connected core early on. With both
   changes the graph structure already supplies the slowdown that the base model needed
   δw to produce.
3. **The full-curve fit is still impossible.** At most β = 0.81 against 0.862, for the
   same reason as in the base experiment. The walk's discovery rate decays after
   t ≈ 1000 as it uses up the 1,773-node component, while the literature keeps naming new
   concepts at a constant rate (`fig3_heaps.png` b).

`mentions` sequence (T = 9,802, early β = 0.774): the primary variant needs δw* = 2.4.
All four variants fall in 2.4–3.2 there, so the start and weighting matter much less once
the target sits well below the plain walk.

### Correlations (`figures/fig4_corr.png`)

`distinct` sequence, primary variant at δw = 0 (its best fit) vs the literature. Nulls are
the base experiment's loc/glob reshuffles, 10 draws each.

| sequence | median Δt (real / loc / glob) | mean H (real / loc / glob) | repeated length-2 windows (real / loc) |
|---|---|---|---|
| literature | 282 / 291 / 332 | 0.647 / 0.649 / 0.694 | 214 / 26 |
| weighted walk, earliest, δw = 0 | **78** / 192 / 218 | **0.598** / 0.725 / 0.744 | **1,520** / 105 |
| same at δw* = 0.03 | 78 / 195 / 229 | 0.583 / 0.725 / 0.739 | 1,508 / 112 |

Matching β does not fix the temporal mismatch. **The walk is bursty even with no
reinforcement**, while the literature sits on its loc null. The source is the substrate:
the claim graph has ⟨k⟩ ≈ 4, so a walker often steps straight back (A → B → A). That
produces the spike at Δt = 2 and about 7× more repeated pairs than the literature. On
the dense co-occurrence network in the base experiment, the plain walk was close to its
nulls, and the burstiness came from δw. Here it comes from the sparse graph itself.

### Discovery order vs the literature (`figures/fig5_order.png`)

Heaps' law only counts *how many* concepts have appeared. This section asks *which*
concepts appear, and in what order. The literature order ranks each of the 1,773 graph
concepts by its first appearance (papers by year then PMID, claim order within a paper).
To rank every node, each walk runs at δw = 0, the primary variant's best fit, until it has
visited all of them. That takes about 313k steps; at T = 4,471 a walk has seen only about
970 nodes. A node's walk rank is its first-visit index. The comparison uses 500 walks per
variant, against graph-only orderings that need no walk at all.

| ordering | Spearman ρ with literature order | overlap of first 100 | overlap of first 1,000 |
|---|---|---|---|
| **weighted walk, earliest start: expected order** | **0.47** | | |
| weighted walk, earliest start: single walk | 0.32 ± 0.03 | 0.23 | 0.65 |
| weighted, random start / unweighted, earliest start | 0.47 / 0.47 | 0.21 / 0.21 | 0.65 / 0.65 |
| unweighted, random start (base setup) | 0.45 | 0.19 | 0.65 |
| rank by strength | 0.45 | 0.41 | 0.67 |
| rank by degree | 0.42 | 0.37 | 0.67 |
| rank by hop distance from SRC | 0.38 | 0.44* | 0.70* |
| strength + hops (rank sum) | 0.48 | | |
| random order | 0.00 | 0.06 | 0.56 |

"Expected order" ranks nodes by their mean first-visit index over 500 walks; "single walk"
is the mean ± sd of ρ over individual walks. Overlap is the share of the literature's first n
concepts that are also among the ordering's first n. \*Hop ties broken by strength.

1. **The walk recovers the literature's order only moderately, and graph statistics do
   at least as well.** The expected walk order gets ρ = 0.47. Any single walk, which is what
   the model actually generates, gets 0.32. Ranking by strength alone gets 0.45. The early
   set is where the walk is weakest: of the literature's first 100 concepts, a walk finds
   23% among its own first 100, against 41% for a strength ranking and 44% for hop
   distance.
2. **The walk's order is mostly hub-ness.** Its expected rank correlates ρ = 0.87 with
   strength and 0.64 with hops from SRC. Controlling for both, its partial correlation with
   the literature drops to **0.06**. The walk adds almost nothing about *which* concept
   comes next beyond "big hubs and SRC's neighbourhood first".
3. **Weighting and the start node barely change the order.** ρ ranges over 0.445–0.470
   across the four variants. The earliest start helps only the first ~10 concepts (overlap
   at n = 10: 0.18 vs 0.04), and largely by construction, since the walk and the literature
   both begin at SRC.
4. **39% of concepts carry no order information for the walk.** The 695 concepts with a
   single edge all get an expected walk rank of about 1,120, whenever the literature
   introduced them. They form the horizontal band in panel (a).
5. **The mismatches are systematic, not noise.** The walk finds **late-arriving hubs
   early**: mTORC1 and rapamycin (introduced in 2006–08, literature rank ~420–520, walk rank
   ~75), YAP1 (2010), PD-L1 (2017) and NLRP3 (2019). It finds **early, thinly connected
   concepts late**: HRAS, GRB2, JUNB and SERPINE1 (1992–93, literature rank < 12, walk rank
   300–1,100). Graph centrality records how much attention a concept *eventually* got in
   this corpus. It does not record when the concept arrived: a field can introduce a
   concept late and then write about it heavily, as with mTOR, Hippo, immune checkpoints
   and inflammasomes.

By period of first appearance (median expected walk rank / median strength): 1988–99,
337 / 13 · 2000–07, 676 / 4 · 2008–13, 919 / 2 · 2014–19, 1,079 / 2 · 2020–26, 1,114 / 1.
Earlier concepts do sit more centrally, and that is where all of ρ comes from. See the
exposure caveat below.

### Frozen-graph test: no future information (`frozen.py`, `figures/fig6_frozen.png`)

The order comparison above uses a graph built from every paper, so degree partly encodes
how long a concept has been around. This test freezes the graph at a cutoff year t and
uses only what was known then.

**Setup**
- **Graph.** G_t is the weighted claim graph from papers up to year t, all components.
- **What is predicted.** A concept first mentioned after t is not in G_t, so no walk on
  G_t can reach it. What can be predicted is *where it attaches*. A new concept's entry
  points are the concepts known at t that the introducing paper links to it by a claim.
  Concepts attached only to other new concepts have no entry point; 50–72% of new concepts
  per window do have one.
- **Walk.** It starts where the field is at t: a random concept token from year-t papers.
  It runs as many steps as the literature produces concept tokens in the next 5 years.
  Each known node is scored by its expected visits over 300 walks. Runs use δw ∈ {0, 0.3, 3, 30}.
- **Baselines, all from G_t.** Strength, degree, recent attention (papers mentioning the
  concept in t−2…t), hop distance from the year-t concepts, and random.
- **Metrics.** AUC for "becomes an entry point"; hit@k, the share of new concepts with an
  entry point among the top k; and a paired bootstrap over nodes (1,000 draws) for AUC
  differences.

| cutoff → window | known concepts | walk steps | new concepts (with an entry point) | known concepts that became entry points |
|---|---|---|---|---|
| 2005 → 2006–10 | 417 | 1,109 | 447 (238) | 127 |
| 2010 → 2011–15 | 864 | 752 | 294 (212) | 136 |
| 2015 → 2016–20 | 1,158 | 1,319 | 582 (291) | 180 |

| predictor | AUC 2005 / 2010 / 2015 | hit@50 (mean) | ΔAUC vs strength, pooled [95% CI] |
|---|---|---|---|
| **walk, δw = 0** | 0.69 / 0.69 / 0.69 | 0.45 | **−0.002 [−0.012, +0.007]** |
| walk, δw = 0.3 | 0.68 / 0.69 / 0.69 | 0.45 | −0.006 [−0.017, +0.004] |
| walk, δw = 3 | 0.69 / 0.71 / 0.68 | 0.45 | −0.003 [−0.018, +0.014] |
| walk, δw = 30 | 0.69 / 0.64 / 0.61 | 0.39 | −0.047 [−0.074, −0.018] |
| strength | 0.67 / 0.71 / 0.70 | 0.46 | — |
| degree | 0.65 / 0.71 / 0.69 | 0.48 | −0.009 [−0.019, +0.001] |
| recent attention | 0.62 / 0.70 / 0.60 | 0.42 | −0.055 [−0.086, −0.022] |
| hops from focus | 0.67 / 0.59 / 0.59 | 0.19 | −0.075 [−0.105, −0.043] |
| random | 0.55 / 0.47 / 0.46 | 0.07 | −0.202 [−0.242, −0.161] |

1. **Graph structure predicts discovery even without future information.** Strength on
   G_t picks out future entry points at AUC ≈ 0.7 in every window. Half the
   ρ ≈ 0.45 in the order comparison could have been exposure leakage, but hub-ness predicts
   where new concepts land even when only the past is used.
2. **The walk is exactly as good as strength, and no better.** Its visit counts correlate
   ρ ≈ 0.9 with strength, and the pooled AUC difference is −0.002 with a CI tightly
   around 0. Starting from the field's current focus adds nothing. A random walk of this
   length mostly measures strength, and the start location fades within a few hundred
   steps.
3. **Locality and recency hurt.** Distance from the current focus and recent attention
   both do significantly worse than strength. New concepts do not attach near where the
   field was working last year. They attach to its established hubs.
4. **Strong reinforcement hurts.** At δw = 30 the walk stays near its start, which makes it
   act like the locality predictor, and it loses about 0.05 AUC. Moderate δw (≤ 3) makes
   no difference, consistent with δw* ≈ 0 from the Heaps' fit.

**Walk length (`figures/fig11_frozen_length.png`).** The walks above run for the matched
length, as many steps as the literature produced concepts in the window (752–1,319). The
sweep scores lengths from 0 steps (the start concepts alone) to 10,000.

- **δw = 0 is computed exactly.** With no reinforcement the walk is a Markov chain, so
  its expected visits over the first L steps are sum over s = 0…L of p₀·Pˢ, where p₀ is the
  start distribution and P the transition matrix. That has no sampling noise.
- **δw = 3 has no exact form,** so it uses the first L steps of the same 300 walks per
  cutoff. That is valid because the first L steps of a walk are themselves an L-step walk.

An earlier version used the 300-walk estimate for δw = 0 too. That understated short
walks: at L = 10 it gave −0.030 against strength, where the exact value is −0.013 and not
significant. With too few walks, many concepts get no visits at all. The 300-walk
numbers are still in `frozen.json` (`length_sweep`).

| L (steps) | AUC 2005 / 2010 / 2015, δw = 0 exact | ΔAUC vs strength, pooled [95% CI] | ρ(visits, strength) |
|---|---|---|---|
| 0 (start only) | 0.62 / 0.58 / 0.53 | −0.116 [−0.151, −0.084] | 0.19 |
| 1 | 0.69 / 0.63 / 0.60 | −0.057 [−0.088, −0.026] | 0.48 |
| 3 | 0.70 / 0.65 / 0.63 | −0.035 [−0.061, −0.007] | 0.59 |
| 10 | 0.70 / 0.68 / 0.66 | −0.013 [−0.032, +0.007] | 0.74 |
| 30 | 0.70 / 0.70 / 0.67 | −0.002 [−0.015, +0.012] | 0.85 |
| 100 – 10,000 | 0.69 / 0.71 / 0.69 | +0.002 to +0.003 [≈ −0.008, +0.014] | 0.90 |
| *strength* | *0.67 / 0.71 / 0.70* | | |

- **No length beats strength.** Very short walks (≤ 3 steps) stay near the start and are
  significantly worse. From about 10 steps the walk is within noise of strength, and
  from about 100 steps its expected visits have converged (ρ ≈ 0.9 with strength). The
  matched lengths used above sit on that plateau, so the original result does not depend
  on the length chosen.
- **The start location on its own predicts little.** The start distribution alone
  (L = 0) gives an AUC of 0.53–0.62, and the prediction improves as the walk moves away
  from it.
- **Reinforcement never catches up.** At δw = 3 the walk keeps revisiting its own early
  path, its visit counts plateau at ρ ≈ 0.8 with strength, and it stays 0.01–0.02 AUC below
  strength at every length.

**Start window (`figures/fig12_frozen_start.png`).** One year of papers is a thin
snapshot (11–18 papers), so the sweep was repeated with the walk starting from concepts
in the last 2 years (t−1…t) or 3 years (t−2…t), weighted by how many of those papers
mention each concept. That gives 120–269 tokens for one year, 194–648 for two and 339–902
for three. All runs use the exact δw = 0 expectation. As a check, the 3-year start at
L = 0 is the same ranking as the "recent attention" baseline, and it reproduces that
baseline's AUC exactly (0.621 / 0.700 / 0.596).

| start window | L = 0 | L = 1 | L = 3 | L = 10 | L ≥ 30 | best pooled ΔAUC vs strength [95% CI] |
|---|---|---|---|---|---|---|
| year t | −0.116 | −0.057 | −0.035 | −0.013 | ≈ 0 | +0.003 [−0.007, +0.014] |
| years t−1…t | −0.081 | −0.032 | −0.014 | −0.002 | ≈ 0 | +0.004 [−0.008, +0.017] |
| years t−2…t | −0.055 | −0.017 | −0.007 | −0.002 | ≈ 0 | +0.003 [−0.009, +0.015] |

(Pooled AUC minus strength's AUC.)

- **A wider window gets the walk to strength-level performance sooner, but never past
  it.** A broader, less noisy picture of recent work is a better starting point: the gap
  to strength at L = 0 halves, and the walk catches up within about 3 steps instead of
  about 30. Once the walk has spread out, all three windows give the same answer as
  strength.
- **Per cutoff, the start window changes the result in both directions.** In 2010 the
  3-year start beats strength at short lengths (0.73 at L = 1 vs 0.71). In 2005 it does
  worse at every length (0.64–0.66 vs 0.67), and in 2015 it ties. Pooled, no
  combination of start window and length is significantly better than strength.
- The long-walk AUC can differ slightly from strength within a cutoff (e.g. 2005: 0.694
  vs 0.674). G_t has small components that a walk from the field's focus never reaches,
  so their nodes get zero visits; on the main component the ranking is strength.

The random row is one random ordering per cutoff (expected AUC 0.5). Its 0.46–0.55 spread
shows the noise level of a single AUC here, which is why differences are judged by the
paired bootstrap.

### Beyond strength: growth, attachment kernel, local structure (`frozen_features.py`, `figures/fig13_attachment_kernel.png`, `fig14_frozen_features.png`)

The walk had to tie strength. An unreinforced walk on an undirected weighted graph visits
each node in proportion to its strength in the long run, so a long walk *is* the strength
ranking, and a short one is recent attention spread to neighbours. So the useful question
is whether any other node property, temporal or structural, adds to strength. The setup
is the same as above: G_t, 5-year entry-point targets, cutoffs 2005 / 2010 / 2015.

**Method.**
- **What a feature adds.** For each feature f, an L2 logistic regression on
  [log strength, f] is cross-validated: stratified 5-fold CV, repeated 5 times. Its AUC is
  compared with strength's AUC on the same folds, with a paired node bootstrap and pooled
  over cutoffs as before.
- **AUC inside each fold.** AUC is computed inside each test fold and then averaged. Pooling
  out-of-fold scores across folds mixes models with different intercepts. That cost the
  strength-only model 0.015 AUC, and it let a pure-noise feature "gain" +0.007. With
  per-fold AUC the noise feature scores −0.002 ± 0.006, so the pipeline is calibrated.
- **Out of time.** The same models are fitted at one cutoff and tested at the next
  (2005 → 2010, 2010 → 2015). The coefficients see only an earlier window.
- **Direction.** The AUC of f alone inside each of 10 strength-quantile bins (weighted mean
  over bins). A value of 0.5 means no information once strength is fixed. Strength itself
  scores 0.52 here, because strength still varies a little inside each bin, so a feature
  that tracks strength sits near 0.52 for that reason alone.
- **Structural null.** Each structural feature is recomputed on 20 degree-preserving
  rewirings of G_t (double edge swaps), keeping the labels and strength.

**Features (all known at t).**
- *Temporal:* strength gained in papers from t−2…t; that gain as a share of strength; age
  since first mention; years since last mention; recent attention.
- *Structural (unweighted G_t):* degree, local clustering, Burt's constraint, betweenness,
  core number, participation coefficient (Louvain communities), mean neighbour degree.

| feature | ΔAUC vs strength, CV [95% CI] | ΔAUC, out of time [95% CI] | AUC within strength bins | rewired null: ΔAUC / within-bin |
|---|---|---|---|---|
| strength growth (t−2…t) | +0.001 [−0.004, +0.007] | +0.003 [−0.003, +0.011] | 0.538 | — |
| growth share | −0.002 [−0.007, +0.003] | −0.003 [−0.009, +0.004] | 0.529 | — |
| age | +0.005 [−0.004, +0.014] | −0.012 [−0.021, −0.001] | 0.510 | — |
| years since last mention | +0.007 [−0.002, +0.017] | +0.006 [−0.009, +0.019] | 0.451 | — |
| recent attention | +0.007 [−0.005, +0.019] | +0.006 [−0.006, +0.019] | 0.561 | — |
| **all temporal** | +0.018 [+0.001, +0.035] | −0.005 [−0.027, +0.018] | — | — |
| degree | −0.003 [−0.006, +0.001] | −0.001 [−0.004, +0.002] | 0.523 | −0.003 / 0.523 |
| clustering | −0.005 [−0.013, +0.002] | −0.003 [−0.012, +0.004] | 0.481 | −0.002 / 0.500 |
| Burt's constraint | −0.001 [−0.004, +0.002] | −0.001 [−0.002, +0.002] | 0.471 | −0.001 / 0.477 |
| betweenness | −0.002 [−0.004, +0.000] | −0.001 [−0.004, +0.002] | 0.526 | −0.001 / 0.521 |
| core number | −0.001 [−0.005, +0.002] | −0.001 [−0.004, +0.002] | 0.515 | −0.001 / 0.512 |
| participation coefficient | −0.003 [−0.006, +0.001] | −0.002 [−0.006, +0.002] | 0.513 | −0.002 / 0.513 |
| mean neighbour degree | +0.001 [−0.007, +0.008] | −0.001 [−0.010, +0.009] | 0.504 | +0.000 / 0.499 |
| **all structural** | −0.013 [−0.027, +0.001] | −0.008 [−0.023, +0.008] | — | −0.013 |
| **everything** | +0.000 [−0.021, +0.023] | −0.012 [−0.036, +0.012] | — | — |

(Pooled over the three cutoffs; out of time pools the two test cutoffs.)

- **Recency points the same way every time, but is too weak to use.** At fixed strength,
  concepts that are being written about now are more likely entry points. Recent attention
  scores 0.55 / 0.59 / 0.55 within strength bins, and years since last mention scores
  0.44 / 0.44 / 0.47. As a gain in AUC this is only +0.006 to +0.007, and the interval
  includes 0 both in CV and out of time.
- **The temporal group's gain doesn't hold up out of time.** Fitted within each window it
  adds +0.018 [+0.001, +0.035]. Fitted on the previous window it adds −0.005. The weights
  shift between windows: age gets coefficients of +0.24, −0.05 and +0.33, and out of time
  age hurts (−0.012). The within-window gain is the model fitting each window's own
  pattern, not a stable rule.
- **Local structure adds nothing.**
  - Every structural feature's gain over strength is between −0.005 and +0.001, the same
    as on the rewired graphs.
  - Constraint, betweenness, core number and participation look the same on the rewired
    graphs inside the strength bins too, so they are degree in disguise.
  - Clustering is the one exception: 0.481 vs the null's 0.500 [0.492, 0.507]. At fixed
    strength, concepts whose neighbours are not linked to each other are slightly more
    likely entry points. That fits the idea that new concepts arrive at structural holes,
    but the effect is far too small to improve the ranking (ΔAUC −0.005).
  - Seven structural features together lose 0.013, the same as seven rewired ones
    (−0.013). That is the cost of overfitting, not a signal.

**Attachment kernel (`fig13`).** For every year y from 1998 to 2026, the new concepts in
year-y papers are matched to the nodes of G_{y−1} they attach to. That gives 1,668
attachments over 27,540 node-years. A Poisson regression of each node's count on year
effects, α·log k and age bins (with robust standard errors) gives:
- **Close to linear preferential attachment in degree:** α = 0.93 ± 0.04, and 0.92 with
  age terms. A degree-1 concept attracts new concepts at 0.4× the uniform rate, and
  concepts with degree ≥ 41 at 14–16×.
- **A weaker exponent in strength:** α = 0.82 ± 0.04. Repeated claims about the same pair
  count for less than distinct neighbours do.
- **No detectable aging.** At fixed degree, the age multipliers (relative to age 0) are
  0.89–1.00, with intervals of about ±0.35. Old hubs keep attracting new concepts at the
  rate their degree predicts. The attention-decay term needed for citations
  (Wang, Song & Barabási 2013) is not needed here.

So in this corpus, where new concepts attach is close to linear preferential attachment
with no aging. That is why strength, and the long walk that reproduces it, is hard to
beat.

### Synthetic controls (`synthetic.py`, `figures/fig7_synthetic_beta.png`, `fig8_synthetic_summary.png`)

These are graphs with known structure, used to separate what the walk results owe to
clustering, average degree, degree spread and edge weights. Every graph has N = 1,773
nodes, the size of the claim graph.

**Topologies.** A 2×2×2 design, plus two references:
- **degree spread:** even degrees (Watts–Strogatz) or heavy-tailed (Holme–Kim, scale-free);
- **average degree:** ⟨k⟩ = 4 (as in the claim graph) or 16;
- **clustering:** low (WS rewiring p = 1; HK triad probability 0) or high (WS p = 0.05; HK triad probability 1);
- **references:** the claim graph itself, and a rewiring of it that keeps every node's
  degree but removes clustering (configuration model).

| graph | ⟨k⟩ | C | L | degree CV |
|---|---|---|---|---|
| WS, low C / high C, ⟨k⟩ = 4 | 4 | 0.00 / 0.43 | 5.8 / 13.0 | 0.35 / 0.11 |
| WS, low C / high C, ⟨k⟩ = 16 | 16 | 0.01 / 0.60 | 3.0 / 4.4 | 0.18 / 0.05 |
| HK, low C / high C, ⟨k⟩ = 4 | 4 | 0.02 / 0.74 | 4.4 / 5.6 | 1.29 / 1.50 |
| HK, low C / high C, ⟨k⟩ = 16 | 16 | 0.04 / 0.36 | 2.8 / 3.2 | 1.01 / 1.03 |
| claim degrees, rewired | 4.2 | 0.02 | 4.2 | 1.70 |
| claim graph | 4.1 | 0.07 | 4.6 | 1.81 |

**Edge weights** (positive integers, used as the walk's initial weights):
- **unit:** every edge weighs 1.
- **claim-like, random placement:** drawn from the claim graph's distribution (81% ones,
  max 23) and placed at random.
- **claim-like, degree-linked:** the same distribution, placed so that Spearman(w, k_i·k_j)
  = 0.24, matching the claim graph.
- **Zipf:** P(w) ∝ w⁻², capped at 100 (61% ones, mean ≈ 3.2).
- **actual:** the claim graph's real weights (claim graph only).

**Measurements.** Walks start at random nodes. β(δw) uses 100 walks per point and
δw* is fitted to the literature's early β of 0.868. Burstiness (5 walks) is the median
return time divided by that of the loc reshuffle, measured at δw = 0 and at δw*. Order is
Spearman ρ between the walk's expected discovery order and node strength.

Findings (`fig8` panels a–d):

1. **Clustering sets the no-reinforcement β, but only on sparse graphs.** At ⟨k⟩ = 4, high
   clustering drops β(0) from 0.91–0.94 to 0.70–0.85, below the literature's 0.868. That
   leaves no δw* at all, since reinforcement can only lower β further. At ⟨k⟩ = 16,
   clustering barely matters (0.92–0.95 → 0.88–0.92).
2. **Denser graphs need more reinforcement.** δw* is about 0.4–1.1 at ⟨k⟩ = 4 and 1.1–12
   at ⟨k⟩ = 16, which reproduces the paper's observation (δw* grows with ⟨k⟩). Heavier
   weights raise it further on dense graphs (Zipf: 10–12) and lower it on sparse ones.
3. **Weights matter only when heavy-tailed.** Claim-like weights move β(0) by at most
   0.02, whether placed at random or by degree. Zipf weights lower β(0) by up to 0.1 and
   make the walk bounce along heavy edges (median return time 2–3 steps).
4. **The claim graph behaves like its own degree sequence.** The rewired copy matches it
   on β(0) (0.90 vs 0.91), on δw* (0.9 vs 0.4–0.7) and on burstiness. The claim graph's
   modest clustering (0.07) is not doing anything; sparsity and degree spread are.
5. **No graph matches both β and the literature's low burstiness.** At δw = 0, only the
   dense, low-clustering graphs are as non-bursty as the literature, with return-time
   ratios of 0.8–1.0 against the literature's 0.97. But their β(0) of about 0.93–0.95 is
   too high, and the δw* that fixes it makes them strongly bursty: ratios of 0.01–0.05 at
   δw* on **every** graph, against 0.97. Matching the literature's discovery rate with a
   walk always produces local, bursty reuse. The literature finds concepts at that rate
   without any.
6. **"The walk's order is just strength" holds for most graphs, but not all.** The
   expected walk order correlates ρ = 0.82–0.96 with strength, except on highly clustered
   sparse graphs: WS ⟨k⟩ = 4 high C (0.25–0.36) and HK ⟨k⟩ = 4 high C (0.57–0.75). There,
   long paths and local structure make position matter more than strength. The claim
   graph (0.85–0.87) is in the strength-dominated group, which is why the walk added
   nothing beyond strength in the frozen test.

Caveat for (5): the literature's `distinct` sequence lists each concept once per paper, so
it cannot repeat a concept within about 8 tokens, while a walk can come straight back in 2
steps. That inflates the walk's burstiness somewhat. But the gap is 20–100× in the
return-time ratio, far larger than the within-paper window could explain.

### Large synthetic graphs, N = 50,000 (`synthetic_large.py`, `figures/fig9_large_heaps.png`, `fig10_large_summary.png`)

Six graphs at N = 50,000, in the range of the paper's networks (48k–289k concepts). At
this size a walk of the literature's length (4,471 steps) visits only 2–8% of the nodes.
Each graph is run with unit weights and with Zipf weights.

| graph | ⟨k⟩ | C | L | degree CV | k_max |
|---|---|---|---|---|---|
| HK ⟨k⟩=4, low C | 4 | 0.00 | 5.6 | 1.71 | 513 |
| HK ⟨k⟩=4, high C | 4 | 0.75 | 7.5 | 2.56 | 1,234 |
| HK ⟨k⟩=16, low C | 16 | 0.00 | 3.6 | 1.39 | 1,131 |
| HK ⟨k⟩=16, high C | 16 | 0.32 | 4.4 | 1.59 | 2,348 |
| WS ⟨k⟩=16, low C | 16 | 0.00 | 4.2 | 0.18 | 31 |
| WS ⟨k⟩=16, high C | 16 | 0.60 | 6.7 | 0.05 | 21 |

The rows below come from 50 walks of length 4,471 per δw.

| graph | weights | β(0), full curve | δw* (full / early) | median return steps at δw = 0 → δw* |
|---|---|---|---|---|
| HK ⟨k⟩=4, low C | unit / Zipf | 0.975 / 0.937 | 1.6 / 1.3 · 2.3 / 1.4 | 2 → 2 · 2 → 2 |
| HK ⟨k⟩=4, high C | unit / Zipf | 0.899 / **0.860** | 0.37 / 0.09 · **none** | 4 → 3 · 2 |
| HK ⟨k⟩=16, low C | unit / Zipf | 0.988 / 0.981 | 11.5 / 10.9 · 22.5 / 20.1 | 119 → 2 · 2 → 2 |
| HK ⟨k⟩=16, high C | unit / Zipf | 0.980 / 0.967 | 10.7 / 9.6 · 16.8 / 14.1 | 9 → 2 · 2 → 2 |
| WS ⟨k⟩=16, low C | unit / Zipf | 0.995 / 0.995 | 9.5 / 6.4 · 16.9 / 14.3 | 2 → 2 · 2 → 2 |
| WS ⟨k⟩=16, high C | unit / Zipf | 0.958 / 0.936 | 3.6 / 3.0 · 6.2 / 3.5 | 7 → 4 · 3 → 2 |
| *literature* | | *0.862* | | *282* |

How each property shapes discovery:

- **Size first.** At N = 1,773, the full-curve fit was impossible (base experiment and
  above). At N = 50,000 it works on 11 of 12 graphs, and the full and early-window δw*
  agree within a factor of about 1.5. The base experiment's failure was a finite-size
  effect, as suspected. Even the "early" window t ≤ 1000 was not size-free on the small
  graphs: the same generator gives an early β 0.02–0.07 lower at N = 1,773 than at 50,000
  (`fig10` d). By t = 1000 a small-graph walk has already seen about a third of the nodes.
  Early-window δw* values on the small graphs are therefore somewhat too low.
- **A plain walk on a large, unclustered graph finds something new almost every step.**
  On low-clustering graphs the local Heaps' exponent stays at 0.95–1.0 for the first
  ~10³ steps (`fig9`), and 67–92% of steps between t = 100 and 1000 reach a new node. It
  then declines everywhere as the walk starts covering the graph: by 10⁵ steps it has
  visited 33–84% of the nodes, and only 13–19% of steps are new. The literature's
  β = 0.862 sits below the unsaturated exponent of every graph except the sparse,
  clustered ones, which is why reinforcement is needed.
- **Clustering slows early discovery and makes it decline more slowly later.** Triangles
  keep the walker circling locally. HK ⟨k⟩ = 4 high C has a local exponent of about 0.8–0.9
  at t < 10³, against about 0.97 without clustering. Having explored less, it then decays
  more slowly (0.67 vs 0.56 at t ≈ 8·10⁴). Clustering therefore lowers the reinforcement
  needed: δw* falls from 1.6 to 0.37 (HK ⟨k⟩ = 4) and from 9.5 to 3.6 (WS ⟨k⟩ = 16). With
  heavy weights as well, the sparse clustered graph is already at the literature's β with
  no reinforcement (0.860).
- **Mean degree is the main control on how much reinforcement is needed.** With more
  neighbours the walker rarely steps back, so β(0) approaches 1, and fitting the
  literature needs δw* ≈ 10–22 at ⟨k⟩ = 16, against 0.4–2.3 at ⟨k⟩ = 4. That is the
  paper's ⟨k⟩–δw* relationship again.
- **Degree spread matters little once ⟨k⟩ and C are fixed.** Scale-free vs homogeneous at
  ⟨k⟩ = 16 with low C gives β(0) 0.988 vs 0.995 and δw* 11.5 vs 9.5. Hubs slow exploration
  slightly, because walkers keep returning to them.
- **Heavy-tailed weights act like extra reinforcement built into the graph.** Zipf weights
  lower β(0) a little on sparse graphs (0.975 → 0.937), where the walk bounces along a
  heavy edge, and barely at all on dense ones. Because the walk's preference is relative
  (δw against the existing weights), they roughly double the δw* needed on dense graphs.
- **Burstiness gets no better at scale.** At δw* the median time between repeat visits
  is 2–4 steps on every large graph: the walker steps straight back along a freshly
  reinforced edge. The literature's median is 282 tokens. Without reinforcement, only the
  dense unclustered unit-weight graph comes close (119). Even there, the repeats that do
  occur are mostly immediate reversals, because a walk that almost always finds something
  new rarely revisits anything else.

## Takeaways

1. Keeping edge multiplicity and the historical start point is enough to reproduce the
   literature's early Heaps' exponent with a plain random walk. The reinforcement parameter
   becomes unnecessary (δw* ≈ 0, ≲ 0.2).
2. It does not fix the base experiment's two failures. The walk still saturates the
   finite graph, and it still revisits concepts far more locally than the literature does.
   On this sparse substrate the burstiness is built into the graph, not added by
   reinforcement.
3. Matching *how fast* concepts appear does not mean matching *which* concepts appear.
   The walk's discovery order agrees with the literature at ρ ≈ 0.3 per run (0.47 in
   expectation). That is no better than sorting concepts by strength, and nearly all of it
   is explained by strength and distance from the start.
4. With future information removed, the same holds. A walk on the graph frozen at year t
   predicts where the next five years' new concepts attach (AUC ≈ 0.69) exactly as well
   as node strength, and its start at the field's current focus adds nothing. The signal
   is real, not leakage, but it is preferential attachment; the walk dynamics add nothing
   to it.
5. Synthetic controls show this is general, not a quirk of this graph. The claim graph
   behaves like any sparse graph with its degree sequence. On every topology tested,
   fitting β forces a bursty walk, so the ERRW family cannot reproduce a literature that
   discovers at β ≈ 0.87 without local reuse.
6. At N = 50,000 the finite-size problem disappears: the full-curve β can be fitted on 11
   of 12 large graphs. Mean degree sets how much reinforcement is needed (δw* ≈ 1 at
   ⟨k⟩ = 4, ≈ 10–20 at ⟨k⟩ = 16), and clustering lowers it. Every fitted walk still revisits
   concepts within 2–4 steps, against 282 tokens in the literature.
7. Nothing tested beats strength at predicting where new concepts attach. New concepts
   attach by near-linear preferential attachment in degree (α ≈ 0.93) with no detectable
   aging. Recency points the same way at every cutoff but adds ≤ 0.007 AUC. Local
   structure (clustering, constraint, betweenness, coreness, community bridging) adds
   nothing beyond degree, and a temporal model's within-window gain (+0.018) disappears
   out of time.

## Caveats

- **δw* is poorly identified.** β(δw) is flat near 0 on the scale of the 50-walk sweep
  noise, so the interpolated δw* values for the earliest-start variants (0.03, 0.04)
  should be read as "≈ 0". The 500-walk δw = 0 estimates in the table are the reliable
  numbers.
- **Undirected.** Claims are directed (A inhibits B), but a directed walk on this graph
  would get stuck in sink nodes. Direction is dropped as in the base experiment. Weight
  counts KG edges in either direction.
- **Multiplicity counts KG edges, not papers.** One claim can yield several edges between
  the same pair, for example "activates" and "phosphorylates". Weighting by the number of
  distinct papers per pair would be an alternative.
- **One start node.** Only the first concept of kremer1991 (`SRC@orth`) is used. The
  paper's other concept, RAS (degree 49), would be an equally defensible start.
- **Exposure leak in the order comparison.** The graph includes every paper through 2026,
  so a concept introduced in 1992 has had 30+ years to accumulate edges and one
  introduced in 2022 has had four. Part of the ρ ≈ 0.45 that strength and the walk achieve
  is that timing leaking back through degree, not foresight. `frozen.py` is the leak-free
  version. It can test only *where* new concepts attach, not *which* ones appear, because
  concepts introduced after t are not in G_t.
- **Frozen test scope.** Entry points require a direct claim edge in the introducing paper.
  The 28–50% of new concepts that attach only to other new concepts are left out of the
  target. Three cutoffs with 5-year windows on a ~400-paper corpus leave 127–180 positives
  per cutoff, so per-cutoff AUC differences under ~0.03 are not resolvable. The pooled
  intervals are the ones to read.
