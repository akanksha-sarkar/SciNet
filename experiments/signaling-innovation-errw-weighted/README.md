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
{earliest start, random start}. `unweighted/random` is the base `kg` setup. With the base
scoring convention it reproduces the base `sweep.json` to 1e-16, which validates the new
walk code.

## Pipeline

```bash
python3 run.py      # stages: table1 sweep fit corr order   (~4 min on 8 cores)
python3 frozen.py   # frozen-graph test (~20 s)
python3 plots.py    # figures/*.png
```

Needs numpy, scipy, networkx, matplotlib. `substrate.py` builds the weighted graph and
the start node, `werrw.py` holds the weighted walk, and `run.py` / `plots.py` follow the
base experiment's stage layout.

## One fix relative to the base experiment

The base `errw.simulate` scores a walk with `heaps_curve(walk(T))[1:]`. Its S(t) therefore
counts t + 1 visited nodes, while the literature's S(t) counts t tokens. The free token
inflates S at small t and **lowers every fitted β by about 0.02** (0.851 → 0.865 for the
primary walk at δw = 0). Here `werrw.simulate` scores the first t nodes, so S(1) = 1 for
both walk and literature. All numbers below use the aligned scoring. The base experiment's
results still have the offset, which pushes its δw* values up.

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

The random row is one random ordering per cutoff (expected AUC 0.5). Its 0.46–0.55 spread
shows the noise level of a single AUC here, which is why differences are judged by the
paired bootstrap.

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
- **Off-by-one.** The base experiment's numbers are not directly comparable to the ones
  here. Use the `unweighted/random` row above for an aligned comparison.
