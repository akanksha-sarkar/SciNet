# ERRW on the exact directed claim multigraph

The third variant of the Iacopini, Milojević & Latora (2018) recreation, after
`../signaling-innovation-errw/` (base) and `../signaling-innovation-errw-weighted/`
(undirected, weighted). This one keeps the claim graph exactly as extracted:

| | base (`kg`) | weighted variant | **this variant** |
|---|---|---|---|
| direction | dropped | dropped | **kept: a walker only moves subject → object** |
| parallel edges | collapsed, w⁰ = 1 | collapsed, w⁰ = multiplicity | **kept as separate unit-weight edges** |
| reinforcement | edge, both directions | edge, both directions | **only the traversed copy, only in its direction** |
| nodes | largest component (1,773) | largest component (1,773) | **all 1,982 concepts** |
| dead ends | none (undirected) | none | **sinks → forced teleport or restart** |

Self-loops (33 KG edges) are dropped in all three: a step along one never reaches a new
concept. Reinforcing one copy of a parallel edge is the same as reinforcing the pair,
because the step probability to j depends only on the summed weight of the i → j copies.

**Sinks.** 731 of the 1,982 concepts (37%) have no outgoing claim. A sink is any node the
walk can never leave: one with no out-edge, or any node of a closed strongly connected
component. On the full graph every closed component is a single node. The frozen 2005
graph has two closed pairs (CBL ⇄ SYK, NLRP1 ⇄ PYCARD), which would otherwise trap the
walk forever. The step after reaching a sink is forced and reinforces nothing:

- **uniform teleport:** jump to a uniformly random concept. Every concept is reachable,
  and 712 are reachable *only* this way, because they are sources with no incoming claim.
- **restart:** jump back to the walk's own start node. From SRC only 819 concepts are
  reachable.

A teleport landing counts as a token, like any other step.

The 2×2 ablation is {uniform, restart} × {earliest start (`SRC@orth`, kremer1991), random
start}. The primary variant is uniform/earliest.

## Pipeline

```bash
python3 run.py              # stages: table1 sweep fit corr order   (~1 min on 8 cores)
python3 frozen_directed.py  # frozen-graph test, exact dw = 0 expectations (~15 s)
python3 recent.py           # teleport to recently visited concepts: sweep, fit, corr (~2 min)
python3 plots.py            # figures/*.png (reads the weighted variant's results for references)
```

- `dgraph.py` holds the substrate, the walk, the vectorized cover-order walk and the exact
  δw = 0 Markov chain with teleport.
- It loads the base experiment's sequences, Heaps' fitter and correlation measures, and the
  weighted variant's stage helpers and frozen-graph tools, so all three experiments use the
  same fit and test code.
- Scoring uses the aligned convention: T tokens, start included.

**Checks:**
- The δw = 0 shortcut makes the same picks as the general weighted pick.
- Over 2M steps, visit frequencies match the exact stationary distribution to within 2·10⁻⁴.
- A restarting walk never leaves the 819 concepts reachable from SRC.
- Widening "sink" to closed components left every full-graph result bit-identical.

## Substrate

| | |
|---|---|
| concepts / directed claim edges | 1,982 / 4,868 |
| distinct ordered pairs | 3,815; 35% of edges are parallel copies |
| reciprocated pairs (A → B and B → A) | 156 |
| sinks (no out-edge) / sources (no in-edge) / isolated | 731 / 712 / 1 |
| mean out-degree | 2.46 |
| largest strongly connected component | 276 |
| concepts reachable from SRC along claims | 819 |
| share of steps that are teleports at δw = 0 (exact) | uniform 0.36 (every ~2.8 steps), restart 0.20 |

So a directed walker rarely gets far: it follows claims for two or three hops, reaches a
concept that is never a subject, and jumps.

## Results

### Heaps' exponent (`figures/fig1_beta_dw.png`, `figures/fig2_heaps.png`)

Literature, `distinct` sequence (T = 4,471): β = 0.862 on the full curve, 0.868 on
t ≤ 1000. δw = 0 values are from 500 walks (bootstrap SE ≤ 0.001 for the uniform
variants).

| variant | β full (δw = 0) | β early (δw = 0) | teleport share | concepts seen by T | δw* (early) |
|---|---|---|---|---|---|
| **uniform / earliest** | 0.837 | 0.905 | 0.36 | 1,412 | **2.85** (β 0.872 ± 0.06, teleports 0.29) |
| uniform / random | 0.837 | 0.905 | 0.36 | 1,411 | 3.4 |
| restart / earliest | 0.632 | 0.696 | 0.20 | 361 | unreachable (max 0.705) |
| restart / random | 0.557 | 0.589 | 0.58 | 97 | unreachable |
| *undirected weighted / earliest (variant 2)* | *0.808* | *0.865* | — | *≈ 970* | *≈ 0* |

- **Uniform teleport makes the walk find concepts too fast.** Each teleport lands on a
  random concept, and early on most of those are new. The early β (0.905) overshoots the
  literature, so reinforcement is needed again: δw* ≈ 2.9, against ≈ 0 for the undirected
  weighted walk. Reinforcement works here mainly by keeping the walker on reinforced
  paths and away from sinks: at δw* the teleport share drops from 0.36 to 0.29.
- **The full curve is still unreachable** (at most 0.839 against 0.862), even with all
  1,982 concepts in play. The walk has seen 1,412 of them by T = 4,471, and the uniform
  teleport's discovery rate decays as it starts landing on concepts it already found.
  The literature names all 1,982.
- **Restart is far too slow.** A restarting walker keeps returning to SRC every ~5 steps
  and can only ever reach 819 concepts; it has seen 361 by T. Reinforcement only lowers β
  further.
- **Restart from a random start is degenerate.** A random start is a sink 37% of the time,
  and a walk that starts at a sink restarts onto itself forever. That is why this variant's
  teleport share is 0.58 and it finds only 97 concepts.
- Start position barely matters with uniform teleport: within a few steps the walker is
  somewhere random anyway.

The `mentions` sequence (early β 0.774) needs δw* = 9.8 (uniform/earliest).

### Correlations (`distinct`, primary variant)

| sequence | median Δt (real / loc / glob) | mean H (real / loc / glob) | repeated length-2 windows (real / loc) |
|---|---|---|---|
| literature | 282 / 291 / 332 | 0.647 / 0.649 / 0.694 | 214 / 26 |
| directed, δw = 0 | **345 / 332** / 342 | **0.684 / 0.690** / 0.694 | 1,350 / 37 |
| directed, δw* = 2.85 | 112 / 130 / 130 | 0.677 / 0.745 / 0.746 | 2,072 / 663 |
| *undirected weighted, δw = 0* | *78 / 192 / 218* | *0.598 / 0.725 / 0.744* | *1,520 / 105* |

- **Without reinforcement, the directed walk is not bursty, just like the literature.**
  Its return times and entropy sit on its own loc null. The undirected walk was bursty
  because on a sparse graph it keeps stepping straight back (A → B → A). Here that needs a
  reciprocated pair, and only 156 of 3,815 pairs are reciprocated. So the burstiness of
  the earlier variants was an artifact of dropping direction.
- **It still repeats concept pairs far too often:** 1,350 repeated consecutive pairs
  against 214 in the literature. Teleports into a hub are followed by the same few
  outgoing claims.
- **At δw* reinforcement brings some burstiness back,** but much less than in the
  undirected variants: return time is 0.86× its loc null (0.97 in the literature, 0.41 in
  the undirected walk).

### Discovery order vs the literature (`results/order.json`)

Expected first-visit rank over 500 δw = 0 walks with uniform teleport, each run until it
has covered all 1,982 concepts:

| ordering | Spearman ρ with literature order | overlap of first 100 / 1,000 |
|---|---|---|
| directed walk, earliest start: expected order | 0.29 | 0.16 / 0.56 |
| directed walk, single walk | 0.16 ± 0.02 | |
| rank by strength (in + out) | **0.43** | 0.41 / 0.64 |
| rank by in-strength / out-strength | 0.32 / 0.27 | 0.35 / 0.60, 0.31 / 0.58 |
| rank by the walk's stationary visit rate | 0.29 | 0.29 / 0.60 |
| *undirected weighted walk (variant 2)* | *0.47* | |

The directed walk ranks concepts almost exactly by its own long-run visit rate
(ρ = 0.96). That rate tracks in-strength (ρ = 0.89 with the walk's order), because the
walk arrives at nodes along incoming claims, and not out-strength (ρ = −0.14). The
literature introduces concepts in step with *both* directions, so undirected strength
(0.43) and the undirected walk (0.47) do better. Controlling for in- and out-strength,
the walk adds nothing (partial ρ = 0.004).

### Frozen-graph test (`frozen_directed.py`, `figures/fig3_frozen.png`)

This is the same test as in the weighted variant: the graph as it stood at year t
(2005 / 2010 / 2015) and the new concepts of the next 5 years, with identical targets.
Scores are exact expected visit counts at δw = 0.

| predictor | pooled AUC | ΔAUC vs strength [95% CI] | upstream entries (known → new) | downstream entries (new → known) |
|---|---|---|---|---|
| strength (in + out) | 0.694 | — | **0.686** | **0.698** |
| in-strength | 0.641 | −0.053 [−0.080, −0.024] | 0.578 | **0.698** |
| out-strength | 0.623 | −0.071 [−0.098, −0.044] | **0.682** | 0.586 |
| directed walk, long run (uniform teleport) | 0.631 | −0.063 [−0.092, −0.033] | 0.581 | 0.681 |
| directed walk from year-t concepts, best length (L = 10) | | −0.048 [−0.078, −0.018] | | |
| directed walk from years t−2…t, best length (L = 3) | | −0.034 [−0.064, −0.007] | | |
| *undirected weighted walk, L ≥ 30 (variant 2)* | | *≈ 0 (+0.003 at best)* | | |

- **Direction makes the walk a worse predictor.** At every length and start window the
  directed walk stays 0.03–0.06 AUC below strength. The undirected walk converges to
  strength by L ≈ 30.
- **Panel (b) shows why.** New concepts attach on both sides about equally: 77/80, 68/91
  and 83/134 upstream/downstream entry points at the three cutoffs. In-strength predicts
  only the downstream side, where a new concept's claim targets a known one, and
  out-strength only the upstream side. Strength, their sum, does as well as each on its
  own side. A walker that moves only along claim direction accumulates in-flow, so it
  sees half the picture.
- **Restart at the start distribution** (a teleport back to recent concepts) does a bit
  better than uniform teleport at long lengths (−0.041 with the 3-year window), because
  it keeps the walk near recent work. It still never reaches strength.

### Teleport to recently active concepts (`recent.py`, `figures/fig4_recent.png`)

"Recently active" means different things in the two halves of the experiment.

- **In the generative walk** (Heaps' law, burstiness) the walk has no calendar, so recency
  is the walk's own. At a sink the walker jumps to the concept at a random position among
  its last W tokens, so recently and often visited concepts are likelier targets.
  - Tokens that are sinks are skipped.
  - W runs from 10 to the whole history; the start is SRC.
  - Teleporting to the *literature's* recent concepts here would hand the walk the
    literature's own discoveries.
- **In the frozen-graph test** prediction is the point, so recent activity is taken from
  the data. A walk that starts from year-t concepts teleports to the concepts of the last
  1 or 3 years of papers.

**Generative walk: far too slow at every window.** Values at δw = 0, 500 walks, `distinct`
sequence (literature: early β 0.868, full β 0.862, all 1,982 concepts):

| W (tokens) | β early | β full | teleport share | concepts seen by T | median Δt (real / loc) | repeated length-2 windows (real / loc) |
|---|---|---|---|---|---|---|
| 10 | 0.438 | 0.301 | 0.48 | 55 | 2 / 2 | 4,435 / 4,422 |
| 30 | 0.705 | 0.574 | 0.38 | 207 | 2 / 3 | 3,815 / 3,392 |
| 100 | 0.757 | 0.677 | 0.24 | 408 | 43 / 89 | 2,722 / 590 |
| 300 | 0.764 | 0.688 | 0.23 | 435 | 66 / 85 | 2,735 / 590 |
| 1000 | 0.757 | 0.686 | 0.23 | 444 | 70 / 76 | 2,755 / 705 |
| whole history | 0.759 | 0.686 | 0.23 | 444 | 88 / 86 | 2,675 / 650 |
| *uniform teleport* | *0.905* | *0.837* | *0.36* | *1,412* | *345 / 332* | *1,350 / 37* |
| *restart at SRC* | *0.696* | *0.632* | *0.20* | *361* | | |

(Burstiness is from one walk per row, nulls averaged over 10 draws. The literature has
median Δt 282 / 291 and 214 / 26 repeated windows.)

- **β is far below the literature at every W, and no δw fixes it.** Reinforcement only
  lowers β, so δw* does not exist for either sequence or window.
- **The cause is structural.** Every teleport target is a concept the walk has already
  reached, so the walk can never leave the 819 concepts reachable from SRC along claim
  direction.
  - The 712 sources (concepts no claim points to) are unreachable for any walk that only
    reuses its past.
  - The literature introduces them all the same.
  - Recent teleport only does a little better than restart (444 vs 361 concepts) because
    it re-enters at varied points of the explored region rather than always at SRC.
- **Short memories are degenerate.** With W ≤ 30 the walker circles a few dozen concepts
  (55 by T at W = 10).
- **Longer memories are not bursty but are repetitive.** For W ≥ 300 return times sit
  near their loc null (88 vs 86 with the whole history). The walk does keep cycling
  through the same small region, so it repeats about 2,700 consecutive concept pairs,
  against the literature's 214.

**Frozen-graph test: better than uniform teleport, still below strength.** Pooled ΔAUC vs
strength, start = year-t concepts:

| teleport target | best length | ΔAUC at best length [95% CI] | ΔAUC at L ≥ 100 |
|---|---|---|---|
| uniform | L = 10 | −0.048 [−0.078, −0.018] | −0.057 |
| year-t concepts (restart) | L = 10 | −0.066 [−0.098, −0.035] | −0.066 |
| **last 3 years' concepts** | L = 30 | **−0.039 [−0.069, −0.010]** | −0.041 |

Starting from the 3-year window, a 1-year teleport target gives −0.059 at long lengths,
and the 3-year target gives −0.041. A broad picture of recent activity is the best
teleport target found, and it gains about 0.016 AUC over uniform teleport. But the gap to
strength remains: the walk still moves only along claim direction (panel b of
`fig3_frozen.png`).

## Takeaways

1. **Keeping direction exposes how fragmented the claim graph is.** 37% of concepts are
   dead ends and 36% are sources, so a directed walk is mostly teleporting. How it handles
   dead ends dominates the results:
   - Uniform teleport makes discovery too fast, and reinforcement (δw* ≈ 2.9) becomes
     necessary again.
   - Restart makes discovery far too slow, and a random-start restart is degenerate.
2. **Direction removes the walk's spurious burstiness.** With no backtracking along
   undirected edges, the plain directed walk is as unbursty as the literature (return time
   345 vs its null's 332; the literature's is 282 vs 291), which no undirected variant
   managed. It still over-repeats short concept pairs.
3. **Direction hurts every "which concept" test.** Discovery order (ρ 0.29 vs 0.47
   undirected) and the frozen test (−0.06 AUC vs ≈ 0) both get worse. The literature
   attaches new concepts upstream and downstream alike, so the undirected strength that
   counts both sides remains the best predictor.
4. **Recency can't replace outside novelty.** Teleporting to the walk's own recent visits
   keeps the walk inside what it can already reach (at most 444 concepts by T, early
   β ≤ 0.76). The literature keeps introducing concepts that nothing points to (712 of
   them), which a walk that only reuses its past can never find. In the frozen test,
   teleporting to the literature's last 3 years of concepts is the best target tried
   (−0.039 vs strength), but it still doesn't reach strength.

## Caveats

- **Teleport is a modelling choice.**
  - Uniform teleport injects random discoveries.
  - Restart, and teleport to the walk's own recent visits, confine the walk to what is
    reachable from its start.
  - The literature needs something in between: it reuses recent concepts *and*
    introduces unreachable ones.
  - A mixture, teleporting uniformly with probability ε and to recent visits otherwise,
    would interpolate, at the cost of a second free parameter.
- **Relation types are ignored.** "inhibits" and "activates" are both just A → B. Claim
  direction in the KG follows the sentence's grammatical subject, which is not always the
  causal direction.
- **Node set.** This variant uses all 1,982 concepts, while the other two use the 1,773-node
  largest component. That makes the full-curve comparison slightly favourable here.
- **One closed-component case.** Treating every node of a closed component as a sink
  means a walker never walks around the 2005 closed pairs. That affects only the 2005
  frozen graph.
