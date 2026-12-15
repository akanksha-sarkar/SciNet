# ERRW with uniform random teleportation

The original co-occurrence ERRW and the weighted claim-graph walk can only explore the
largest connected component (LCC). Here, at each step, the walker instead jumps with
probability p to a concept drawn uniformly from all concepts. This lets it reach every
component. Everything else is unchanged:
- the walks start in the LCC as before: a random LCC node for co-occurrence, and the
  earliest paper's first LCC concept for the claim graph;
- teleport jumps reinforce nothing;
- a node with no edges always teleports;
- at p = 0 the walks are the original experiments. This was checked step for step against
  `werrw.walk`, and signaling's δw* reproduces at 22.8 vs 22.7.

```sh
cd experiments/innovation-errw-teleport
bash run_all.sh          # all 11 domains, ~4 min; results/<domain>/{sweep,fit,order}.json
python3 summarize.py     # results/summary.md, figures/fig1_beta.png, fig2_order.png
```

Grid: p ∈ {0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 0.5, 1}, where p = 1 is uniform random
sampling. δw ∈ {0} ∪ 11 log-spaced values from 0.01 to 1000. Each grid point uses 60
walks of T tokens.
- **Heaps fit:** early-window β, using the same fitter and window as before.
- **Order:** walks of T tokens (the literature's length), 100 per setting, scored as in
  `../signaling-innovation-errw-first-visit/`. Each walk's first-visit order is compared
  with the literature order over the concepts it found, and so is the strength (or degree)
  order of the same concepts. The comparison of T and 2T tokens is at the end of
  `results/summary.md`, after the T vs 2T Heaps table.

Full tables: [results/summary.md](results/summary.md).

## Results

![beta](figures/fig1_beta.png)

**1. Teleportation reaches the other components, but it can't produce the literature's
rate of new concepts.**
- **Reach:** at p = 0.1, the walk finds concepts outside the LCC, e.g. 1,451 in
  arxivdigestables (claim graph) and 298 in scientific-computing (co-occurrence).
- **β rises with p,** but even p = 1 stays below the literature in 8 of 11 domains.
  Examples: arxivdigestables 0.983 vs 0.990, moire-materials 0.967 vs 0.981,
  scientific-computing 0.966 vs 1.000.
- **Which domains reach the literature's β at δw = 0:**

  | domain | p* (co-occurrence) | p* (claim graph) |
  |---|---|---|
  | signaling | not needed: β is already above the literature at p = 0 | 0.02 |
  | immunology | 0.24 | 0.33 |
  | gwas-drug-targets | 0.37 | 0.55 |

  At p of 0.24–0.55, a quarter to half of all steps are random jumps, so the walk is
  mostly not following the graph at all.

The reason is that the literature introduces new concepts faster than even uniform
random sampling with replacement:

| | literature distinct/T | uniform sampling, expected |
|---|---|---|
| arxivdigestables | 0.86 | 0.59 |
| moire-materials | 0.86 | 0.59 |
| scientific-computing | 0.99 | 0.63 |
| signaling | 0.44 | 0.40 |

The p = 1 simulations reproduce the expected values exactly. Papers behave like sampling
concepts *without* replacement. Any walk that can revisit nodes, however it teleports,
falls short in these domains.

**2. Small p lowers β on the claim graph.** For p between 0.001 and 0.03, the claim-graph
β drops below its p = 0 value, e.g. arxivdigestables 0.86 → 0.74 at p = 0.003 and
moire-materials 0.78 → 0.66 at p = 0.01. A rare jump lands the walker in a 2–20-node
component. It then stays there about 1/p steps, revisiting the same few nodes. The
co-occurrence graph is less fragmented and barely shows this.

**3. Reinforcement still doesn't help.** Reinforcement only lowers β. Teleportation does
not change that, so a fitted δw* exists only where the literature's β is below the walk's
β at δw = 0. That happens only in signaling: on the co-occurrence graph, δw* is 18–23 for p ≤ 0.01
and 41 at p = 0.03, and none exists from p = 0.1, where teleporting keeps β above the target.
Everywhere else the walk is already too slow without reinforcement.

**Walks twice as long (2T tokens).** Run with `LENGTH_FACTOR=2`; outputs are
`results/<domain>/{sweep,fit,order}_2T.json`, and fig1 draws them as dashed lines.
- **The fit windows have to scale with the walk.** With the original windows, the early β
  cannot change: the first T tokens of a 2T walk are distributed exactly like a T walk.
  That was checked: mean difference +0.0004 over 2,376 grid points. So 2T walks are
  fitted on [20, 2·early_t] and [20, 2T], two walk steps per literature token, while the
  literature keeps [10, early_t].
- **On that scale, β mostly falls.** Twice as many steps per token means more revisits as
  the walk fills the finite graph. Even uniform sampling (p = 1) drops from 0.93–0.98 to
  0.85–0.97 (signaling 0.959 → 0.920).

  | domain | walk | lit β | β at p = 0, δw = 0: T → 2T | fit: T → 2T |
  |---|---|---|---|---|
  | signaling | co-occurrence | 0.868 | 0.919 → 0.867 | δw* 22.8 → 0.2; p* none → 0.0015 |
  | signaling | claim | 0.868 | 0.866 → 0.829 | p* 0.023 → 0.115 |
  | immunology | both | 0.928 | 0.896 / 0.837 → 0.843 / 0.803 | p* 0.24 / 0.33 → none (β at p = 1 is 0.90) |
  | gwas-drug-targets | both | 0.932 | 0.736 / 0.669 → 0.716 / 0.627 | p* 0.37 / 0.55 → none |

  For immunology and gwas-drug-targets, the two values are co-occurrence / claim graph.

  - In signaling, the co-occurrence walk now matches with almost no reinforcement.
  - Immunology and gwas-drug-targets can no longer be matched at all.
  - In the sparse claim graphs of arxivdigestables, llm-post-training and moire-materials,
    β at p = 0 rises instead (0.86 → 0.89, 0.83 → 0.88, 0.78 → 0.83). It is still far
    below the literature's 0.98–0.99.
- **Net effect:** walk length moves the fitted δw* and p* a lot. In signaling, δw* goes
  from 22.8 to 0.2 just by changing how many steps count as one token, so a fitted value
  is not a property of the field alone. The main conclusion holds at both lengths: no
  setting reaches the literature's β in 8 of 11 domains at T tokens, or in 10 of 11 at
  2T tokens, where only signaling can be matched.

![order](figures/fig2_order.png)

**4. Teleportation makes discovery order worse, not better.** Teleport landings are
random, so as p grows the walk's ρ with the literature order falls toward 0 (p = 1 gives
ρ ≈ 0).
- **Signaling:** the claim walk drops from 0.25 at p = 0 to 0.21 at p = 0.1 and 0.14 at
  p = 0.3.
- **Strength stays ahead:** the strength (or degree) order of the same concepts is better
  at every p in signaling (claim graph 0.42–0.54, co-occurrence 0.21–0.30) and immunology
  (claim graph 0.34–0.42, co-occurrence 0.16–0.26; walks 0.08–0.14).
- **Other larger domains:** walk and strength are both about 0–0.18 at every p.
- **Small domains:** the original walk could reach only 13–75 concepts. Teleportation lets
  it reach more, and once p ≥ 0.1 its ρ is about 0 (|ρ| ≤ 0.17).

**Walk length.** Walks of twice the literature's length (2T tokens, `results/<domain>/order_2T.json`, run
with `LENGTH_FACTOR=2`) find 20–70% more concepts in the larger domains. In the larger domains walk ρ changes by
≤ 0.05; signaling's claim walk, for example, goes from 0.25 to 0.28. Strength ρ on the
larger concept set drops slightly: signaling claim graph 0.53 → 0.49, immunology
co-occurrence 0.26 → 0.19. The gap narrows, but strength is still about 0.1–0.2 ahead in
signaling and immunology.

## Takeaways

- Teleportation fixes the reach problem: walks now visit concepts in every component.
- It does not fix the Heaps-law mismatch. In most domains, the literature adds new
  concepts faster than uniform random sampling does, so no walk that can revisit nodes
  can match it.
- It also does not fix the order problem. The concepts outside the LCC are found in random
  order, and the order inside the LCC gets noisier.
- In the domains where the original walk already failed, these walks are not the right
  model. The archaeology experiment points instead to topic drift, which paper seriation
  can recover.
