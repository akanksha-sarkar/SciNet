# Network archaeology: recovering concept order from the final graph

This experiment asks whether any network measure computed on the final graph, with no
dates, can recover the order in which concepts first appeared. In the random-walk
experiments, ordering by node strength was the best date-free baseline. Here it is tested
against three families of methods designed for this problem.

Domains: the five whose claim graph is not fragmented (largest component ≥ 30% of
concepts). These are signaling, immunology, moire-materials, llm-post-training and
arxivdigestables.

```sh
cd experiments/innovation-network-archaeology
for d in signaling immunology moire-materials llm-post-training arxivdigestables; do
  SCINET_DOMAIN=$d python3 archaeology.py           # results/<domain>.json, ~1 min total
done
python3 plots.py                                     # figures/fig1_methods.png
```

## Setup

- **Concepts scored:** those in the claim graph's largest connected component (LCC), as in
  the weighted ERRW experiment.
- **Target:** the chronological index of the first paper that mentions each concept.
  Concepts introduced by the same paper are tied, since no snapshot method can order
  them. Because of these ties, strength's ρ here differs slightly from the per-mention
  ranks used before (e.g. signaling 0.447 vs 0.43).
- **Score:** Spearman ρ between each method's estimated arrival order and the target. The
  difference from strength comes with a paired bootstrap over concepts (1,000 resamples,
  95% CI).

| family | methods |
|---|---|
| baseline | strength (claim-graph multiplicity weights), degree, random |
| seriation (see note below) | Fiedler vector of the normalized Laplacian of (a) the claim graph, (b) the concept co-occurrence hypergraph (a shared paper adds 1/(size−1)), (c) the papers by shared concepts, where a concept's time is its earliest paper's position |
| peeling | k-core number, onion layer, min-degree peeling round (Sreedharan et al. 2019); removed later = older, ties broken by strength |
| centrality | closeness, PageRank, hops from the Jordan centre (the node with the smallest eccentricity) |
| history inference | approximate posterior mean arrival time under preferential attachment (PA), using the reverse-removal proposal of Young et al. 2019 with 20 draws |

**Seriation** orders items along one dimension so that similar items end up next to each
other. The Fiedler vector of a similarity graph does this.

A Fiedler vector has no direction, so the seriation methods are oriented in two ways:
- **No dates:** high-strength concepts are taken to be early.
- **One date:** the oldest paper's concepts are taken to be early.

The best of the two orientations is reported as an upper bound.

There are two further checks:
- **Model ceiling:** synthetic PA graphs of the same size and mean degree (3 per domain),
  scored on how well degree recovers their true arrival order.
- **Spectral time diagnostic:** the largest |ρ| between paper index and any of the top 10
  eigenvectors of the paper-similarity graph. It uses dates to choose the eigenvector, so
  it is diagnostic only.

## Results

![methods](figures/fig1_methods.png)

| domain | strength | k-core | PageRank | PA sampler | paper seriation: no dates / oldest paper / best | PA ceiling (degree) |
|---|---|---|---|---|---|---|
| signaling | 0.447 | 0.449 | 0.345 | 0.415 | 0.08 / 0.16 / 0.16 | 0.48 ± 0.01 |
| immunology | 0.371 | 0.370 | 0.306 | 0.352 | −0.10 / −0.10 / 0.32 | 0.51 ± 0.03 |
| moire-materials | 0.146 | 0.129 | 0.178 | 0.101 | 0.19 / 0.19 / 0.19 | 0.59 ± 0.04 |
| llm-post-training | 0.030 | 0.020 | 0.058 | 0.012 | −0.70 / **0.76** / 0.76 | 0.51 ± 0.00 |
| arxivdigestables | 0.094 | 0.089 | 0.116 | 0.125 | **0.38** / −0.36 / 0.38 | 0.51 ± 0.01 |

All values are Spearman ρ with the literature's order. The full table, with bootstrap
intervals for every method, is in `results/<domain>.json`.

**The domains fall into two regimes.**

1. **Accumulation (signaling, immunology).** Old concepts become hubs, and strength is the
   best snapshot predictor. Peeling (k-core, onion, min-degree) ties it: differences are
   ≤ 0.002, with intervals of about ±0.01. Closeness, PageRank and the Jordan centre do
   worse. In signaling, strength (0.45) is close to what degree achieves on synthetic PA
   graphs of the same size (0.48). So most of the order a growth model would make
   recoverable is already captured. Seriation finds only a weak time axis: its best
   orientation gives 0.16 and 0.32, and the time diagnostic tops out at |ρ| 0.22–0.24.
   Averaging seriation with strength makes strength worse.
2. **Turnover (llm-post-training, arxivdigestables).** Strength carries almost no order
   (ρ 0.03 and 0.09), far below the PA ceiling of about 0.51. These fields did not grow
   by older concepts gaining links. Instead, groups of papers from the same period share
   concepts with each other and not with other periods. Paper seriation picks this up:
   |ρ| = 0.76 in llm-post-training and 0.38 in arxivdigestables. These are the largest
   order correlations found anywhere in the project. In llm-post-training, the Fiedler
   vector alone reaches |ρ| 0.74 with paper index, so time is the dominant axis of the
   paper-similarity structure.

moire-materials (323 concepts, 67 papers) is in between and too small to separate
methods. Seriation is at 0.19 vs strength at 0.15, with a difference interval of
[−0.10, +0.18].

**The catch is direction.** Seriation recovers time only up to reversal, and neither
orientation rule is reliable:
- Orienting by strength works in arxivdigestables but reverses llm-post-training
  (−0.70), because strength itself carries no order there.
- Orienting by the single oldest paper fixes llm-post-training (+0.76) but reverses
  arxivdigestables (−0.36), where the oldest paper (2005) sits at the wrong end.

In practice, seriation needs a few dated papers to fix its direction. It cannot be used
as a fully date-free predictor.

**The PA history sampler is not a fair test of Bayesian history inference.** On real data
it falls below degree in 4 of 5 domains. It also does so on synthetic graphs generated by
its own model (0.39–0.45 vs degree 0.48–0.59). Adding importance weights didn't help:
their effective sample size was about 1. A proper sequential Monte Carlo sampler, as in
Young et al., might reach or slightly exceed degree. Theory for PA growth suggests the gain
over degree would be small.

## Takeaways

- **No method beats strength where strength works.** In signaling and immunology, k-core
  and peeling tie it, and strength is near the PA model's ceiling.
- **Where strength fails, topic drift is the signal, not centrality.** Spectral seriation
  of papers by shared concepts recovers most of the order in llm-post-training (0.76) and
  a fair amount in arxivdigestables (0.38).
- **Direction needs dates.** Seriation gives a time axis but not its direction. A few
  dated papers are needed to orient it.
- **A combined predictor** would orient seriation with a small number of dated papers and
  then choose between seriation and strength according to which regime the domain is in.
  This was not tested.

References: Atkins, Boman & Hendrickson 1998 (spectral seriation); Sreedharan, Magner,
Grama & Szpankowski 2019 (*Inferring temporal information from a snapshot of a dynamic
network*); Young et al. 2019 (*Phase transition in the recoverability of network history*);
Navlakha & Kingsford 2011 (*Network archaeology*).
