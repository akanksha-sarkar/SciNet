# Random-walk experiments on every knowledge-graph domain

The edge-reinforced random walk (ERRW) experiments were built on the signaling claim graph.
This folder reruns them on the 10 other domains in `data/`, then compares the results.
The experiments are the base co-occurrence/claim walk, the weighted claim-graph walk, the
directed multigraph walk, and the first-visit order comparison (walks as long as the literature).

Full tables: [results/summary.md](results/summary.md). Machine-readable version:
`results/summary.json`.

## How it works

The experiment code is shared. Each script reads the environment variable `SCINET_DOMAIN`.
When it is unset (or `signaling`), the inputs, paths and outputs are exactly as before.
Otherwise:

- **Inputs** come from `inputs/<domain>/`. `prepare.py` builds two files from
  `data/<domain>/graph.json` and `papers.json`:
  - `edges.jsonl`: the claims (claim id, subject, object, relation);
  - `refs.json`: paper key, year, and a within-year tiebreak. The tiebreak is the arXiv ID
    for llm-post-training and the alphabetical paper key elsewhere, since only signaling
    has PMIDs.

  It drops claims from undated papers; only one claim in scientific-computing is affected.
- **Outputs** go to `<experiment>/results/domains/<domain>/` and
  `<experiment>/figures/domains/<domain>/`.
- **Early window.** It covers the same fraction of the sequence as signaling's t ≤ 1000:
  t ≤ T·1000/4471, minimum 20.
- **Frozen-graph cutoffs.** These are the publication years at the 30th, 50th and 70th
  percentiles of papers. A cutoff is kept only if it has at least 10 entry points and at
  least 10 non-entry nodes in the next 5 years, plus at least one paper in the year before
  the cutoff. (An entry point is an existing concept that a new concept first attaches
  to.) Signaling keeps 2005, 2010 and 2015. Four domains have no usable cutoff and skip
  this test.

```sh
cd experiments/innovation-errw-domains
python3 prepare.py              # inputs/<domain>/ (also inputs/signaling-alpha, see below)
bash run_all.sh                 # all stages, all domains; logs/<domain>.log, logs/stages.tsv
python3 summarize.py            # results/summary.{json,md}, incl. tie-break check
python3 plots.py                # figures/fig1-3
```

`run_all.sh` runs these stages per domain, about 43 minutes in total; arxivdigestables
alone takes about 22:

| experiment | stages |
|---|---|
| base | `run.py table1 sweep fit corr`, `order.py` |
| weighted | `run.py table1 sweep fit corr order`, `frozen.py` |
| directed | `run.py table1 sweep fit corr order`, `frozen_directed.py`, `recent.py` |
| order comparison | `first_visit.py` |

Some stages are not run here. These are the synthetic-graph studies, `frozen_features.py`,
the base small-world stage, and each experiment's per-domain `plots.py`. All of them can be
run with `SCINET_DOMAIN` set.

## The domains differ from signaling

| domain | papers | T | distinct/T | lit β early | claim-graph LCC (share of concepts) |
|---|---|---|---|---|---|
| signaling | 378 | 4,471 | 0.44 | 0.87 | 1,773 (89%) |
| arxivdigestables | 801 | 10,664 | 0.86 | 0.99 | 4,004 (44%) |
| llm-post-training | 154 | 2,931 | 0.78 | 0.98 | 1,390 (61%) |
| immunology | 173 | 1,355 | 0.54 | 0.93 | 602 (82%) |
| moire-materials | 67 | 1,248 | 0.86 | 0.98 | 323 (30%) |
| scientific-computing | 80 | 737 | 0.99 | 1.00 | 14 (2%) |
| superconductivity | 50 | 611 | 0.95 | 0.99 | 21 (4%) |
| surfactants | 32 | 448 | 0.93 | 0.99 | 75 (18%) |
| gwas-drug-targets | 58 | 375 | 0.85 | 0.93 | 61 (19%) |
| collective-dynamics | 14 | 166 | 0.96 | 1.00 | 13 (8%) |
| gene-regulatory-networks | 25 | 155 | 0.91 | 0.98 | 15 (11%) |

Column definitions:
- **T** is the length of the literature's concept sequence: each paper's distinct
  concepts, with papers in chronological order.
- **distinct/T** is the share of tokens that are a concept's first appearance.
- **LCC** (largest connected component) is the biggest piece of the claim graph in which
  every concept can reach every other.

In signaling, papers keep returning to the same concepts (distinct/T = 0.44). In most other
domains, almost every concept appears once and is never mentioned again. The literature's
Heaps exponent is therefore close to 1: the number of distinct concepts grows almost one
for one with the number of tokens. Six domains are also badly fragmented. In those, the
claim-graph walks, which stay inside the LCC, can see only 2–19% of the concepts. Only
immunology resembles signaling on both counts.

## Results

**1. Outside signaling, no walk can reproduce the literature's Heaps exponent**
([fig1](figures/fig1_heaps.png)). Each walk's β ranges over its δw sweep, but in all 10 new
domains that range stays below the literature's early-window β, so δw* does not exist. The
closest misses are immunology (co-occurrence walk up to 0.91 vs 0.93) and
arxivdigestables (directed walk up to 0.98 vs 0.99). A random walk must revisit concepts.
These literatures barely do, and the walk cannot be made to explore fast enough.

**2. Walks do not predict the order in which concepts first appear**
([fig2](figures/fig2_order.png)).
- **In the larger domains** (arxivdigestables, llm-post-training, immunology,
  moire-materials), a single walk of the literature's length has a first-visit order that
  correlates with the literature at ρ ≈ 0.01 to 0.14. The strength order of the same
  concepts (strength is the total weight of a node's edges) matches or beats it everywhere.
- **Immunology** is the one domain with a real signal, as in signaling. Walks score
  0.11–0.14 and strength scores 0.25–0.41.
- **llm-post-training, moire-materials and arxivdigestables** show essentially no
  structure: walks score 0.01–0.06 and strength 0.01–0.16.
- **The small domains** have some cells where a walk beats strength, e.g. surfactants'
  weighted claim-graph walk at ρ = 0.32 vs 0.06. Those cells come from claim-graph
  components of 13–75 nodes or co-occurrence graphs of about 100 nodes, where ρ is
  dominated by noise and by the start node.

**3. In the frozen-graph test, nothing beats strength** ([fig3](figures/fig3_frozen.png)).
The test freezes the graph at a cutoff year and asks which existing concepts new concepts
will attach to. Strength alone scores AUC 0.61–0.77.
- **The weighted walk at δw = 0** is indistinguishable from strength in every domain with
  enough data, e.g. arxivdigestables −0.005 [−0.026, +0.016] and llm-post-training
  +0.003 [−0.033, +0.038].
- **The directed walk** is significantly worse than strength in arxivdigestables (−0.086)
  and llm-post-training (−0.079). Its point estimate is also below zero in every other
  domain except gwas-drug-targets, which has only 13 entry points.
- **"Recent attention"** means how often a concept was mentioned in the last year. It
  never beats strength and is significantly worse in immunology (−0.091).
- The four small domains with a cutoff have 12–54 entry points per cutoff, so their
  intervals span ±0.1–0.3.

**4. The within-year tiebreak does not matter.** Each domain's papers were reshuffled
within each year 100 times. The reshuffled concept order correlates with the baseline at
ρ ≥ 0.95 in every domain, including arxivdigestables with up to 144 papers in a year. The
literature's early β moves by ≤ 0.03. Signaling with an alphabetical tiebreak instead of
PMID gives β 0.869 / 0.862, vs 0.868 / 0.862.

**Directed restart and recent-teleport walks are degenerate on fragmented graphs.** In
every small domain they get trapped among 2–3 nodes: a source with a single out-edge leads
into a sink, and teleporting goes back to the source. Their first-visit rows have NaN or
meaningless ρ, and the summary table leaves them out (they are still in
`results/summary.json`).

## Takeaways

- The signaling result generalises. A reinforced random walk on the claim graph does not
  explain where or in what order new concepts appear. Node strength is as good or better
  in every domain where the test has power.
- The Heaps-law match does not generalise. Signaling's β ≈ 0.87 is low enough for a walk
  to reach. The other literatures introduce almost only new concepts (β ≈ 0.93–1.0), which
  no walk on their claim graph can reach. The cause is not fewer claims per paper. That
  is a median of 7.3 outside signaling vs 13 in signaling, and arxivdigestables (12.9)
  and llm-post-training (18.1) have as many as signaling or more. The cause is that
  papers rarely reuse each other's concepts. That could be real (papers on disjoint
  subtopics) or an artefact of concept names not being normalised across papers. Either
  way, it may say more about the extracted graphs than about how those fields innovate.
- For further modelling, immunology and arxivdigestables are the useful additions:
  - immunology has signaling-like repetition and a well-connected graph;
  - arxivdigestables has the most data and the tightest frozen-test intervals.

  Results on the other domains should be read as small-sample.
