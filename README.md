# SciNet

Project for CS 6850 — Scientific discovery using network dynamics.

## Knowledge-graph dashboards

Interactive dashboards over knowledge graphs mined from the scientific
literature. Every edge is a claim traceable to a verbatim quote in a source
paper. The landing page (`index.html`) lists every domain; each domain has its
own page under `./<domain>/` sharing one domain-general engine.

**11 domains** (largest graph first):

| Domain | Papers | Claims | Nodes | Edges |
|---|---:|---:|---:|---:|
| ArxivDIGESTables Corpus | 810 | 7,679 | 9,196 | 10,316 |
| Cell Signaling | 477 | 9,085 | 1,982 | 4,901 |
| LLM Post-Training | 155 | 1,930 | 2,276 | 2,793 |
| Immunology | 327 | 3,981 | 730 | 1,275 |
| Moiré Materials | 67 | 622 | 1,077 | 806 |
| Scientific Computing | 88 | 591 | 731 | 485 |
| Superconductivity | 51 | 443 | 582 | 353 |
| Surfactants | 34 | 191 | 417 | 295 |
| GWAS-to-Drug Targets | 96 | 976 | 318 | 269 |
| Gene Regulatory Networks | 60 | 720 | 141 | 161 |
| Collective Dynamics | 19 | 262 | 160 | 102 |

- Node types: kinases, receptors, genes, materials, methods, … (per domain).
- Relations: `inhibits`, `activates`, `phosphorylates`, `induces`, `recruits`, …

Views: Overview · **Graph** (interactive network) · Matrix · Plots · Claims ·
Lenses · Hypotheses · Failure modes · Opportunities · Shifts · Audit.

### Run it locally

The app is static but uses ES modules + `fetch`, so it must be served over
HTTP (opening `index.html` from `file://` will not work):

```sh
python3 -m http.server 8000
# then open http://localhost:8000/
```

### Deploy on GitHub Pages

Enable Pages for this repo (Settings → Pages → deploy from `main`, root).
A `.nojekyll` file is included so `views/` and `data/` are served verbatim.
The site will be available at `https://<user>.github.io/SciNet/`.

### Layout

```
index.html          landing page: lists all domains (reads data/domains.json)
<domain>/index.html per-domain page; sets <html data-domain="…">, loads ../app.js
app.js              router + nav + theme (domain fixed per page)
data.js             fetch/cache of the JSON bundle (resolves data/ by module URL)
style.css
views/*.js          one module per view (lazy-loaded)
data/
  domains.json      domain metadata (name, title, description, stats)
  <domain>/         claims, graph, papers, lenses, discoveries, meta (per domain)
```

The frontend reads only the static JSON under `data/<domain>/`; `graph.json`
(nodes + typed edges) is the network itself, ready for analysis. Adding a domain
is drop-in: copy its `data/<domain>/` folder, add a line to `domains.json`, and
add a `<domain>/index.html` page — the engine needs no changes.

## Network experiments

### Link prediction (Luo et al. 2018 recreation)

`experiments/signaling-link-prediction/` — supervised temporal link prediction on
the signaling KG, recreating *"Scientific Discovery as Link Prediction in Influence
and Citation Graphs"* (TextGraphs-12, 2018) with influence-graph features.

Freeze the graph at a cutoff year `t`; each open 2-path `A→B→C` with no `A→C` is a
candidate, labelled positive if `A→C` appears in a later paper. A classifier predicts
which gaps get filled from graph-structure features — testing whether the shape of
the graph around a gap predicts the gap being filled (vs. assuming transitivity).

The candidate and feature stages are pure stdlib and read the KG from
`domains/signaling/` (`kg/edges.jsonl` + `refs/refs.json`), which is included:

```sh
cd experiments/signaling-link-prediction
python3 build_dataset.py --t 2012     # freeze G_t, generate candidates + labels
python3 features.py      --t 2012     # 15 influence-graph features per candidate
python3 make_results_table.py --t 2012  # render the committed results
```

The model stage (`backtest.py`) needs numpy + scikit-learn in a venv — see the
experiment's own `README.md` and `PLAN.md`. Committed `candidates/`, `features/`,
and `results/` reproduce the tables without re-running. Headline: classifiers beat
the random baseline ~6× on MAP and ~15× on P@10, while the transitive-closure
baseline fails (F1 ≈ 0.02) — exactly the paper's qualitative result on a graph
~100× smaller.

### Innovation as an edge-reinforced random walk (Iacopini et al. 2018 recreation)

`experiments/signaling-innovation-errw/` recreates *"Network dynamics of innovation
processes"* (PRL 2018): Heaps' law for the order in which concepts enter the literature,
modelled as an edge-reinforced random walk on the concept co-occurrence network, with the
reinforcement δw fitted so the walk reproduces the empirical exponent β.

```sh
cd experiments/signaling-innovation-errw
python3 run.py && python3 order.py && python3 plots.py   # numpy, scipy, networkx, matplotlib
```

Headline: the literature's β = 0.86 falls inside the paper's range, and the simulator
reproduces the paper's small-world results. On this ~2k-node network, though, the walk
saturates, so δw can be fitted only on the early part of the curve (δw* ≈ 23). At that
value the walk is far burstier than the literature, which is indistinguishable from its
locally reshuffled null. Nor does the fitted walk predict the order in which concepts appear
(Spearman ρ ≈ 0.15 per walk, below ranking by degree at 0.20); reinforcement does not change
the order at all.

### Structure-preserving ERRW variant

`experiments/signaling-innovation-errw-weighted/` reruns the ERRW on the claim graph with
parallel edges collapsed into one edge weighted by multiplicity (w⁰ = number of KG edges
between the pair, not 1), and every walk starting at the earliest paper's first concept
(`SRC@orth`, kremer1991). It includes a 2×2 ablation of the two changes.

```sh
cd experiments/signaling-innovation-errw-weighted
python3 run.py && python3 frozen.py && python3 frozen_features.py && python3 synthetic.py && python3 synthetic_large.py && python3 plots.py
```

Headline: with both changes, a plain random walk (δw* ≈ 0) matches the literature's early
β (0.865 ± 0.002 vs 0.868), so reinforcement is no longer needed. The walk still saturates
the finite graph, and on this sparse graph (⟨k⟩ ≈ 4) it is bursty even without
reinforcement, unlike the literature. The *order* in which it discovers concepts matches
the literature only at Spearman ρ ≈ 0.3 per walk (0.47 in expectation). That is no better
than ranking by node strength, and it finds late-arriving hubs (mTORC1, YAP1, PD-L1) far
too early. On graphs frozen at 2005/2010/2015, so no future information
leaks in, a walk predicts where the next five years' new concepts attach (AUC ≈ 0.69)
exactly as well as node strength, and no better. Nothing else tested beats strength either:
new concepts attach by near-linear preferential attachment in degree (α ≈ 0.93) with no
detectable aging; recency helps by ≤ 0.007 AUC, and local structure (clustering,
constraint, betweenness, coreness, community bridging) adds nothing beyond degree.
Synthetic control graphs (Watts–Strogatz /
Holme–Kim × ⟨k⟩ 4/16 × low/high clustering × four integer-weight schemes) show the claim
graph behaves like its own degree sequence, and that on every topology, fitting β forces a
bursty walk that the literature does not show. On six large (N = 50,000) graphs the full-curve fit,
impossible on the 2k-node graph, works. Mean degree sets the reinforcement needed and
clustering lowers it, but every fitted walk still revisits concepts within 2–4 steps.

### Directed multigraph ERRW variant

`experiments/signaling-innovation-errw-directed/` keeps the claim graph exactly as
extracted. Every claim is its own directed, unit-weight edge (parallel edges kept,
reinforced copy by copy, in the claim's direction only), and all 1,982 concepts are used.
The 731 dead-end concepts (no outgoing claim) force a teleport, either to a uniformly
random concept or back to the walk's start.

```sh
cd experiments/signaling-innovation-errw-directed
python3 run.py && python3 frozen_directed.py && python3 recent.py && python3 plots.py
```

Headline: the directed walker hits a dead end every ~2.8 steps, so teleport handling
dominates. Uniform teleport finds concepts too fast (early β 0.905 vs 0.868), which makes
reinforcement necessary again (δw* ≈ 2.9). Restart is far too slow, because only 819
concepts are reachable from the earliest paper's concept. Keeping direction removes the
spurious burstiness of the undirected walks: the plain directed walk is as unbursty as the
literature. But it predicts *which* concepts come next worse than undirected strength
(order ρ 0.29 vs 0.43; frozen-graph AUC −0.06). New concepts attach both upstream and
downstream of known ones, and a walk that moves only along claim direction sees only
one side. Teleporting to recently active concepts doesn't fix this. Teleporting to the walk's own
recent visits confines it to the 819 concepts reachable from its start (early β ≤ 0.76 at
any memory window or δw), because the 712 concepts that no claim points to can only be
reached by outside novelty. Teleporting to the literature's last 3 years of concepts is
the best frozen-test target (−0.039 AUC vs strength), but it doesn't reach strength.

### First-visit order across all ERRW variants

`experiments/signaling-innovation-errw-first-visit/` runs every variant above (base,
weighted, directed; δw = 0 and each fitted δw*) with walks as long as the literature
(T = 4,471 tokens for signaling). Within the concepts each walk visits, it compares the
order of first visits with the order those concepts first appear in the literature.

```sh
cd experiments/signaling-innovation-errw-first-visit
python3 first_visit.py && python3 plots.py
```

Headline: per-walk Spearman ρ is 0.10–0.25 for every variant (best: weighted walk from
the earliest paper's concept, 0.25). Simply ranking the same concepts by node strength
gives 0.30–0.58, so every walk is 0.14–0.43 behind. Reinforcement never improves the
order.

### ERRW experiments on all knowledge-graph domains

`experiments/innovation-errw-domains/` reruns the base, weighted, directed and first-visit
order experiments on the 10 other domains in `data/`. Each script takes
`SCINET_DOMAIN=<domain>`. When it is unset, the scripts run on signaling with unchanged
outputs.

```sh
cd experiments/innovation-errw-domains
python3 prepare.py && bash run_all.sh && python3 summarize.py && python3 plots.py
```

Headline:
- **Heaps' law.** Most other domains almost never reuse a concept (distinct/T 0.78–0.99
  vs 0.44 in signaling), so their literature β is 0.93–1.0. In all 10, no walk reaches
  that β at any δw.
- **Order and frozen-graph tests.** Walks never beat node strength, which repeats the
  signaling result. Immunology is the only other domain where strength itself carries
  order signal (ρ ≈ 0.35).
- **Data limits.** Six domains have claim graphs whose largest component holds under 20%
  of the concepts. The within-year paper tiebreak doesn't matter: reshuffled orders
  correlate at ρ ≥ 0.95.

See [the domains README](experiments/innovation-errw-domains/README.md).

### Network archaeology: concept order from the final graph

`experiments/innovation-network-archaeology/` tests whether snapshot methods can recover
the order in which concepts first appeared, without dates. It covers spectral seriation,
k-core/onion/min-degree peeling, closeness/PageRank/Jordan centre, and an approximate
preferential-attachment history sampler. Each is compared with node strength on the five
non-fragmented domains.

```sh
cd experiments/innovation-network-archaeology
for d in signaling immunology moire-materials llm-post-training arxivdigestables; do
  SCINET_DOMAIN=$d python3 archaeology.py; done
python3 plots.py
```

Headline:
- **Signaling and immunology:** nothing beats strength (ρ 0.45 and 0.37). Peeling ties
  it, and in signaling strength is near the ρ ≈ 0.48 that degree reaches on synthetic
  preferential-attachment graphs.
- **llm-post-training and arxivdigestables:** strength is near zero, but paper seriation
  recovers a strong time axis (|ρ| 0.76 and 0.38).
- **Orientation:** seriation finds the time axis but not its direction, so a few dated
  papers are needed to orient it.

### ERRW with uniform teleportation

`experiments/innovation-errw-teleport/` adds a teleport probability p to the co-occurrence
ERRW and the weighted claim-graph walk. At each step, the walker jumps with probability p
to a uniformly random concept, so it can reach every component, not just the largest. It
runs on all 11 domains.

```sh
cd experiments/innovation-errw-teleport
bash run_all.sh && python3 summarize.py
```

Headline:
- **Reach:** teleportation reaches the other components.
- **Heaps' law:** β stays below the literature in 8 of 11 domains even at p = 1 (pure
  uniform sampling). Those literatures introduce new concepts faster than random
  sampling with replacement (e.g. arxivdigestables: distinct/T 0.86 vs 0.59 expected).
  Only signaling (claim graph p* ≈ 0.02), immunology (p* 0.24–0.33) and gwas-drug-targets
  (0.37–0.55) can be matched.
- **Small p lowers β** on the claim graph, because the walker gets trapped in small
  components.
- **Walks twice as long** (`LENGTH_FACTOR=2`, fitted at two steps per literature token):
  β mostly falls, so only signaling can be matched (co-occurrence δw* drops from 22.8 to
  0.2). Fitted parameters depend strongly on how many walk steps count as one token.
- **Order** (walks as long as the literature): discovery-order ρ falls toward 0 as p grows. Strength stays ahead wherever
  there is any order signal.

### ERRW with negative reinforcement

`experiments/innovation-errw-negative/` lets the reinforcement δw be negative. A used edge
then loses weight (w ← max(w + δw, 0.001)), which pushes the walker toward edges it hasn't
tried. It covers both the co-occurrence and the claim-graph walks, with δw from −10 to
100 and teleport p ∈ {0, 0.01, 0.1}, on all 11 domains.

```sh
cd experiments/innovation-errw-negative
bash run_all.sh && python3 summarize.py
```

Headline:
- **Heaps' law:** β barely moves on the co-occurrence graph (signaling 0.918 → 0.919 at
  δw = −10). It rises modestly on the claim graph (signaling 0.865 → 0.884, llm-post-training
  0.827 → 0.892). The walk avoids used edges, not visited concepts, so it still revisits
  known concepts through fresh edges.
- **Fit:** no new domain can be fitted. Only signaling reaches the literature's β, as before.
- **Order:** not improved; strength stays ahead (signaling claim graph: walk ρ 0.27 vs
  strength 0.47).
- **Burstiness:** at δw = −10 the signaling co-occurrence walk is no longer bursty, like the
  literature (median reuse gap 462 vs 465 reshuffled). The fitted δw* = +18.7 is very bursty
  (2 vs 10). Claim-graph walks stay bursty, because dead ends force immediate returns.
