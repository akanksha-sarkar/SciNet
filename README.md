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

`experiments/signaling-innovation-errw-order5k/` runs every variant above (base, weighted,
directed; δw = 0 and each fitted δw*) for 5,000 steps. Within the concepts each walk
visits, it compares the order of first visits with the order those concepts first appear
in the literature.

```sh
cd experiments/signaling-innovation-errw-order5k
python3 order5k.py && python3 plots.py
```

Headline: per-walk Spearman ρ is 0.09–0.26 for every variant (best: weighted walk from
the earliest paper's concept, 0.26). Simply ranking the same concepts by node strength
gives 0.29–0.58, so every walk is 0.13–0.49 behind. Reinforcement never improves the
order.
