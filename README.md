# SciNet

Project for CS 6850 — Scientific discovery using network dynamics.

## Cell-signaling knowledge graph + dashboard

An interactive dashboard over a knowledge graph mined from the cell-signaling
literature. Every edge is a claim traceable to a verbatim quote in a source
paper.

- **477 papers** · **9,085 claims** · **1,982 nodes** · **4,901 edges**
- Node types: kinases, receptors, effectors, transcription factors, ligands,
  small molecules, …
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
index.html          single-domain shell (hash-routed views)
app.js              router + nav + theme
data.js             fetch/cache of the JSON bundle
style.css
views/*.js          one module per view (lazy-loaded)
data/
  domains.json      domain metadata
  signaling/        claims, graph, papers, lenses, discoveries, meta
```

The frontend reads only the static JSON under `data/signaling/`; `graph.json`
(nodes + typed edges) is the network itself, ready for analysis.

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
python3 run.py && python3 plots.py   # numpy, scipy, networkx, matplotlib
```

Headline: the literature's β = 0.86 falls inside the paper's range, and the simulator
reproduces the paper's small-world results. On this ~2k-node network, though, the walk
saturates, so δw can be fitted only on the early part of the curve (δw* ≈ 17). At that
value the walk is far burstier than the literature, which is indistinguishable from its
locally reshuffled null.

### Structure-preserving ERRW variant

`experiments/signaling-innovation-errw-weighted/` reruns the ERRW on the claim graph with
parallel edges collapsed into one edge weighted by multiplicity (w⁰ = number of KG edges
between the pair, not 1), and every walk starting at the earliest paper's first concept
(`SRC@orth`, kremer1991). It includes a 2×2 ablation of the two changes.

```sh
cd experiments/signaling-innovation-errw-weighted
python3 run.py && python3 frozen.py && python3 synthetic.py && python3 synthetic_large.py && python3 plots.py
```

Headline: with both changes, a plain random walk (δw* ≈ 0) matches the literature's early
β (0.865 ± 0.002 vs 0.868), so reinforcement is no longer needed. The walk still saturates
the finite graph, and on this sparse graph (⟨k⟩ ≈ 4) it is bursty even without
reinforcement, unlike the literature. The *order* in which it discovers concepts matches
the literature only at Spearman ρ ≈ 0.3 per walk (0.47 in expectation). That is no better
than ranking by node strength, and it finds late-arriving hubs (mTORC1, YAP1, PD-L1) far
too early. On graphs frozen at 2005/2010/2015, so no future information
leaks in, a walk predicts where the next five years' new concepts attach (AUC ≈ 0.69)
exactly as well as node strength, and no better. Synthetic control graphs (Watts–Strogatz /
Holme–Kim × ⟨k⟩ 4/16 × low/high clustering × four integer-weight schemes) show the claim
graph behaves like its own degree sequence, and that on every topology, fitting β forces a
bursty walk that the literature does not show. On six large (N = 50,000) graphs the full-curve fit,
impossible on the 2k-node graph, works. Mean degree sets the reinforcement needed and
clustering lowers it, but every fitted walk still revisits concepts within 2–4 steps.
