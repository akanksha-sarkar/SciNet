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
