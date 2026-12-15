# ERRW with negative reinforcement

In the original edge-reinforced random walk (ERRW), each traversal adds δw > 0 to the
edge's weight. This makes the walker more likely to reuse edges it has already used.
Here δw may also be negative: a used edge loses weight, so the walker is pushed toward
edges it hasn't tried yet. The aim is to see whether this "novelty-seeking" walk comes
closer to the literature's Heaps exponent β, discovery order, or burstiness than the
original walk does.

Update rule: the traversed edge becomes w ← max(w + δw, 0.001).
- The floor at 0.001 keeps every edge usable. A walker whose edges are all at the floor
  picks among them uniformly.
- Once |δw| is at least an edge's weight, one traversal drops that edge to the floor. On
  the co-occurrence graph all initial weights are 1, so every δw ≤ −1 gives the same
  walk: it almost never reuses an edge while an unused one is available. On the claim
  graph, initial weights are claim counts, so the effect saturates more gradually.

Everything else matches `../innovation-errw-teleport/`:
- the two walks are the co-occurrence ERRW (unit initial weights, start uniform over the
  largest connected component, LCC) and the weighted claim-graph walk (start at the
  earliest paper's first LCC concept);
- the teleport probability p uses the same mechanism, and teleport jumps change no
  weight;
- at p = 0 and δw ≥ 0 the walk is the original one. This was checked step for step
  against `werrw.walk`.

```sh
cd experiments/innovation-errw-negative
bash run_all.sh          # all 11 domains, ~7 min; results/<domain>/{sweep,fit,order,corr}.json
python3 summarize.py     # results/summary.md, figures/fig1_beta.png
python3 best_fit.py all  # 5 well-connected domains, ~2 min; figures/fig2_heaps_best_fit_{cooccurrence,claim}.png
```

Grid:
- **δw** ∈ {−10, −3, −1, −0.3, −0.1, −0.03, −0.01, 0, 0.01, 0.1, 1, 10, 100};
- **p** ∈ {0, 0.01, 0.1}.

Measurements:
- **Heaps fit:** each grid point uses 60 walks of T tokens, where T is the literature's
  length. The early-window β uses the same fitter and window as before. δw* is where β
  crosses the literature's β, found by linear interpolation. The search runs from δw = 0
  toward negative values if β(0) is below the literature, and toward positive values if
  it is above.
- **Order:** 100 walks of T tokens at δw = 0, δw = −10 and δw*, scored as in
  `../signaling-innovation-errw-first-visit/`. For the concepts each walk found, the
  Spearman ρ between its first-visit order and the literature order is reported next to
  the ρ of the strength order of the same concepts.
- **Burstiness:** inter-event times and entropy, compared with a local reshuffle, using
  the base experiment's `corr_block`. Computed at δw*, plus δw = 0 and −10 at p = 0.

Full tables: [results/summary.md](results/summary.md).

## Results

![beta](figures/fig1_beta.png)

**1. Negative reinforcement raises β only slightly, and mostly on the claim graph.**
Going from δw = 0 to δw = −10 at p = 0:
- **Co-occurrence:** β is almost unchanged.
  - Signaling: 0.918 → 0.919.
  - arxivdigestables: 0.915 → 0.933.
  - The largest rise is superconductivity, 0.712 → 0.772.
- **Claim graph:** β rises more, and the walk finds many more concepts.
  - Signaling: 0.865 → 0.884, with 974 → 1,473 concepts found.
  - llm-post-training: 0.827 → 0.892.
  - immunology: 0.829 → 0.864.
- **Small, fragmented domains:** β sometimes falls instead. Examples are
  scientific-computing claim (0.378 → 0.306), superconductivity claim (0.497 → 0.433) and
  surfactants co-occurrence (0.808 → 0.782). A walker trapped in a small component gains
  nothing from avoiding used edges; it just cycles through all of them.

**Why the effect is small:** negative reinforcement avoids used *edges*, not visited
*concepts*. A well-connected concept has many unused edges, and most of them lead back
to concepts the walker has already seen. So the walk keeps revisiting known concepts
through fresh edges. The claim graph gains more because it is sparser and has more dead
ends and long chains, so pushing the walker off used edges does move it into new
territory.

Strong positive reinforcement (δw ≥ 10) is still what changes β the most: it traps the
walker and drives β toward 0.

**2. No new domain can be fitted.** Only signaling reaches the literature's β, and it
already could with δw ≥ 0:
- **Signaling claim graph:** δw* = −0.023 at p = 0. This is essentially 0, since β(0) =
  0.865 vs 0.868 for the literature. It is −0.71 at p = 0.01 and +5.6 at p = 0.1.
- **Signaling co-occurrence:** δw* = +18.7 at p = 0 and +29.5 at p = 0.01. Both are
  positive, as before.
- **The other 10 domains:** no δw from −10 to 100 reaches the literature's β at any of the
  three p values. Even the best combination (δw < 0 with p = 0.1) stays below it. This
  matches the teleport experiment: these literatures introduce new concepts faster than
  uniform sampling, and a walk that only avoids used edges can't do better than that.

**3. Discovery order does not improve.** Signaling and immunology are the two large
domains with a clear order signal. In both, the walk's ρ at δw = −10 is within 0.02 of
its value at δw = 0, for both walks and for p = 0 and 0.1. Strength stays ahead:
- signaling claim graph: walk ρ 0.27 vs strength 0.47;
- immunology claim graph: walk ρ 0.15 vs strength 0.38.

In the small domains (≤ 20 concepts found by the claim walk), ρ swings by up to ±0.17
between settings, which is noise.

**4. Burstiness.** A sequence is "bursty" if a concept, once used, tends to reappear
soon. It shows as a median gap between reuses, and an entropy, that are well below a
locally reshuffled copy. The literature is barely bursty; for signaling the median gap
is 282 vs 291 reshuffled.
- **Signaling co-occurrence at δw = −10:** the walk is not bursty either (gap 462 vs 465,
  entropy 0.667 vs 0.679). The fitted positive δw* = +18.7 is very bursty (gap 2 vs 10).
  So δw < 0 matches the literature's lack of burstiness, but not its β.
- **Immunology co-occurrence at δw = −10** is close to non-bursty (gap 126 vs 154).
- **Claim-graph walks stay strongly bursty even at δw = −10:**
  - the median gap is 2–6 steps outside signaling, and 81 vs 239 in signaling;
  - the cause is dead ends: a walker at a concept with a single edge must step straight
    back to the concept it just left, however weak that edge is.

**5. Heaps curves at the best-fitting δw.**
`best_fit.py` covers the five well-connected domains used in the archaeology experiment,
with no teleportation. It sweeps δw from −10 to 300 for both walks, using 200 walks per
value. It then picks a δw for each walk:
- if β crosses the literature's β, the crossing nearest 0;
- otherwise, the δw whose β is closest.

It then reruns 200 fresh walks at that δw and plots S(t) with the β of the rerun.

![best fit, co-occurrence](figures/fig2_heaps_best_fit_cooccurrence.png)

![best fit, claim graph](figures/fig2_heaps_best_fit_claim.png)

Each walk line is the mean S(t) over 200 walks. β is fitted on the
grey window [10, early_t]. The dotted line is S = t (every token new).

| domain | literature β | co-occurrence δw → β | claim graph δw → β |
|---|---|---|---|
| signaling | 0.868 | +21.8 (fit) → 0.877 | −0.155 (fit) → 0.869 |
| immunology | 0.928 | −3 (no fit) → 0.905 | −3 (no fit) → 0.864 |
| moire-materials | 0.981 | −10 (no fit) → 0.908 | −0.3 (no fit) → 0.867 |
| llm-post-training | 0.975 | −3 (no fit) → 0.938 | −0.3 (no fit) → 0.886 |
| arxivdigestables | 0.990 | −3 (no fit) → 0.928 | −0.3 (no fit) → 0.905 |

Where there is no fit, β is flat for δw ≲ −0.3, so the exact "closest" δw within that
plateau is down to noise (±0.01 in β). Signaling's co-occurrence fit sits on a steep part
of the curve, and its walks vary widely: the per-walk β sd is 0.22, because some walks get
trapped early. That is why the rerun's β (0.877) is slightly off the target.

**Summary:** letting reinforcement go negative is not the missing ingredient.
- It removes burstiness on the co-occurrence graph.
- It raises β slightly on the claim graph.
- It doesn't fit any domain that couldn't be fitted before.
- It doesn't improve the discovery order.
