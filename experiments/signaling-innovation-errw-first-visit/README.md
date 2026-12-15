# First-visit order vs the literature, every ERRW variant, literature-length walks

A single comparison across all three walk experiments:
- `../signaling-innovation-errw/`: base, unit weights, random start;
- `../signaling-innovation-errw-weighted/`: undirected, weighted by multiplicity;
- `../signaling-innovation-errw-directed/`: exact directed multigraph with teleport.

**Test.**
- Every walk has **T tokens**, the length of the literature's distinct sequence (start
  included, so T − 1 steps; T = 4,471 for signaling).
- List the concepts it visited, in the order of its first visit to each.
- Compute Spearman ρ between that order and the order in which the same concepts first
  appear in the literature's distinct sequence (papers by year, then PMID; concepts in
  claim order within a paper).
- Concepts the walk never reached are left out.

**Comparison: strength order of the same concepts.** The same found concepts are ranked by
node strength, with no walk involved: degree on unit-weight graphs, undirected in + out
claim edges on the directed one. That ranking gets the same ρ. A walk that wanders into a
hub-rich region can look good only because the literature also named those hubs early;
this comparison controls for that.

Each variant uses its own start rule, weights and teleport. Each is run at δw = 0 and at
the δw* its experiment fitted to the early-window β of the distinct sequence (`fit.json`
in each folder). There are 200 walks per variant, and ± is the sd across walks.

```bash
python3 first_visit.py                          # ~10 s on 8 cores; reads each experiment's fit.json
python3 plots.py                                # figures/first_visit.png
SCINET_DOMAIN=<domain> python3 first_visit.py   # other domains: results/domains/<domain>/
```

## Results, signaling (`figures/first_visit.png`)

| experiment | variant | δw | concepts found | ρ, walk order | ρ, strength order of same concepts | walk − strength |
|---|---|---|---|---|---|---|
| base | co-occurrence, random start | 0 | 1,334 / 1,951 | +0.15 ± 0.04 | +0.30 | −0.14 |
| base | co-occurrence, random start | 23 | 715 / 1,951 | +0.10 ± 0.15 | +0.40 | −0.30 |
| base | claim graph, random start | 0 | 1,045 / 1,773 | +0.23 ± 0.04 | +0.51 | −0.28 |
| base | claim graph, random start | 0.64 | 814 / 1,773 | +0.21 ± 0.05 | +0.54 | −0.33 |
| weighted | weighted/earliest | 0 | 976 / 1,773 | **+0.25 ± 0.04** | +0.53 | −0.28 |
| weighted | weighted/earliest | 0.031 | 964 / 1,773 | +0.25 ± 0.04 | +0.53 | −0.28 |
| weighted | weighted/random | 0 | 976 / 1,773 | +0.25 ± 0.05 | +0.53 | −0.28 |
| weighted | weighted/random | 0.45 | 845 / 1,773 | +0.23 ± 0.04 | +0.55 | −0.32 |
| weighted | unweighted/earliest | 0 | 1,045 / 1,773 | +0.23 ± 0.04 | +0.51 | −0.28 |
| weighted | unweighted/earliest | 0.039 | 1,025 / 1,773 | +0.23 ± 0.04 | +0.51 | −0.28 |
| directed | uniform/earliest | 0 | 1,412 / 1,982 | +0.14 ± 0.03 | +0.47 | −0.33 |
| directed | uniform/earliest | 2.9 | 1,209 / 1,982 | +0.13 ± 0.04 | +0.49 | −0.36 |
| directed | uniform/random | 0 | 1,414 / 1,982 | +0.14 ± 0.03 | +0.47 | −0.33 |
| directed | uniform/random | 3.4 | 1,180 / 1,982 | +0.12 ± 0.04 | +0.49 | −0.37 |
| directed | restart/earliest | 0 | 362 / 1,982 | +0.24 ± 0.05 | +0.56 | −0.33 |
| directed | restart/random | 0 | 114 / 1,982 | +0.14 ± 0.25 | +0.58 | −0.43 |
| directed | recent-visit teleport, W = 100 | 0 | 398 / 1,982 | +0.19 ± 0.06 | +0.55 | −0.37 |
| directed | recent-visit teleport, W = all | 0 | 446 / 1,982 | +0.20 ± 0.06 | +0.55 | −0.35 |

(`unweighted/random` in the weighted experiment is the base claim-graph setup and is not
repeated. In `restart/random`, 96 of 200 walks found fewer than 3 concepts, mostly walks
that started at a dead end and restarted onto themselves, so its row averages the other
104. Two co-occurrence walks at δw = 23 were likewise trapped and left out.)

- **No walk orders concepts the way the literature introduced them.** Within the concepts
  each walk found, its first-visit order correlates with the literature's at ρ = 0.10–0.25.
  The best is the weighted walk from the earliest paper's concept (0.25).
- **Every walk does worse than ranking the same concepts by strength**, by 0.14–0.43.
  Strength ranks the same sets at ρ = 0.30–0.58. A walk's first-visit order is mostly the
  random path it happened to take; the literature's order follows how central a concept
  is.
- **Reinforcement never helps.** At each variant's fitted δw*, ρ is the same as at δw = 0
  or lower. The fitted walk also finds fewer concepts, and those it does find are more
  hub-dominated, which is why strength's ρ rises at δw*.
- **Directed walks with uniform teleport do worst among the well-behaved settings** (ρ 0.12–0.14). Each
  teleport drops the walker on a random concept, so the order of first visits is close to
  random. Restart and recent-visit teleport confine the walk near its start (362–446
  concepts) and order those a little better (0.19–0.24). Strength still beats them by
  0.33–0.37.
- **The co-occurrence graph is the hardest test for strength too** (0.30–0.40). In the
  dense co-occurrence network, degree carries less information about when a concept first
  appeared. Even there the walk is behind (−0.14 at δw = 0, −0.30 at δw*).

**Other domains.** `results/domains/<domain>/first_visit.json` has the same table for the
10 other knowledge-graph domains. The cross-domain summary is in
`../innovation-errw-domains/`.

**Relation to the earlier order tests.** The base `order.py` scored all nodes, with unfound
ones tied last, so that ρ also rewarded finding the right concepts at all. The weighted and
directed `order` stages ran walks until they had visited every concept and averaged over
walks. This test scores single walks of the literature's length, only on what each walk found. It
asks the narrowest question: among the concepts a run discovers, does it discover them in
the literature's order? On every measure the answer is the same: weakly, and less well than
strength.
