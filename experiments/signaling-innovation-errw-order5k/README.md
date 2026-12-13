# First-visit order vs the literature, every ERRW variant, 5,000-step walks

A single comparison across all three walk experiments:
- `../signaling-innovation-errw/`: base, unit weights, random start;
- `../signaling-innovation-errw-weighted/`: undirected, weighted by multiplicity;
- `../signaling-innovation-errw-directed/`: exact directed multigraph with teleport.

**Test.**
- Every walk runs **5,000 steps** (5,001 tokens, start included).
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
python3 order5k.py   # ~15 s on 8 cores; reads the three experiments' code and fit.json
python3 plots.py     # figures/order5k.png
```

## Results (`figures/order5k.png`)

| experiment | variant | δw | concepts found | ρ, walk order | ρ, strength order of same concepts | walk − strength |
|---|---|---|---|---|---|---|
| base | co-occurrence, random start | 0 | 1,385 / 1,951 | +0.16 ± 0.04 | +0.29 | −0.13 |
| base | co-occurrence, random start | 23 | 765 / 1,951 | +0.12 ± 0.10 | +0.39 | −0.27 |
| base | claim graph, random start | 0 | 1,099 / 1,773 | +0.23 ± 0.04 | +0.50 | −0.27 |
| base | claim graph, random start | 0.64 | 843 / 1,773 | +0.20 ± 0.05 | +0.53 | −0.33 |
| weighted | weighted/earliest | 0 | 1,027 / 1,773 | **+0.26 ± 0.04** | +0.52 | −0.27 |
| weighted | weighted/earliest | 0.031 | 1,012 / 1,773 | +0.26 ± 0.04 | +0.53 | −0.27 |
| weighted | weighted/random | 0 | 1,026 / 1,773 | +0.25 ± 0.04 | +0.52 | −0.27 |
| weighted | weighted/random | 0.45 | 879 / 1,773 | +0.24 ± 0.04 | +0.54 | −0.31 |
| weighted | unweighted/earliest | 0 | 1,097 / 1,773 | +0.24 ± 0.04 | +0.50 | −0.27 |
| weighted | unweighted/earliest | 0.039 | 1,079 / 1,773 | +0.24 ± 0.04 | +0.50 | −0.27 |
| directed | uniform/earliest | 0 | 1,477 / 1,982 | +0.15 ± 0.03 | +0.46 | −0.32 |
| directed | uniform/earliest | 2.9 | 1,250 / 1,982 | +0.13 ± 0.04 | +0.49 | −0.35 |
| directed | uniform/random | 0 | 1,474 / 1,982 | +0.14 ± 0.03 | +0.46 | −0.33 |
| directed | uniform/random | 3.4 | 1,216 / 1,982 | +0.12 ± 0.05 | +0.49 | −0.36 |
| directed | restart/earliest | 0 | 375 / 1,982 | +0.23 ± 0.04 | +0.56 | −0.33 |
| directed | restart/random | 0 | 121 / 1,982 | +0.09 ± 0.28 | +0.58 | −0.49 |
| directed | recent-visit teleport, W = 100 | 0 | 412 / 1,982 | +0.20 ± 0.06 | +0.55 | −0.36 |
| directed | recent-visit teleport, W = all | 0 | 460 / 1,982 | +0.20 ± 0.06 | +0.55 | −0.35 |

(`unweighted/random` in the weighted experiment is the base claim-graph setup and is not
repeated. In `restart/random`, 95 of 200 walks found fewer than 3 concepts, mostly walks
that started at a dead end and restarted onto themselves, so its row averages the other
105.)

- **No walk orders concepts the way the literature introduced them.** Within the concepts
  each walk found, its first-visit order correlates with the literature's at ρ = 0.09–0.26.
  The best is the weighted walk from the earliest paper's concept (0.26).
- **Every walk does worse than ranking the same concepts by strength**, by 0.13–0.49.
  Strength ranks the same sets at ρ = 0.29–0.58. A walk's first-visit order is mostly the
  random path it happened to take; the literature's order follows how central a concept
  is.
- **Reinforcement never helps.** At each variant's fitted δw*, ρ is the same as at δw = 0
  or lower. The fitted walk also finds fewer concepts, and those it does find are more
  hub-dominated, which is why strength's ρ rises at δw*.
- **Direction with uniform teleport is the worst well-behaved setting** (ρ 0.12–0.15). Each
  teleport drops the walker on a random concept, so the order of first visits is close to
  random. Restart and recent-visit teleport confine the walk near its start (375–460
  concepts) and order those a little better (0.20–0.23). Strength still beats them by
  0.33–0.36.
- **The co-occurrence substrate is the hardest test for strength too** (0.29–0.39). In the
  dense co-occurrence network degree carries less information about when a concept first
  appeared. Even there the walk is behind (−0.13 at δw = 0, −0.27 at δw*).

**Relation to the earlier order tests.** The base `order.py` scored all nodes, with unfound
ones tied last, so that ρ also rewarded finding the right concepts at all. The weighted and
directed `order` stages ran walks until they had visited every concept and averaged over
walks. This test scores single walks of a fixed length, only on what each walk found. It
asks the narrowest question: among the concepts a run discovers, does it discover them in
the literature's order? On every measure the answer is the same: weakly, and less well than
strength.
