"""Weighted claim graph and walk start node for the structure-preserving ERRW variant.

Differences from ../signaling-innovation-errw (which this reuses for the empirical
sequence, the Heaps' fitter and the correlation measures):

  substrate : the claim graph itself (subject-object of every KG edge), undirected, with
              parallel edges collapsed into one edge whose initial weight w0_ij is the number
              of KG edges between i and j (the base experiment sets every w0_ij = 1)
  start     : the first concept of the earliest paper, i.e. the first token of the
              literature sequence (the base experiment starts each walk at a random node)

Self-loops (33 KG edges) are dropped: a step along one never reaches a new node, and the
base experiment drops them too. Walks run on the largest connected component.
"""
from __future__ import annotations

import json
import os
import sys
from collections import Counter

import networkx as nx

HERE = os.path.dirname(os.path.abspath(__file__))
BASE_DIR = os.path.abspath(os.path.join(HERE, "..", "signaling-innovation-errw"))
# appended, not prepended, so this directory's run.py / plots.py shadow the base ones
sys.path.append(BASE_DIR)

import common as base  # noqa: E402  (base experiment's data loading)

RESULTS = base.outdir(HERE, "results")      # results/domains/<d>/ for non-signaling domains
FIGURES = base.outdir(HERE, "figures")


def multiplicities() -> Counter:
    """(a, b) with a < b -> number of KG edges between a and b, either direction."""
    c = Counter()
    for line in open(base.EDGES):
        e = json.loads(line)
        a, b = e["subject"], e["object"]
        if a != b:
            c[(min(a, b), max(a, b))] += 1
    return c


def claim_graph(weighted: bool = True):
    """(node labels, [(i, j, w0)]) on the largest connected component. With
    weighted=False every w0 is 1, which is the base experiment's `kg` substrate."""
    mult = multiplicities()
    G = nx.Graph()
    G.add_weighted_edges_from((a, b, m) for (a, b), m in mult.items())
    lcc = sorted(max(nx.connected_components(G), key=len))
    idx = {v: k for k, v in enumerate(lcc)}
    edges = [(idx[a], idx[b], float(d["weight"]) if weighted else 1.0)
             for a, b, d in G.subgraph(lcc).edges(data=True)]
    return lcc, edges


def earliest_start(labels) -> tuple[str, str]:
    """(paper key, node) for the first concept of the earliest paper that has one in the
    walk's component. Papers are ordered by (year, PMID) as in the base experiment."""
    in_graph = set(labels)
    for pk, ms in base.paper_concepts():
        for x in ms:
            if x in in_graph:
                return pk, x
    raise ValueError("no paper concept lies in the graph")


def save_json(name: str, obj) -> str:
    os.makedirs(RESULTS, exist_ok=True)
    path = os.path.join(RESULTS, name)
    with open(path, "w") as f:
        json.dump(obj, f, indent=1)
    return path


def load_json(name: str):
    return json.load(open(os.path.join(RESULTS, f"{name}.json")))
