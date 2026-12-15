"""Convert each dashboard domain (data/<domain>/) into the input format of the ERRW
experiments, which were written for domains/signaling/:

  inputs/<domain>/edges.jsonl   one claim edge per line: claim_id, subject, object, relation
  inputs/<domain>/refs.json     [{key, year, pmid}] where pmid is a within-year sort key

The experiments order papers by (year, pmid). The new domains have no PubMed IDs, so the
within-year key is:
  - the arXiv ID (YYMM.NNNNN -> YYMMNNNNN) when every paper with edges has an arXiv DOI
    (llm-post-training), which orders papers by month of posting;
  - otherwise the paper key in alphabetical order (first author + year), an arbitrary but
    fixed tie-break. `signaling-alpha` converts signaling the same way, to measure how much
    the tie-break matters against signaling's PMID order.
Edges of undated papers are dropped (one paper, in scientific-computing).

signaling itself is not converted: the experiments read domains/signaling/ directly, so
its results stay bit-identical. A check confirms that data/signaling/graph.json holds the
same edges, in the same order, as domains/signaling/kg/edges.jsonl.

Usage:  python3 prepare.py
"""
from __future__ import annotations

import json
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "data")
INPUTS = os.path.join(HERE, "inputs")


def domains() -> list[str]:
    return [d["name"] for d in json.load(open(os.path.join(DATA, "domains.json"))) if d["name"] != "signaling"]


def arxiv_key(doi: str | None) -> int | None:
    m = re.search(r"arxiv\.(\d{4})\.(\d{4,5})", doi or "", re.I)
    return int(m.group(1)) * 100000 + int(m.group(2)) if m else None


def convert(src: str, dst: str) -> dict:
    g = json.load(open(os.path.join(DATA, src, "graph.json")))
    papers = json.load(open(os.path.join(DATA, src, "papers.json")))
    dated = {k: int(v["year"]) for k, v in papers.items() if str(v.get("year", "")).isdigit()}
    edges = [e for e in g["edges"] if e["claim_id"].split(":", 1)[0] in dated]
    used = sorted({e["claim_id"].split(":", 1)[0] for e in edges})
    ax = {k: arxiv_key(papers[k].get("doi")) for k in used}
    by_arxiv = all(v is not None for v in ax.values())
    if by_arxiv:
        tie = ax
    else:
        tie = {k: i for i, k in enumerate(sorted(used))}
    os.makedirs(os.path.join(INPUTS, dst), exist_ok=True)
    with open(os.path.join(INPUTS, dst, "edges.jsonl"), "w") as f:
        for e in edges:
            f.write(json.dumps({"claim_id": e["claim_id"], "subject": e["source"], "object": e["target"],
                                "relation": e.get("relation")}) + "\n")
    json.dump([{"key": k, "year": str(dated[k]), "pmid": str(tie[k])} for k in used],
              open(os.path.join(INPUTS, dst, "refs.json"), "w"), indent=1)
    return {"domain": dst, "edges": len(edges), "dropped_edges": len(g["edges"]) - len(edges),
            "papers_with_edges": len(used), "within_year_order": "arXiv ID" if by_arxiv else "paper key (alphabetical)",
            "years": [min(dated[k] for k in used), max(dated[k] for k in used)]}


def check_signaling():
    g = json.load(open(os.path.join(DATA, "signaling", "graph.json")))
    orig = [json.loads(line) for line in open(os.path.join(REPO, "domains", "signaling", "kg", "edges.jsonl"))]
    a = [(e["claim_id"], e["source"], e["target"]) for e in g["edges"]]
    b = [(e["claim_id"], e["subject"], e["object"]) for e in orig]
    assert a == b, "data/signaling/graph.json differs from domains/signaling/kg/edges.jsonl"
    print(f"check: data/signaling/graph.json == domains/signaling/kg/edges.jsonl ({len(a)} edges, same order)")


def main():
    check_signaling()
    info = [convert(d, d) for d in domains()] + [convert("signaling", "signaling-alpha")]
    for r in info:
        print(r)
    json.dump(info, open(os.path.join(INPUTS, "index.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
