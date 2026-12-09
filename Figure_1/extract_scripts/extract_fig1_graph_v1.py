#!/usr/bin/env python3
"""Figure 1 b-d inputs: the version 1 (benchmark) knowledge graph.

Reads 02_knowledge_graphs/built_graphs/version_1/unified_graph.graphml, checks it against manifest.json (sha256, node and
edge counts, node kinds), computes a fixed-seed 2-D layout (igraph DrL) and writes to data/:
  fig1_v1_graph_summary.csv   node kind counts plus node and edge totals (panels c, d)
  fig1_v1_layout.csv.gz       node, kind, x, y (panel b)
  fig1_v1_edges_sample.csv.gz fixed-seed sample of edges as layout row indices (panel b)
  input_manifest.json         checksums of the graph and of every file written here
Run in the bgnmf environment (networkx, igraph).
"""
import hashlib
import json
from pathlib import Path

import igraph as ig
import networkx as nx
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
CLEAN = HERE.parents[1]
GRAPHS = CLEAN / "02_knowledge_graphs" / "built_graphs"
GRAPH = GRAPHS / "version_1" / "unified_graph.graphml"
DATA = HERE / "data"
SEED = 0
EDGE_SAMPLE = 40000
KIND_ORDER = ["gene", "GO_term", "cellchat_entity", "reaction", "task", "cell_type", "cell_state", "geneset"]


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    record = json.loads((GRAPHS / "manifest.json").read_text())["versions"]["version_1"]
    digest = sha(GRAPH)
    assert digest == record["sha256"], "version_1 graph checksum differs from manifest.json"
    g = nx.read_graphml(GRAPH)
    assert g.number_of_nodes() == record["nodes"] and g.number_of_edges() == record["edges"]
    kinds = pd.Series({n: d.get("kind") for n, d in g.nodes(data=True)})
    counts = kinds.value_counts()
    assert counts.to_dict() == record["node_kinds"], (counts.to_dict(), record["node_kinds"])
    assert nx.number_connected_components(g) == record["connected_components"]

    nodes = list(g.nodes())
    index = {n: i for i, n in enumerate(nodes)}
    edges = np.array([(index[a], index[b]) for a, b in g.edges()], dtype=np.int64)
    h = ig.Graph(n=len(nodes), edges=edges.tolist())
    np.random.seed(SEED)
    import random
    random.seed(SEED)
    xy = np.array(h.layout_drl().coords)

    DATA.mkdir(exist_ok=True)
    summary = pd.DataFrame({"kind": KIND_ORDER, "count": [int(counts[k]) for k in KIND_ORDER]})
    summary = pd.concat([summary, pd.DataFrame({"kind": ["total_nodes", "total_edges"],
                                                 "count": [g.number_of_nodes(), g.number_of_edges()]})])
    summary.to_csv(DATA / "fig1_v1_graph_summary.csv", index=False)
    pd.DataFrame({"node": nodes, "kind": kinds.loc[nodes].values, "x": xy[:, 0], "y": xy[:, 1]}).to_csv(
        DATA / "fig1_v1_layout.csv.gz", index=False)
    rng = np.random.default_rng(SEED)
    pick = np.sort(rng.choice(len(edges), size=min(EDGE_SAMPLE, len(edges)), replace=False))
    pd.DataFrame(edges[pick], columns=["i", "j"]).to_csv(DATA / "fig1_v1_edges_sample.csv.gz", index=False)

    files = ["fig1_v1_graph_summary.csv", "fig1_v1_layout.csv.gz", "fig1_v1_edges_sample.csv.gz"]
    (DATA / "input_manifest.json").write_text(json.dumps({
        "graph": {"path": str(GRAPH.relative_to(CLEAN)), "sha256": digest, "nodes": g.number_of_nodes(),
                  "edges": g.number_of_edges(), "node_kinds": {k: int(counts[k]) for k in KIND_ORDER}},
        "layout": {"method": "igraph layout_drl", "seed": SEED}, "edge_sample": {"n": int(len(pick)), "seed": SEED},
        "files": {f: sha(DATA / f) for f in files}}, indent=2) + "\n")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
