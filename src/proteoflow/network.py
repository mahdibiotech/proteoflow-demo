"""Construction et export d'un réseau (nœuds/arêtes CSV + GraphML) importable dans Cytoscape."""
from __future__ import annotations

from itertools import combinations
from pathlib import Path

import networkx as nx
import pandas as pd

from .enrich import string_edges


def build_network(diff: pd.DataFrame, enrich: pd.DataFrame, mode="geneset", max_nodes=120, species=9606, q_cut=0.05):
    sig = diff[diff["significant"] & (diff["gene"] != "")].copy()
    sig["abs"] = sig["log2FC"].abs()
    sig = sig.sort_values("abs", ascending=False).head(max_nodes)
    genes = set(sig["gene"])
    G = nx.Graph()
    for _, r in sig.iterrows():
        G.add_node(r["gene"], protein=r["protein"], log2FC=float(r["log2FC"]), q=float(r["anova_q"]), direction=r["direction"])
    if mode == "geneset":
        w = {}
        for _, e in enrich[enrich["q"] < q_cut].iterrows():
            members = sorted(set(e["genes"].split(";")) & genes)
            for a, b in combinations(members, 2):
                w[(a, b)] = w.get((a, b), 0) + 1
        for (a, b), n in w.items():
            G.add_edge(a, b, weight=float(n), interaction="shared_enriched_set")
    elif mode == "string":
        ed = string_edges(sorted(genes), species)
        for _, r in ed.iterrows():
            if r["gene_a"] in genes and r["gene_b"] in genes and r["gene_a"] != r["gene_b"]:
                G.add_edge(r["gene_a"], r["gene_b"], weight=float(r["weight"]), interaction="STRING")
    else:
        raise ValueError(f"Mode réseau inconnu : {mode}")
    return G


def export_network(G: nx.Graph, out_dir):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    nodes = pd.DataFrame([{"id": n, **d} for n, d in G.nodes(data=True)])
    edges = pd.DataFrame([{"source": a, "target": b, **d} for a, b, d in G.edges(data=True)],
                         columns=["source", "target", "weight", "interaction"])
    nodes.to_csv(out / "network_nodes.csv", index=False)
    edges.to_csv(out / "network_edges.csv", index=False)
    nx.write_graphml(G, out / "network.graphml")
    return nodes, edges
