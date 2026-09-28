"""Enrichissement fonctionnel : mode offline (GMT local, Fisher + BH) ou API STRING.

Le mode STRING n'a PAS pu être testé dans l'environnement de développement (pas de réseau) :
à valider sur une machine connectée avant usage.
"""
from __future__ import annotations

import io
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
from scipy import stats as sps

from .stats import bh


def read_gmt(path) -> dict[str, set[str]]:
    sets = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) > 2:
                sets[parts[0]] = set(x for x in parts[2:] if x)
    return sets


def offline_enrichment(genes, background, gene_sets, min_size=5) -> pd.DataFrame:
    genes, background = set(genes) & set(background), set(background)
    rows = []
    for name, members in gene_sets.items():
        m = members & background
        if len(m) < min_size:
            continue
        a = len(genes & m)
        b = len(genes) - a
        c = len(m) - a
        d = len(background) - a - b - c
        odds, p = sps.fisher_exact([[a, b], [c, d]], alternative="greater")
        rows.append({"term": name, "overlap": a, "set_size": len(m), "odds_ratio": odds, "p": p,
                     "genes": ";".join(sorted(genes & m))})
    df = pd.DataFrame(rows, columns=["term", "overlap", "set_size", "odds_ratio", "p", "genes"])
    if len(df):
        df["q"] = bh(df["p"].values)
        df = df.sort_values("p").reset_index(drop=True)
    else:
        df["q"] = []
    return df


def _post(url, fields, timeout=60) -> pd.DataFrame:
    data = urllib.parse.urlencode(fields).encode()
    req = urllib.request.Request(url, data=data)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return pd.read_csv(io.StringIO(r.read().decode()), sep="\t")


def string_enrichment(genes, species=9606) -> pd.DataFrame:
    """Enrichissement via l'API STRING (fdr fourni par STRING). Non testé hors ligne."""
    df = _post("https://string-db.org/api/tsv/enrichment",
               {"identifiers": "\r".join(genes), "species": species, "caller_identity": "proteoflow-demo"})
    return pd.DataFrame({"term": df["term"] + " | " + df["description"], "overlap": df["number_of_genes"],
                         "set_size": df["number_of_genes_in_background"], "odds_ratio": np.nan,
                         "p": df["p_value"], "genes": df["preferredNames"].str.replace(",", ";"), "q": df["fdr"]})


def string_edges(genes, species=9606, min_score=0.4) -> pd.DataFrame:
    """Interactions STRING entre gènes. Non testé hors ligne."""
    df = _post("https://string-db.org/api/tsv/network",
               {"identifiers": "\r".join(genes), "species": species, "required_score": int(min_score * 1000),
                "caller_identity": "proteoflow-demo"})
    return pd.DataFrame({"gene_a": df["preferredName_A"], "gene_b": df["preferredName_B"], "weight": df["score"]})
