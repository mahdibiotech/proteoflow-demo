"""Score de claim GÉNÉRIQUE et paramétrable (interface d'intégration d'une logique métier).

Score(claim, contraste) = 100 x moyenne sur les gènes du claim de
    min(|log2FC|, cap) / cap   si le gène est significatif dans la direction attendue, 0 sinon.
Ce n'est pas la méthode d'Elysia Bioscience : à remplacer par leur logique.
"""
from __future__ import annotations

import pandas as pd
import yaml


def load_claims(path):
    with open(path) as f:
        return yaml.safe_load(f)["claims"]


def score_claims(diffs: dict[str, pd.DataFrame], claims: list[dict], cap: float = 2.0) -> pd.DataFrame:
    rows = []
    for contrast, df in diffs.items():
        by_gene = df.drop_duplicates("gene").set_index("gene")
        for cl in claims:
            genes = cl["genes"]
            present = [g for g in genes if g in by_gene.index]
            contrib = []
            for g in present:
                r = by_gene.loc[g]
                ok = r["significant"] and r["direction"] == cl["direction"]
                contrib.append(min(abs(r["log2FC"]), cap) / cap if ok else 0.0)
            score = 100 * sum(contrib) / len(present) if present else float("nan")
            rows.append({"contrast": contrast, "claim": cl["name"], "expected": cl["direction"],
                         "genes_in_claim": len(genes), "genes_quantified": len(present),
                         "genes_confirmed": sum(c > 0 for c in contrib), "score": round(score, 1)})
    return pd.DataFrame(rows)
