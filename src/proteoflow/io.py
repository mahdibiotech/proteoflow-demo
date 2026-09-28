"""Import des sorties de logiciels DIA vers une matrice protéines x échantillons (intensités linéaires).

Chaque lecteur renvoie (matrice, annotations) :
  - matrice : DataFrame index = identifiant de groupe de protéines, colonnes = échantillons
  - annotations : DataFrame index = identifiant, colonne 'gene' (symbole principal)

Le lecteur DIA-NN suit le format documenté de report.tsv / pg_matrix.tsv.
Le lecteur Spectronaut utilise un mapping de colonnes configurable : les noms par défaut
sont ceux d'un export « PG » usuel mais n'ont PAS été validés sur un vrai fichier ici.
"""
from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _first_gene(x) -> str:
    if pd.isna(x) or str(x).strip() == "":
        return ""
    return str(x).split(";")[0].strip()


def read_diann_report(path, q_value=0.01, pg_q_value=0.01, quant_col="PG.MaxLFQ"):
    """report.tsv DIA-NN (niveau précurseur) -> matrice de groupes de protéines (PG.MaxLFQ)."""
    needed = ["Run", "Protein.Group", "Q.Value", "PG.Q.Value", quant_col]
    header = pd.read_csv(path, sep="\t", nrows=0).columns
    missing = [c for c in needed if c not in header]
    if missing:
        raise ValueError(f"Colonnes absentes de {path} : {missing}")
    df = pd.read_csv(path, sep="\t", usecols=lambda c: c in needed + ["Genes"])
    df = df[(df["Q.Value"] <= q_value) & (df["PG.Q.Value"] <= pg_q_value)]
    df = df.dropna(subset=[quant_col])
    df = df[df[quant_col] > 0]
    # PG.MaxLFQ est identique pour tous les précurseurs d'un groupe dans un run : on dédoublonne.
    pg = df.drop_duplicates(["Run", "Protein.Group"])
    mat = pg.pivot(index="Protein.Group", columns="Run", values=quant_col).astype(float)
    genes = "Genes" in df.columns
    ann = df.drop_duplicates("Protein.Group").set_index("Protein.Group")
    ann = pd.DataFrame({"gene": ann["Genes"].map(_first_gene) if genes else ""}, index=ann.index)
    return mat, ann.loc[mat.index]


def read_diann_pg_matrix(path):
    """pg_matrix.tsv DIA-NN : Protein.Group, Protein.Ids, Protein.Names, Genes, puis une colonne par run."""
    df = pd.read_csv(path, sep="\t")
    meta_cols = [c for c in ["Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description"] if c in df.columns]
    if "Protein.Group" not in df.columns:
        raise ValueError("pg_matrix invalide : colonne 'Protein.Group' absente")
    df = df.set_index("Protein.Group")
    runs = [c for c in df.columns if c not in meta_cols]
    mat = df[runs].astype(float)
    mat = mat.where(mat > 0)
    ann = pd.DataFrame({"gene": df["Genes"].map(_first_gene) if "Genes" in df.columns else ""}, index=df.index)
    return mat, ann


SPECTRONAUT_DEFAULTS = {
    "run": "R.FileName", "protein": "PG.ProteinGroups", "gene": "PG.Genes",
    "quant": "PG.Quantity", "sep": "\t",
}


def read_spectronaut(path, mapping=None):
    """Export Spectronaut niveau groupe de protéines (mapping de colonnes configurable)."""
    m = {**SPECTRONAUT_DEFAULTS, **(mapping or {})}
    df = pd.read_csv(path, sep=m["sep"])
    for key in ("run", "protein", "quant"):
        if m[key] not in df.columns:
            raise ValueError(f"Colonne Spectronaut '{m[key]}' absente : ajuster input.spectronaut dans la config")
    df = df.rename(columns={m["run"]: "Run", m["protein"]: "Protein.Group", m["quant"]: "quant"})
    df["quant"] = pd.to_numeric(df["quant"], errors="coerce")  # 'Filtered' / 'NaN' -> NaN
    df = df.dropna(subset=["quant"])
    df = df[df["quant"] > 0].drop_duplicates(["Run", "Protein.Group"])
    mat = df.pivot(index="Protein.Group", columns="Run", values="quant").astype(float)
    if m["gene"] in df.columns:
        a = df.drop_duplicates("Protein.Group").set_index("Protein.Group")[m["gene"]].map(_first_gene)
    else:
        a = pd.Series("", index=mat.index)
    return mat, pd.DataFrame({"gene": a.reindex(mat.index).fillna("")})


def read_metadata(path) -> pd.Series:
    """samples.tsv (sample, condition) -> Series condition indexée par échantillon."""
    md = pd.read_csv(path, sep="\t")
    for c in ("sample", "condition"):
        if c not in md.columns:
            raise ValueError(f"Métadonnées : colonne '{c}' manquante")
    if md["sample"].duplicated().any():
        raise ValueError("Métadonnées : noms d'échantillons dupliqués")
    return md.set_index("sample")["condition"].astype(str)


def load_dataset(cfg: dict):
    """Charge la matrice + métadonnées selon la config, et vérifie leur cohérence."""
    inp = cfg["input"]
    fmt = inp["format"]
    if fmt == "diann_report":
        d = inp.get("diann", {})
        mat, ann = read_diann_report(inp["path"], d.get("q_value", 0.01), d.get("pg_q_value", 0.01), d.get("quant_col", "PG.MaxLFQ"))
    elif fmt == "diann_pg_matrix":
        mat, ann = read_diann_pg_matrix(inp["path"])
    elif fmt == "spectronaut":
        mat, ann = read_spectronaut(inp["path"], inp.get("spectronaut"))
    else:
        raise ValueError(f"Format inconnu : {fmt}")

    groups = read_metadata(inp["metadata"])
    absent = sorted(set(groups.index) - set(mat.columns))
    if absent:
        raise ValueError(f"Échantillons des métadonnées absents des données : {absent}. Colonnes : {list(mat.columns)}")
    extra = sorted(set(mat.columns) - set(groups.index))
    if extra:
        print(f"[avertissement] échantillons ignorés (absents des métadonnées) : {extra}")
    mat = mat[list(groups.index)]
    return mat, ann, groups
