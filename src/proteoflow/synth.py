"""Génération d'un jeu de données SYNTHÉTIQUE au format report.tsv de DIA-NN.

Sert uniquement à démontrer et tester le pipeline sans données confidentielles ni réseau.
Effets planifiés (connus) :
  TreatmentA : GENE0001-0075 en hausse, GENE0076-0150 en baisse
  TreatmentB : GENE0001-0025 en hausse (faible) + GENE0301-0340 en hausse
Un échantillon (TreatmentB_r4) est volontairement dégradé pour illustrer le QC.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


def make_synthetic(out_dir, n_prot=1500, n_rep=4, seed=7):
    if n_prot < 500:
        raise ValueError("n_prot >= 500 requis (les effets planifiés occupent GENE0001-0340)")
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    conds = ["Control", "TreatmentA", "TreatmentB"]
    pid = [f"SYN{i:05d}" for i in range(1, n_prot + 1)]
    gene = [f"GENE{i:04d}" for i in range(1, n_prot + 1)]
    base = np.clip(rng.normal(22, 2.5, n_prot), 14, 32)

    eff = {c: np.zeros(n_prot) for c in conds}
    eff["TreatmentA"][0:75] = rng.normal(1.4, 0.3, 75)
    eff["TreatmentA"][75:150] = -rng.normal(1.3, 0.3, 75)
    eff["TreatmentB"][0:25] = rng.normal(0.9, 0.2, 25)
    eff["TreatmentB"][300:340] = rng.normal(1.2, 0.3, 40)

    runs, cond_of = [], {}
    for c in conds:
        for r in range(1, n_rep + 1):
            name = f"{c}_r{r}"
            runs.append(name)
            cond_of[name] = c
    bad = f"TreatmentB_r{n_rep}"

    noise_sd = 0.2 + 0.6 / (1 + np.exp(-(18 - base)))
    rows = []
    for run in runs:
        offset = rng.normal(0, 0.15)
        val = base + eff[cond_of[run]] + offset + rng.normal(0, 1, n_prot) * noise_sd
        p_miss = 0.9 / (1 + np.exp((val - 19.5) / 0.9)) + 0.02
        if run == bad:
            p_miss = np.clip(p_miss + 0.25, 0, 0.98)
        keep = rng.random(n_prot) > p_miss
        k_prec = rng.integers(1, 6, n_prot)
        for i in np.where(keep)[0]:
            lfq = 2 ** val[i]
            for j in range(k_prec[i]):
                qv = rng.uniform(0, 0.008) if rng.random() > 0.03 else rng.uniform(0.02, 0.05)
                rows.append((run, pid[i], f"SYN_{pid[i]}", gene[i], f"PEP{i:05d}{j}2", qv,
                             rng.uniform(0, 0.005), lfq, lfq * rng.lognormal(0, 0.2)))
    df = pd.DataFrame(rows, columns=["Run", "Protein.Group", "Protein.Names", "Genes", "Precursor.Id",
                                     "Q.Value", "PG.Q.Value", "PG.MaxLFQ", "Precursor.Quantity"])
    df.to_csv(out / "report.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": runs, "condition": [cond_of[r] for r in runs]}).to_csv(out / "samples.tsv", sep="\t", index=False)

    # Jeux de gènes : 3 enrichis par construction + 17 aléatoires
    sets = {}
    def pick(pool, k):
        return list(rng.choice(pool, k, replace=False))
    allg = np.array(gene)
    sets["SYN_SET_A_UP"] = pick(allg[0:75], 40) + pick(allg[400:], 10)
    sets["SYN_SET_A_DOWN"] = pick(allg[75:150], 40) + pick(allg[400:], 10)
    sets["SYN_SET_C_UP"] = pick(allg[300:340], 25) + pick(allg[400:], 10)
    for k in range(1, 18):
        sets[f"SYN_SET_RANDOM_{k:02d}"] = pick(allg, int(rng.integers(30, 61)))
    with open(out / "genesets.gmt", "w") as f:
        for name, g in sets.items():
            f.write(name + "\tsynthetic\t" + "\t".join(sorted(set(g))) + "\n")
    return out
