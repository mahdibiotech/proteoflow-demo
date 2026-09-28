"""Évalue rappel / faux positifs de chaque méthode d'imputation sur les données SYNTHÉTIQUES (vérité connue).

Usage : PYTHONPATH=src python3 scripts/eval_synthetic.py
Vérité : TreatmentA = GENE0001-0150 ; TreatmentB = GENE0001-0025 + GENE0301-0340.
Ne préjuge pas de la performance sur données réelles (le manquant réel est différent).
"""
import copy
import sys

import pandas as pd
import yaml

from proteoflow import impute, io, stats

cfg = yaml.safe_load(open("config/params.yaml"))
mat, ann, groups = io.load_dataset(cfg)
filt = impute.filter_proteins(impute.to_log2(mat), groups, cfg["filtering"]["min_valid_fraction"])
norm = impute.normalize(filt, "median")
truth = {"TreatmentA_vs_Control": set(range(1, 151)),
         "TreatmentB_vs_Control": set(range(1, 26)) | set(range(301, 341))}
rows = []
for method in ["none_complete_only", "downshift", "knn", "sample_min"]:
    if method == "none_complete_only":
        sub = norm.dropna()
        imp, obs = sub, sub
    else:
        imp, obs = impute.impute(norm, method, cfg["imputation"], cfg["seed"]), norm
    d = stats.anova_tukey(imp, obs, groups, ann, "Control", 0.05, 0.58)
    for k, df in d.items():
        g = df["gene"].str[4:].astype(int)
        t = g.isin(truth[k])
        sig = df["significant"]
        tp, fp = int((sig & t).sum()), int((sig & ~t).sum())
        rows.append({"méthode": method, "contraste": k, "protéines testées": len(df),
                     "vrais_effets_testés": int(t.sum()), "rappel": round(tp / max(1, t.sum()), 2),
                     "faux_positifs": fp, "FDR_observé": round(fp / max(1, tp + fp), 3)})
print(pd.DataFrame(rows).to_string(index=False))
