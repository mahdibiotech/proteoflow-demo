"""Métriques QC par échantillon avec statut feu tricolore (seuils dans la config)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA


def sample_metrics(raw_log: pd.DataFrame, norm_filtered_log: pd.DataFrame, groups: pd.Series, qc_cfg: dict) -> pd.DataFrame:
    n_prot = raw_log.notna().sum()
    completeness = norm_filtered_log.notna().mean()
    corr = norm_filtered_log.corr()  # corrélation par paires, valeurs manquantes exclues
    lin = 2 ** norm_filtered_log

    rows = []
    med_n = n_prot.median()
    cv_by_cond = {}
    for c in groups.unique():
        cols = list(groups.index[groups == c])
        sub = lin[cols]
        ok = sub.notna().sum(axis=1) >= 3
        cv = (sub[ok].std(axis=1) / sub[ok].mean(axis=1))
        cv_by_cond[c] = float(cv.median()) if len(cv) else np.nan
    for s in raw_log.columns:
        c = groups[s]
        peers = [x for x in groups.index[groups == c] if x != s]
        wc = float(corr.loc[s, peers].median()) if peers else np.nan
        ratio = float(n_prot[s] / med_n)
        cv = cv_by_cond[c]
        status = "vert"
        r, o = qc_cfg["n_proteins_ratio"]["red"], qc_cfg["n_proteins_ratio"]["orange"]
        if ratio < o or (not np.isnan(wc) and wc < qc_cfg["within_corr"]["orange"]) or cv > qc_cfg["median_cv"]["orange"]:
            status = "orange"
        if ratio < r or (not np.isnan(wc) and wc < qc_cfg["within_corr"]["red"]) or cv > qc_cfg["median_cv"]["red"]:
            status = "rouge"
        rows.append({"sample": s, "condition": c, "n_proteins": int(n_prot[s]), "ratio_vs_median": round(ratio, 3),
                     "completeness": round(float(completeness[s]), 3), "within_corr": round(wc, 4),
                     "median_cv_condition": round(cv, 3), "status": status})
    return pd.DataFrame(rows).set_index("sample"), corr


def pca_coords(imputed_log: pd.DataFrame, n=2):
    pca = PCA(n_components=n, random_state=0)
    xy = pca.fit_transform(imputed_log.T.values)
    return pd.DataFrame(xy, index=imputed_log.columns, columns=[f"PC{i+1}" for i in range(n)]), pca.explained_variance_ratio_
