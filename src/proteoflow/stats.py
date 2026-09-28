"""ANOVA à un facteur + Tukey HSD par protéine (échelle log2, valeurs imputées).

Appel « significatif » = q(ANOVA, BH) < alpha ET p(Tukey, contraste) < alpha ET |log2FC| >= seuil.
Attention : l'imputation réduit la variance des protéines très manquantes ; la colonne
`n_imputed` permet de filtrer ou pondérer ces cas à la lecture.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as sps


def bh(p: np.ndarray) -> np.ndarray:
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    if ok.sum():
        out[ok] = sps.false_discovery_control(p[ok], method="bh")
    return out


def anova_tukey(imputed: pd.DataFrame, observed: pd.DataFrame, groups: pd.Series, ann: pd.DataFrame,
                reference: str, alpha=0.05, min_abs_log2fc=0.58) -> dict[str, pd.DataFrame]:
    conds = [reference] + [c for c in groups.unique() if c != reference]
    if reference not in set(groups):
        raise ValueError(f"Condition de référence '{reference}' absente des métadonnées")
    cols = {c: list(groups.index[groups == c]) for c in conds}
    if any(len(v) < 2 for v in cols.values()):
        raise ValueError("Au moins 2 réplicats par condition sont nécessaires")
    arrays = [imputed[cols[c]].values for c in conds]
    f, p = sps.f_oneway(*arrays, axis=1)
    p = np.asarray(p, dtype=float)
    q = bh(p)

    n_imp = {c: (observed.loc[imputed.index, cols[c]].isna()).sum(axis=1).values for c in conds}
    means = {c: imputed[cols[c]].mean(axis=1).values for c in conds}

    tuk_p = {c: np.full(len(imputed), np.nan) for c in conds[1:]}
    for i in range(len(imputed)):
        if np.isnan(p[i]):
            continue
        res = sps.tukey_hsd(*[a[i] for a in arrays])
        for k, c in enumerate(conds[1:], start=1):
            tuk_p[c][i] = res.pvalue[k, 0]

    out = {}
    for c in conds[1:]:
        lfc = means[c] - means[reference]
        sig = (q < alpha) & (tuk_p[c] < alpha) & (np.abs(lfc) >= min_abs_log2fc)
        df = pd.DataFrame({
            "protein": imputed.index, "gene": ann["gene"].reindex(imputed.index).values,
            "log2FC": lfc, "anova_p": p, "anova_q": q, "tukey_p": tuk_p[c],
            "n_imputed_ref": n_imp[reference], "n_imputed_cond": n_imp[c],
            "significant": sig,
        })
        df["direction"] = np.where(~df["significant"], "ns", np.where(df["log2FC"] > 0, "up", "down"))
        out[f"{c}_vs_{reference}"] = df.sort_values("anova_q").reset_index(drop=True)
    return out
