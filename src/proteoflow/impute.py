"""Normalisation, filtrage, imputation et benchmark d'imputation (échelle log2)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.impute import KNNImputer


def to_log2(mat: pd.DataFrame) -> pd.DataFrame:
    return np.log2(mat.where(mat > 0))


def filter_proteins(log_df: pd.DataFrame, groups: pd.Series, min_valid_fraction: float) -> pd.DataFrame:
    """Garde les protéines avec >= min_valid_fraction de valeurs observées dans au moins UNE condition."""
    keep = pd.Series(False, index=log_df.index)
    for c in groups.unique():
        cols = groups.index[groups == c]
        keep |= log_df[cols].notna().mean(axis=1) >= min_valid_fraction
    return log_df[keep]


def normalize(log_df: pd.DataFrame, method: str = "median") -> pd.DataFrame:
    if method == "none":
        return log_df.copy()
    if method == "median":
        med = log_df.median(axis=0)
        return log_df - med + med.mean()
    raise ValueError(f"Normalisation inconnue : {method}")


def impute(log_df: pd.DataFrame, method: str, params: dict | None = None, seed: int = 42) -> pd.DataFrame:
    params = params or {}
    if method == "none":
        return log_df.copy()
    if method == "downshift":  # style Perseus : distribution décalée vers les faibles intensités
        d = params.get("downshift", {})
        shift, width = d.get("shift", 1.8), d.get("width", 0.3)
        rng = np.random.default_rng(seed)
        out = log_df.copy()
        for col in out.columns:
            s = out[col]
            m = s.isna()
            if m.any():
                mu, sd = s.mean(), s.std()
                out.loc[m, col] = rng.normal(mu - shift * sd, width * sd, int(m.sum()))
        return out
    if method == "knn":
        k = params.get("knn", {}).get("k", 5)
        arr = KNNImputer(n_neighbors=k).fit_transform(log_df.values)
        return pd.DataFrame(arr, index=log_df.index, columns=log_df.columns)
    if method == "sample_min":
        return log_df.fillna(log_df.min(axis=0))
    raise ValueError(f"Imputation inconnue : {method}")


def benchmark_imputation(log_df, methods, params, seed=42, frac=0.05):
    """RMSE de reconstruction de valeurs observées masquées artificiellement.

    Deux scénarios : MCAR (masquage aléatoire) et MNAR (masquage des faibles intensités,
    plus proche du manquant réel en DIA). Aucun scénario ne remplace un jugement d'expert.
    """
    rng = np.random.default_rng(seed)
    obs = log_df.notna().values
    q25 = np.nanpercentile(log_df.values, 25, axis=0)
    low = obs & (log_df.values <= q25)
    scenarios = {
        "MCAR": obs & (rng.random(obs.shape) < frac),
        "MNAR": low & (rng.random(obs.shape) < 0.2),
    }
    rows = []
    for scen, mask in scenarios.items():
        if mask.sum() == 0:
            continue
        masked = log_df.mask(pd.DataFrame(mask, index=log_df.index, columns=log_df.columns))
        truth = log_df.values[mask]
        for m in methods:
            pred = impute(masked, m, params, seed).values[mask]
            rows.append({"scenario": scen, "method": m, "n_masked": int(mask.sum()),
                         "rmse": float(np.sqrt(np.mean((pred - truth) ** 2)))})
    return pd.DataFrame(rows)
