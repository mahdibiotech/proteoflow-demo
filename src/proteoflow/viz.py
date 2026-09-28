"""Figures matplotlib -> PNG base64 (intégrées dans le rapport HTML)."""
from __future__ import annotations

import base64
import io

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np

PALETTE = ["#2b6cb0", "#dd6b20", "#2f855a", "#805ad5", "#b83280", "#718096"]
STATUS_COL = {"vert": "#2f855a", "orange": "#dd6b20", "rouge": "#c53030"}


def _b64(fig) -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def cond_colors(groups):
    return {c: PALETTE[i % len(PALETTE)] for i, c in enumerate(groups.unique())}


def fig_qc(metrics, corr, pca_xy, var, groups):
    cc = cond_colors(groups)
    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    m = metrics
    ax[0, 0].bar(m.index, m["n_proteins"], color=[STATUS_COL[s] for s in m["status"]])
    ax[0, 0].set_title("Protéines quantifiées par échantillon\n(couleur = statut QC)", fontsize=10)
    ax[0, 0].tick_params(axis="x", rotation=70, labelsize=7)
    order = list(groups.index)
    im = ax[0, 1].imshow(corr.loc[order, order].values, cmap="viridis", vmin=0.8, vmax=1)
    ax[0, 1].set_xticks(range(len(order)), order, rotation=70, fontsize=6)
    ax[0, 1].set_yticks(range(len(order)), order, fontsize=6)
    ax[0, 1].set_title("Corrélation entre échantillons (log2)", fontsize=10)
    fig.colorbar(im, ax=ax[0, 1], fraction=0.046)
    for c, col in cc.items():
        idx = groups.index[groups == c]
        ax[1, 0].scatter(pca_xy.loc[idx, "PC1"], pca_xy.loc[idx, "PC2"], color=col, label=c, s=50)
    ax[1, 0].set_xlabel(f"PC1 ({var[0]*100:.1f} %)")
    ax[1, 0].set_ylabel(f"PC2 ({var[1]*100:.1f} %)")
    ax[1, 0].legend(fontsize=7)
    ax[1, 0].set_title("ACP (valeurs imputées)", fontsize=10)
    ax[1, 1].bar(m["condition"].unique(), [m.loc[m["condition"] == c, "median_cv_condition"].iloc[0] for c in m["condition"].unique()],
                 color=[cc[c] for c in m["condition"].unique()])
    ax[1, 1].set_title("CV médian par condition (échelle linéaire)", fontsize=10)
    fig.tight_layout()
    return _b64(fig)


def fig_imputation(bench):
    fig, ax = plt.subplots(figsize=(6, 3.2))
    scen = list(bench["scenario"].unique())
    methods = list(bench["method"].unique())
    w = 0.8 / len(methods)
    for i, m in enumerate(methods):
        vals = [bench[(bench.scenario == s) & (bench.method == m)]["rmse"].iloc[0] for s in scen]
        ax.bar(np.arange(len(scen)) + i * w, vals, w, label=m, color=PALETTE[i])
    ax.set_xticks(np.arange(len(scen)) + w * (len(methods) - 1) / 2, scen)
    ax.set_ylabel("RMSE (log2)")
    ax.legend(fontsize=8)
    ax.set_title("Benchmark d'imputation (valeurs masquées)", fontsize=10)
    return _b64(fig)


def fig_volcano(diffs, alpha):
    n = len(diffs)
    fig, axes = plt.subplots(1, n, figsize=(5.2 * n, 4.2), squeeze=False)
    for ax, (name, d) in zip(axes[0], diffs.items()):
        y = -np.log10(d["anova_q"].clip(lower=1e-300))
        col = d["direction"].map({"up": "#c53030", "down": "#2b6cb0", "ns": "#a0aec0"})
        ax.scatter(d["log2FC"], y, c=col, s=8, alpha=0.7)
        ax.axhline(-np.log10(alpha), ls="--", lw=0.7, color="k")
        ax.set_xlabel("log2 FC")
        ax.set_ylabel("-log10 q (ANOVA)")
        ax.set_title(f"{name}\n{(d.direction=='up').sum()} ↑  /  {(d.direction=='down').sum()} ↓", fontsize=10)
    fig.tight_layout()
    return _b64(fig)


def fig_enrichment(enr, top=10):
    if enr is None or not len(enr):
        return None
    d = enr.head(top).iloc[::-1]
    fig, ax = plt.subplots(figsize=(6.5, 0.4 * len(d) + 1.2))
    ax.barh(d["term"], -np.log10(d["q"].clip(lower=1e-300)), color="#2f855a")
    ax.axvline(-np.log10(0.05), ls="--", color="k", lw=0.7)
    ax.set_xlabel("-log10 q")
    ax.tick_params(axis="y", labelsize=8)
    return _b64(fig)


def fig_network(G):
    if G.number_of_nodes() == 0:
        return None
    fig, ax = plt.subplots(figsize=(7, 6))
    pos = nx.spring_layout(G, seed=1, k=0.6)
    lfc = [G.nodes[n]["log2FC"] for n in G.nodes]
    v = max(1e-9, max(abs(x) for x in lfc))
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.15, width=0.6)
    nc = nx.draw_networkx_nodes(G, pos, ax=ax, node_color=lfc, cmap="coolwarm", vmin=-v, vmax=v, node_size=45)
    fig.colorbar(nc, ax=ax, label="log2 FC", fraction=0.04)
    ax.set_axis_off()
    ax.set_title(f"Réseau : {G.number_of_nodes()} protéines, {G.number_of_edges()} liens", fontsize=10)
    return _b64(fig)
