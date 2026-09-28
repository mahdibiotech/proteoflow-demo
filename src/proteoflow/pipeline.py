"""Orchestration : import -> filtrage -> normalisation -> QC -> imputation -> stats -> enrichissement -> réseau -> rapport."""
from __future__ import annotations

import hashlib
import json
import platform
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import sklearn
import yaml

from . import __version__, enrich, impute, io, network, qc, scoring, stats, viz
from .report import render_report, table_html


def _git_commit() -> str:
    try:
        r = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=5)
        return r.stdout.strip() or "non versionné"
    except Exception:
        return "non versionné"


def _results_hash(processed: pd.DataFrame, diffs: dict) -> str:
    h = hashlib.sha256()
    h.update(processed.sort_index().to_csv(float_format="%.6f").encode())
    for k in sorted(diffs):
        h.update(k.encode())
        h.update(diffs[k].sort_values("protein").to_csv(index=False, float_format="%.6f").encode())
    return h.hexdigest()


def run(config_path: str) -> dict:
    with open(config_path) as f:
        cfg = yaml.safe_load(f)
    seed = cfg.get("seed", 42)
    out = Path(cfg["output_dir"])
    out.mkdir(parents=True, exist_ok=True)

    # 1. Import
    raw_lin, ann, groups = io.load_dataset(cfg)
    raw_log = impute.to_log2(raw_lin)

    # 2. Filtrage + normalisation
    filt = impute.filter_proteins(raw_log, groups, cfg["filtering"]["min_valid_fraction"])
    norm = impute.normalize(filt, cfg.get("normalization", "median"))

    # 3. Imputation (+ benchmark)
    im_cfg = cfg["imputation"]
    bench = impute.benchmark_imputation(norm, im_cfg["benchmark"], im_cfg, seed)
    imputed = impute.impute(norm, im_cfg["method"], im_cfg, seed)

    # 4. QC
    metrics, corr = qc.sample_metrics(raw_log, norm, groups, cfg["qc"])
    pca_xy, var = qc.pca_coords(imputed)

    # 5. Statistiques
    st = cfg["stats"]
    diffs = stats.anova_tukey(imputed, norm, groups, ann, st["reference"], st["alpha"], st["min_abs_log2fc"])

    # 6. Enrichissement
    en_cfg = cfg["enrichment"]
    background = set(ann.loc[imputed.index, "gene"]) - {""}
    gene_sets = enrich.read_gmt(en_cfg["gmt"]) if en_cfg["mode"] == "offline" else None
    enr = {}
    for name, d in diffs.items():
        g = [x for x in d.loc[d["significant"], "gene"] if x]
        if en_cfg["mode"] == "offline":
            enr[name] = enrich.offline_enrichment(g, background, gene_sets, en_cfg.get("min_set_size", 5))
        else:
            enr[name] = enrich.string_enrichment(g, en_cfg.get("species", 9606)) if g else pd.DataFrame()

    # 7. Réseau
    net_cfg = cfg["network"]
    ncontrast = net_cfg["contrast"] if net_cfg["contrast"] in diffs else next(iter(diffs))
    G = network.build_network(diffs[ncontrast], enr[ncontrast], net_cfg["edges"], net_cfg["max_nodes"], en_cfg.get("species", 9606))
    network.export_network(G, out)

    # 8. Scores de claims
    claims = scoring.load_claims(cfg["claims_file"]) if cfg.get("claims_file") else []
    claim_scores = scoring.score_claims(diffs, claims) if claims else pd.DataFrame()

    # 9. Sorties tabulaires
    imputed.round(6).to_csv(out / "matrix_processed_log2.csv")
    raw_lin.to_csv(out / "matrix_raw.csv")
    metrics.to_csv(out / "qc_samples.csv")
    bench.to_csv(out / "imputation_benchmark.csv", index=False)
    for name, d in diffs.items():
        d.to_csv(out / f"differential_{name}.csv", index=False)
    for name, e in enr.items():
        e.to_csv(out / f"enrichment_{name}.csv", index=False)
    if len(claim_scores):
        claim_scores.to_csv(out / "claim_scores.csv", index=False)

    rhash = _results_hash(imputed, diffs)

    # 10. Rapport
    pct_imp = round(100 * norm.isna().values.mean(), 1)
    trace = {
        "Version ProteoFlow": __version__, "Commit Git": _git_commit(),
        "Python": platform.python_version(), "pandas": pd.__version__, "numpy": np.__version__,
        "scipy": scipy.__version__, "scikit-learn": sklearn.__version__,
        "Fichier d'entrée": cfg["input"]["path"], "SHA-256 entrée": io.sha256_file(cfg["input"]["path"]),
        "SHA-256 métadonnées": io.sha256_file(cfg["input"]["metadata"]),
        "Graine aléatoire": seed, "Date d'exécution (UTC)": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S"),
        "Empreinte des résultats": rhash,
    }
    top_tables = {n: table_html(d.head(10)[["gene", "log2FC", "anova_q", "tukey_p", "direction"]]) for n, d in diffs.items()}
    ctx = {
        "title": cfg.get("project", "Rapport d'analyse protéomique"), "results_hash": rhash,
        "synthetic": "synthetic" in str(cfg["input"]["path"]),
        "n_samples": raw_log.shape[1], "n_conditions": groups.nunique(), "conditions": ", ".join(groups.unique()),
        "reference": st["reference"], "n_raw": raw_log.shape[0], "n_kept": norm.shape[0], "pct_imputed": pct_imp,
        "contrast_summary": [{"name": n, "up": int((d.direction == "up").sum()), "down": int((d.direction == "down").sum())} for n, d in diffs.items()],
        "alpha": st["alpha"], "min_lfc": st["min_abs_log2fc"],
        "flagged": [f"{s} ({r.status})" for s, r in metrics.iterrows() if r.status != "vert"],
        "fig_qc": viz.fig_qc(metrics, corr, pca_xy, var, groups), "qc_table": table_html(metrics, index=True, status_col="status"),
        "min_valid": cfg["filtering"]["min_valid_fraction"], "normalization": cfg.get("normalization", "median"),
        "impute_method": im_cfg["method"], "fig_imputation": viz.fig_imputation(bench), "bench_table": table_html(bench),
        "fig_volcano": viz.fig_volcano(diffs, st["alpha"]), "top_tables": top_tables,
        "network_contrast": ncontrast, "fig_enrichment": viz.fig_enrichment(enr[ncontrast]), "fig_network": viz.fig_network(G),
        "claims_table": table_html(claim_scores) if len(claim_scores) else "<p>Aucun claim configuré.</p>",
        "trace": trace, "params_yaml": yaml.safe_dump(cfg, allow_unicode=True, sort_keys=False),
    }
    render_report(ctx, out / "report.html")
    (out / "run_manifest.json").write_text(json.dumps({**trace, "params": cfg}, indent=2, ensure_ascii=False, default=str))
    return {"out": out, "diffs": diffs, "metrics": metrics, "results_hash": rhash, "imputed": imputed, "enrichment": enr, "claims": claim_scores}
