[🇬🇧 English](README.md) · [🇫🇷 Français](README.fr.md)

# ProteoFlow — Démonstrateur de pipeline protéomique DIA reproductible

[![Python](https://img.shields.io/badge/Python-3.x-3776AB?logo=python&logoColor=white)](https://www.python.org/) [![R](https://img.shields.io/badge/R-ANOVA%20%2B%20Tukey-276DC3?logo=r&logoColor=white)](https://www.r-project.org/) [![DIA--NN](https://img.shields.io/badge/Entrée-DIA--NN-5A5A5A)](https://github.com/vdemichev/DiaNN) [![Cytoscape](https://img.shields.io/badge/Export-Cytoscape-2B9E6F)](https://cytoscape.org/) [![Tests](https://img.shields.io/badge/Tests-6%20documentés-success)](https://github.com/mahdibiotech/proteoflow-demo)

**Positionnement :** traitement protéomique DIA reproductible, QC, benchmark d’imputation, analyse différentielle, enrichissement, export de réseaux et génération de rapports.

De la sortie DIA-NN brute à un rapport HTML de type « livrable client », ProteoFlow enchaîne : import → filtrage → normalisation → contrôle qualité → imputation avec benchmark → ANOVA + Tukey → enrichissement → export de réseau Cytoscape → scores de claims → annexe de traçabilité.

> **Les données fournies sont synthétiques**, générées par \`proteoflow synth\` avec des effets connus. Elles servent à démontrer et tester le pipeline sans données confidentielles. Elles ne permettent aucune conclusion biologique.

## Architecture

```mermaid
flowchart TD
  A[report.tsv DIA-NN + métadonnées] --> B[Import et filtrage]
  B --> C[Normalisation et QC échantillons]
  C --> D[Imputation + benchmark]
  D --> E[ANOVA + Tukey]
  E --> F[Enrichissement]
  F --> G[Export réseau<br/>Cytoscape / GraphML]
  G --> H[Scores de claims]
  H --> I[Rapport HTML + manifeste]
  B --> J[Provenance et traçabilité]
  C --> J
  D --> J
  E --> J
  I --> J
```

## Démarrage rapide

\`\`\`bash
pip install -e .            # ou : conda env create -f environment.yml
make all                    # génère les données synthétiques, exécute le pipeline
open results/demo/report.html
make test                   # 6 tests (import, imputation, statistiques, reproductibilité)
\`\`\`

## Sorties (\`results/demo/\`)

\`report.html\` · \`matrix_raw.csv\` · \`matrix_processed_log2.csv\` · \`qc_samples.csv\` · \`imputation_benchmark.csv\` · \`differential_<contraste>.csv\` · \`enrichment_<contraste>.csv\` · \`claim_scores.csv\` · \`network_nodes.csv\` / \`network_edges.csv\` / \`network.graphml\` (import Cytoscape) · \`run_manifest.json\`.

## Utiliser vos propres données

1. Déposer \`report.tsv\` (DIA-NN) et un \`samples.tsv\` (\`sample\`, \`condition\`) ; les noms doivent correspondre aux valeurs de la colonne \`Run\`.
2. Copier \`config/params.yaml\`, ajuster \`input\`, \`stats.reference\`, \`enrichment\` (GMT local ou \`mode: string\`).
3. Lancer :

\`\`\`bash
python -m proteoflow run --config ma_config.yaml
\`\`\`

## Organisation

\`\`\`
src/proteoflow/  io · impute · qc · stats · enrich · network · scoring · viz · report · pipeline · cli
config/          params.yaml (choix méthodologiques) · claims_demo.yaml
scripts/         eval_synthetic.py (rappel / faux positifs par méthode d’imputation)
R/               anova_tukey.R (recoupement statistique indépendant)
docs/            SOP_analyse_DIA.md
tests/           unittest
\`\`\`

## Choix méthodologiques et résultats de validation (données synthétiques)

\`scripts/eval_synthetic.py\` compare les méthodes d’imputation, la vérité étant connue :

| Méthode | Rappel (traitement A) | Faux positifs |
|---|---:|---:|
| Protéines complètes uniquement (aucune imputation) | 0,97 (sur 369 protéines testées) | 0 |
| kNN (défaut) | 0,81 | 1 |
| Downshift (type Perseus) | 0,37 | 1 |
| Minimum par échantillon | 0,28 | 2 |

Cause de l’écart : l’ANOVA/Tukey utilise une variance intra-groupe **commune** aux conditions ; les valeurs imputées par décalage vers le bas gonflent cette variance. C’est pourquoi le défaut est kNN ici. **Sur des données réelles, ce choix doit être revalidé** (le manquant réel diffère de la simulation, et kNN peut être anti-conservateur pour des protéines réellement absentes d’une condition).

## Limites honnêtes

- **Testé** : import DIA-NN \`report.tsv\`, QC, imputation, ANOVA/Tukey, enrichissement offline, réseau par jeux de gènes, rapport, reproductibilité (empreinte identique sur deux exécutions).
- **Non testé faute de réseau/outils** : mode STRING (\`enrich.py\`), lecteur Spectronaut et \`pg_matrix\` sur de vrais exports, script R, Cytoscape (les fichiers sont standard mais n’ont pas été ouverts dans l’application).
- Le **score de claim** est générique et ne reflète pas la méthode d’Elysia Bioscience : c’est une interface d’intégration.
- Pas de gestion de plans à plusieurs facteurs, de batch, ni de modèles avec covariables (limma/lmer) : évolutions naturelles.
- Orchestration par \`Makefile\` : Snakemake/Nextflow serait l’étape suivante pour de gros lots.

## Auteur

**Mahdi Attabi** · [GitHub](https://github.com/mahdibiotech)