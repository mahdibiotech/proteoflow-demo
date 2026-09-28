# SOP-BIOINFO-001 — Analyse protéomique quantitative DIA : de l'import au livrable

*Projet démonstrateur — gabarit à adapter au système Qualité de la structure.*

| Champ | Valeur |
|---|---|
| Version | 0.1 (brouillon) |
| Auteur / Relecteur / Approbateur | à compléter |
| Date d'application | à compléter |

## 1. Objet et périmètre
Décrire la chaîne standardisée qui transforme une sortie DIA (DIA-NN, Spectronaut) en matrice quantitative, contrôle qualité, résultats statistiques, enrichissement fonctionnel et rapport. Hors périmètre : traitement des spectres bruts, plan d'expérience.

## 2. Prérequis
- Sortie logicielle : `report.tsv` ou `pg_matrix.tsv` (DIA-NN) ou export PG (Spectronaut, mapping de colonnes à valider).
- Fichier de métadonnées `samples.tsv` (`sample`, `condition`) dont les noms correspondent exactement aux runs.
- Au moins **2 réplicats** par condition (3 recommandés) ; une condition de référence déclarée.
- Environnement figé (`environment.yml`), dépôt Git à jour, aucune modification locale non commitée.

## 3. Procédure
1. Copier la configuration type ; renseigner chemins, condition de référence, seuils. **Toute déviation est écrite dans la config, jamais dans le code.**
2. Lancer `make run` (ou `python -m proteoflow run --config <fichier>`).
3. Import : filtrage FDR (Q.Value et PG.Q.Value ≤ 0,01 pour DIA-NN), un groupe de protéines par run.
4. Filtrage : protéine gardée si ≥ 70 % de valeurs valides dans au moins une condition.
5. Normalisation (médiane) puis imputation (kNN par défaut) ; consulter le benchmark d'imputation du rapport.
6. Statistiques : ANOVA à un facteur (correction BH) puis Tukey HSD ; appel significatif si q < 0,05, p Tukey < 0,05 et |log2FC| ≥ 0,58.
7. Enrichissement (jeux de gènes GMT ou STRING) et réseau (export Cytoscape).
8. Score de claim : uniquement selon la méthode validée en interne (module `scoring.py` à remplacer).

## 4. Critères d'acceptation du QC
Un échantillon est **orange/rouge** si le nombre de protéines, la corrélation intra-condition ou le CV dépassent les seuils de la config. Tout échantillon rouge est examiné et la décision (conserver/exclure) est consignée avant toute livraison. Un échantillon orange est mentionné dans le rapport.

## 5. Traçabilité et livrables
Le rapport (section 6) contient : version du logiciel, commit Git, versions des bibliothèques, SHA-256 des fichiers d'entrée, graine aléatoire, paramètres complets et **empreinte des résultats**. Deux exécutions identiques doivent produire la même empreinte (test automatisé).

## 6. Limites connues
- L'imputation influence fortement les statistiques ; la colonne `n_imputed_*` permet de repérer les résultats fragiles.
- Le lecteur Spectronaut et le mode STRING sont à valider sur données réelles.

## 7. Historique des révisions
| Version | Date | Modification |
|---|---|---|
| 0.1 | à compléter | Création |
