# Tabagisme maternel et poids de naissance — projet de statistique et d'économétrie

Projet individuel (thème 2 : « Poids des nouveau-nés et tabagisme des femmes »).
Analyse complète en **Python** et en **R** des 4 642 naissances du jeu `cattaneo2`
(Cattaneo, 2010, *Journal of Econometrics* ; diffusion StataCorp), selon le plan
en 11 points du sujet.

## Contenu du dossier

| Fichier / dossier | Description |
|---|---|
| `project_report.pdf` | Rapport final (en français) |
| `analysis_python.py` | Implémentation Python complète, résumé d'une ligne `RÉPONSE` après chaque section (réponses détaillées dans le rapport) |
| `analysis_R.R` | Implémentation R indépendante et équivalente, mêmes lignes `RÉPONSE` |
| `dataset_original.csv` | Données originales (conversion sans modification de `data_raw/cattaneo2.dta`) |
| `dataset_cleaned.csv` | Données nettoyées (écrites par `analysis_python.py`) |
| `data_raw/cattaneo2.dta` | Fichier Stata d'origine (MD5 `3ef69dc37367bf510bf46edd3526689b`) |
| `figures/python/`, `figures/R/` | Toutes les figures produites par chaque langage |
| `tables/python/`, `tables/R/` | Tous les tableaux (CSV) + résultats clés (`results_python.json`, `results_R.json`) |

> `figures/R/` et `tables/R/` contiennent les sorties complètes de l'exécution de référence de
> `analysis_R.R` (R 4.6.2, Windows 11) : 21 figures, 29 tableaux CSV, `dataset_cleaned_R.csv`
> (contrôle : identique au jeu nettoyé Python), `results_R.json` et le journal `run_R_log.txt`.

## Arborescence

```
projet_poids_naissance/
├── project_report.pdf
├── analysis_python.py
├── analysis_R.R
├── build_report.py
├── assets/       (Paged.js, polices Latin Modern, logos de la page de garde)
├── README.md
├── dataset_original.csv
├── dataset_cleaned.csv
├── data_raw/cattaneo2.dta
├── figures/
│   ├── python/   (23 PNG)
│   └── R/        (21 PNG)
└── tables/
    ├── python/   (29 CSV + results_python.json)
    └── R/        (29 CSV + dataset_cleaned_R.csv + results_R.json + run_R_log.txt)
```

## Source des données

* Cattaneo, M. D. (2010). Efficient semiparametric estimation of multi-valued treatment effects
  under ignorability. *Journal of Econometrics*, 155(1), 138-154.
* Données d'origine : naissances uniques de Pennsylvanie, Almond, Chay & Lee (2005), *QJE*.
* Fichier : jeu d'exemple Stata `cattaneo2.dta` (`webuse cattaneo2`, https://www.stata-press.com/data/),
  étiquette « Excerpt from Cattaneo (2010) Journal of Econometrics 155: 138–154 ».
  Authentifié en reproduisant exactement l'exemple `teffects ra` du manuel Stata (ATE = −239,64 g ;
  moyenne potentielle 3 403,24 g).

## Reproduire l'analyse

Toutes les commandes se lancent depuis ce dossier. Graine aléatoire fixée : 20261213.

### Python (≥ 3.10)

```bash
pip install pandas numpy scipy statsmodels scikit-learn matplotlib seaborn prince adjustText
python analysis_python.py          # ~20 s ; écrit dataset_cleaned.csv, figures/python, tables/python
```

### R (≥ 4.2)

```bash
Rscript analysis_R.R               # installe automatiquement les paquets CRAN manquants
```
Paquets : sandwich, lmtest, car, MASS, quantreg, FactoMineR, factoextra, corrplot, jsonlite.
Sous RStudio : ouvrir le projet, définir le répertoire de travail sur ce dossier, puis `source("analysis_R.R")`.

### Rapport PDF

```bash
pip install playwright && playwright install chromium   # ou CHROME_PATH=/chemin/vers/chrome
python build_report.py             # lit tables/python et tables/R, écrit project_report.pdf
                                   # mise en page type rapport LaTeX (Paged.js + Latin Modern, dans assets/) ;
                                   # page de garde modifiable en tête de build_report.py (AUTEUR, ENCADRANT...)
```

## Correspondance avec le plan du sujet

| Point | Script (ligne `RÉPONSE`) | Rapport |
|---|---|---|
| 1. Thème et données | Section 1 | §1-2 |
| 2. Variables et hypothèses | Section 2 | §3 |
| 3. Distributions | Section 3 | §6 |
| 4. Corrélations entre X | Section 4 | §7 |
| 5. Lien X-Y | Section 5 | §8 |
| 6. Régression | Section 6 | §9 |
| 7. Biais | Section 7 | §10 |
| 8. Groupes | Section 8 | §11 |
| 9. ACP | Section 9 | §12 |
| 10. Discussion | Section 10 | §14-16 |
| 11. ACM | Section 11 | §13 |

## Choix de nettoyage (résumé)

Zéros non plausibles recodés en manquants (`fage`, `fedu`, `medu`, `order`), 12 incohérences
visites / trimestre corrigées, `monthslb` non défini pour les premiers-nés (exclu des modèles),
`deadkids` incohérent avec `fbaby` (non utilisé en régression), valeurs extrêmes plausibles conservées
et testées (distance de Cook, Huber, régressions quantiles). Détails : ligne `RÉPONSE (audit)` des scripts
et §1.4 du rapport.
