# -*- coding: utf-8 -*-
"""
=============================================================================
 PROJET DE STATISTIQUE ET D'ÉCONOMÉTRIE
 Thème 2 : Poids des nouveau-nés et tabagisme des femmes enceintes
 Implémentation Python (équivalente à analysis_R.R)
=============================================================================

 Données : « cattaneo2 » — extrait de Cattaneo (2010, Journal of Econometrics
 155 : 138-154), diffusé par Stata (jeu d'exemple officiel `webuse cattaneo2`),
 construit à partir de la base de naissances uniques (singletons) de
 Pennsylvanie utilisée par Almond, Chay & Lee (2005, QJE). 4 642 naissances,
 23 variables.

 Installation (Python >= 3.10) :
     pip install pandas numpy scipy statsmodels scikit-learn matplotlib seaborn prince adjustText

 Exécution (depuis le dossier du projet) :
     python analysis_python.py

 Sorties :
     dataset_cleaned.csv            jeu nettoyé
     figures/python/*.png           toutes les figures
     tables/python/*.csv            tous les tableaux
     tables/python/results_python.json  résultats clés (contrôle R / Python / rapport)

 Les réponses aux questions du professeur figurent dans les blocs de
 commentaires « RÉPONSE » placés directement après chaque section de code.
 Les nombres cités dans ces commentaires proviennent de l'exécution de ce
 script (graine aléatoire fixée) ; le script les ré-imprime à chaque exécution.
=============================================================================
"""

# ---------------------------------------------------------------------------
# 0. Configuration
# ---------------------------------------------------------------------------
import json
import os
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import prince
from adjustText import adjust_text
import seaborn as sns
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.diagnostic import het_breuschpagan, het_white, linear_reset
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.stats.stattools import jarque_bera

warnings.filterwarnings("ignore")
SEED = 20261213
np.random.seed(SEED)

ROOT = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(ROOT, "figures", "python")
TAB = os.path.join(ROOT, "tables", "python")
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

# Palette (validée daltonisme) : bleu = non-fumeuse, orange = fumeuse
C_NON, C_SMK, C_GREY = "#257de0", "#f47230", "#8c8c8c"
plt.rcParams.update({
    "figure.dpi": 110, "savefig.dpi": 150, "font.size": 10,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6,
    "axes.titleweight": "bold",
})

RESULTS = {}


def savefig(name):
    plt.tight_layout()
    plt.savefig(os.path.join(FIG, name), bbox_inches="tight")
    plt.close()


def savetab(df, name, index=True):
    df.to_csv(os.path.join(TAB, name), index=index, float_format="%.6g")


def stars(p):
    return "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""


def title(txt):
    print("\n" + "=" * 78 + f"\n{txt}\n" + "=" * 78)


# ---------------------------------------------------------------------------
# AUDIT ET PRÉPARATION DES DONNÉES (Phase 2)
# ---------------------------------------------------------------------------
title("AUDIT DES DONNÉES")
raw = pd.read_csv(os.path.join(ROOT, "dataset_original.csv"))
print("Dimensions :", raw.shape)
print(raw.dtypes.value_counts())

audit = pd.DataFrame({
    "type": raw.dtypes.astype(str),
    "n_NA": raw.isna().sum(),
    "n_zero": (raw == 0).sum(),
    "min": raw.min(), "max": raw.max(),
    "n_unique": raw.nunique(),
})
savetab(audit, "00_audit_variables.csv")
print(audit.to_string())

n_dup = int(raw.duplicated().sum())
print("Doublons exacts :", n_dup)

# Incohérences repérées
checks = {
    "fage == 0 (âge du père = 0, code manquant)": int((raw.fage == 0).sum()),
    "fedu == 0 (éducation du père = 0)": int((raw.fedu == 0).sum()),
    "medu == 0 (éducation de la mère = 0)": int((raw.medu == 0).sum()),
    "order == 0 alors que fbaby == 0": int(((raw.order == 0) & (raw.fbaby == 0)).sum()),
    "order == 4 (modalité absente du codage)": int((raw.order == 4).sum()),
    "prenatal >= 1 mais nprenatal == 0": int(((raw.prenatal >= 1) & (raw.nprenatal == 0)).sum()),
    "fbaby == 0 mais monthslb == 0": int(((raw.fbaby == 0) & (raw.monthslb == 0)).sum()),
    "fbaby == 1 mais deadkids == 1": int(((raw.fbaby == 1) & (raw.deadkids == 1)).sum()),
    "msmoke incohérent avec mbsmoke": int(((raw.msmoke > 0) != (raw.mbsmoke == 1)).sum()),
    "prenatal1 incohérent avec prenatal": int(((raw.prenatal == 1) != (raw.prenatal1 == 1)).sum()),
    "lbweight incohérent avec bweight < 2500": int(((raw.bweight < 2500) != (raw.lbweight == 1)).sum()),
    "bweight < 1000 g (extrême, plausible)": int((raw.bweight < 1000).sum()),
    "bweight > 4500 g (macrosomie, plausible)": int((raw.bweight > 4500).sum()),
    "mage < 16 ans": int((raw.mage < 16).sum()),
    "nprenatal > 25 visites": int((raw.nprenatal > 25).sum()),
}
checks_df = pd.Series(checks, name="n").to_frame()
savetab(checks_df, "00_audit_incoherences.csv")
print(checks_df.to_string())

# --- Nettoyage -------------------------------------------------------------
df = raw.copy()
df.loc[df.fage == 0, "fage"] = np.nan
df.loc[df.fedu == 0, "fedu"] = np.nan
df.loc[df.medu == 0, "medu"] = np.nan
df.loc[df.order == 0, "order"] = np.nan
df.loc[(df.prenatal >= 1) & (df.nprenatal == 0), "nprenatal"] = np.nan
# Intervalle intergénésique : non défini pour un premier enfant ; 0 impossible sinon
df.loc[df.fbaby == 1, "monthslb"] = np.nan
df.loc[(df.fbaby == 0) & (df.monthslb == 0), "monthslb"] = np.nan

# Variables dérivées (libellés explicites)
df["smoke_cat"] = df.msmoke.map({0: "0 cig/j", 1: "1-5 cig/j", 2: "6-10 cig/j", 3: "11+ cig/j"})
df["smoker"] = df.mbsmoke.map({0: "Non-fumeuse", 1: "Fumeuse"})
df["medu_cat"] = pd.cut(df.medu, [0, 11, 12, 15, 17], labels=["<12 ans", "12 ans", "13-15 ans", "16+ ans"])
df["mage_cat"] = pd.cut(df.mage, [0, 19, 34, 99], labels=["<20 ans", "20-34 ans", "35+ ans"])
df["prenatal_cat"] = df.prenatal.map({0: "Aucune", 1: "T1", 2: "T2", 3: "T3"})
df["mage2"] = df.mage ** 2

df.to_csv(os.path.join(ROOT, "dataset_cleaned.csv"), index=False)
na_after = df.isna().sum()
na_after = na_after[na_after > 0]
savetab(na_after.to_frame("n_NA_apres_nettoyage"), "00_NA_apres_nettoyage.csv")
print("\nValeurs manquantes après nettoyage :\n", na_after.to_string())
RESULTS["audit"] = {"n": int(len(raw)), "p": int(raw.shape[1]), "duplicates": n_dup,
                    "na_after": {k: int(v) for k, v in na_after.items()},
                    "checks": checks}

# ---------------------------------------------------------------------------
# RÉPONSE — AUDIT ET PRÉPARATION DES DONNÉES
# Résultat : 4 642 observations x 23 variables, toutes numériques (entiers), aucune
# valeur manquante explicite (NA) et aucun doublon exact. L'audit révèle toutefois
# des valeurs manquantes « déguisées » et des incohérences :
#   * fage = 0 (294 cas), fedu = 0 (251) et medu = 0 (42) : un âge du père nul est
#     impossible et 0 année d'études est très improbable (0,9 % des mères contre
#     une proportion quasi nulle dans les statistiques de l'époque) -> codes de
#     non-réponse, recodés en NA.
#   * order = 0 pour 4 enfants qui ne sont pas des premiers-nés -> NA. La modalité
#     order = 4 n'existe pas (le codage saute de 3 à 5) : particularité de
#     l'extrait d'origine ; la variable n'est utilisée que dans l'ACP.
#   * 12 mères déclarent une 1re visite prénatale (prenatal >= 1) mais 0 visite
#     (nprenatal = 0) -> nprenatal mis à NA pour ces 12 cas.
#   * monthslb (mois depuis la naissance précédente) vaut 0 pour les 2 033
#     premiers-nés (non défini) et pour 212 enfants de rang >= 2 (impossible) ->
#     NA. Il reste 2 397 valeurs : la variable est exclue des régressions et de l'ACP.
#   * deadkids = 1 pour 409 premiers-nés, ce qui contredit son libellé (« naissances
#     antérieures où le nouveau-né est décédé »). Faute de documentation
#     permettant de trancher, la variable n'est PAS utilisée comme régresseur
#     (elle est seulement décrite).
#   * 1 bébé de exactement 2 500 g est codé lbweight = 1 : seuil « <= 2 500 g »
#     dans la source ; laissé tel quel (impact négligeable).
#   * Valeurs extrêmes : 27 poids < 1 000 g, 84 poids > 4 500 g, 48 mères de moins
#     de 16 ans, 5 mères avec plus de 25 visites. Elles sont biologiquement
#     plausibles (grands prématurés, macrosomies, grossesses adolescentes, grossesses
#     à risque) : elles sont CONSERVÉES et leur influence est testée en section 7.
# Le fichier original (dataset_original.csv) n'est jamais modifié ; le jeu nettoyé
# est enregistré séparément (dataset_cleaned.csv). Les modèles sont estimés sur
# les cas complets de leurs variables (n = 4 589 pour M1-M4, 4 255 avec les
# variables du père). Limite : la suppression des cas incomplets suppose des
# données manquantes aléatoires ; elle concerne ici 1,1 % de l'échantillon pour les
# modèles principaux, donc le risque de biais de sélection est faible.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 1 — Présentation du thème et de la base de données
# ---------------------------------------------------------------------------
title("SECTION 1 — PRÉSENTATION")
print(f"Observations : {len(df)} naissances ; variables : {raw.shape[1]}")
print("Part de mères fumeuses : %.4f" % df.mbsmoke.mean())
print("Poids moyen : %.1f g" % df.bweight.mean())
RESULTS["s1"] = {"share_smokers": float(df.mbsmoke.mean()), "mean_bw": float(df.bweight.mean())}

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 1 : PRÉSENTATION DU THÈME ET DES DONNÉES
# Thème : effet du tabagisme maternel pendant la grossesse sur le poids de
# naissance. Le faible poids de naissance (< 2 500 g) est un prédicteur majeur de
# mortalité infantile et de difficultés de santé et de scolarité ultérieures ; le
# tabac est le principal facteur de risque évitable.
# Source : jeu « cattaneo2 », extrait diffusé par StataCorp (jeu d'exemple
# officiel, manuel [TE] teffects) des données utilisées par Cattaneo (2010,
# Journal of Econometrics, 155(1), 138-154). Il s'agit de naissances uniques
# (singletons) de Pennsylvanie (États-Unis) issues des fichiers de natalité
# utilisés par Almond, Chay & Lee (2005, Quarterly Journal of Economics) - fin des
# années 1980 / début des années 1990.
# Population : naissances vivantes uniques en Pennsylvanie ; échantillon :
# 4 642 naissances (unité statistique = la naissance / le couple mère-enfant).
# Contexte chiffré : 18,6 % des mères ont fumé pendant la grossesse ; poids moyen
# 3 361,7 g. Authenticité vérifiée : l'estimateur d'ajustement par régression du
# manuel Stata (teffects ra, covariables prenatal1 mmarried mage fbaby) est
# reproduit exactement (ATE = -239,64 g ; moyenne potentielle des non-fumeuses
# = 3 403,24 g).
# Limite : données observationnelles (pas d'expérience contrôlée), anciennes et
# limitées à un État -> la validité externe actuelle est limitée.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 2 — Variables d'intérêt et hypothèses
# ---------------------------------------------------------------------------
title("SECTION 2 — VARIABLES ET HYPOTHÈSES")
variables = pd.DataFrame([
    ("bweight", "Y", "quantitative", "Poids de naissance (g)", "variable endogène"),
    ("mbsmoke", "X principal", "binaire", "Mère fumeuse pendant la grossesse", "-"),
    ("msmoke", "X principal", "ordinale (4)", "Intensité : 0, 1-5, 6-10, 11+ cig/j", "- (dose-réponse)"),
    ("mage", "X", "quantitative", "Âge de la mère", "+ puis - (concave)"),
    ("medu", "X", "quantitative", "Années d'études de la mère", "+"),
    ("mmarried", "X", "binaire", "Mère mariée", "+"),
    ("fbaby", "X", "binaire", "Premier enfant", "-"),
    ("prenatal1", "X", "binaire", "1re visite prénatale au 1er trimestre", "+"),
    ("nprenatal", "X", "quantitative", "Nombre de visites prénatales", "+ (endogène ?)"),
    ("alcohol", "X", "binaire", "Alcool pendant la grossesse", "-"),
    ("mrace", "X", "binaire", "Mère blanche", "+"),
    ("mhisp", "X", "binaire", "Mère hispanique", "?"),
    ("foreign", "X", "binaire", "Mère née à l'étranger", "+ (healthy immigrant)"),
    ("fage", "X (contrôle)", "quantitative", "Âge du père", "?"),
    ("fedu", "X (contrôle)", "quantitative", "Années d'études du père", "+"),
    ("order", "X (ACP)", "quantitative", "Rang de naissance", "+"),
    ("lbweight", "Y binaire", "binaire", "Poids < 2 500 g", "+ avec tabac"),
], columns=["variable", "role", "type", "definition", "signe_attendu"])
savetab(variables, "02_variables_hypotheses.csv", index=False)
print(variables.to_string(index=False))

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 2 : VARIABLES ET HYPOTHÈSES
# Variable endogène Y : bweight, poids de naissance en grammes (quantitative
# continue). Variante binaire : lbweight (faible poids < 2 500 g), modélisée par
# un logit en complément.
# Variable explicative principale : mbsmoke (mère fumeuse) et son intensité
# msmoke (0, 1-5, 6-10, 11+ cigarettes/jour).
# Hypothèses (sens attendu des relations) :
#   H1 : tabac -> poids plus faible (signe -), avec un effet croissant avec
#        l'intensité (relation dose-réponse) : la nicotine et le monoxyde de
#        carbone réduisent l'oxygénation et la croissance du fœtus.
#   H2 : capital socio-économique (études de la mère medu, mariage mmarried) -> + :
#        meilleure nutrition, moindre stress, meilleur accès aux soins.
#   H3 : suivi prénatal (prenatal1, nprenatal) -> + ; mais nprenatal est
#        potentiellement endogène (causalité inverse : une grossesse plus courte
#        laisse moins de temps pour les visites ; une grossesse à risque en
#        entraîne plus).
#   H4 : âge de la mère -> relation concave (risques accrus aux âges extrêmes).
#   H5 : premier enfant (fbaby) -> - (les premiers-nés sont en moyenne plus légers).
#   H6 : alcool -> - ; mère blanche (mrace) -> + (écarts ethniques bien documentés
#        aux États-Unis) ; mère née à l'étranger -> + (« healthy immigrant effect »).
# Les variables du père (fage, fedu) servent de contrôles supplémentaires (test du
# biais de variable omise).
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 3 — Distribution de chaque variable
# ---------------------------------------------------------------------------
title("SECTION 3 — STATISTIQUES UNIVARIÉES")
quanti = ["bweight", "mage", "medu", "fage", "fedu", "nprenatal", "monthslb", "order"]
desc = df[quanti].describe(percentiles=[.25, .5, .75]).T
desc["skewness"] = df[quanti].skew()
desc["kurtosis_exces"] = df[quanti].kurt()
desc["cv"] = desc["std"] / desc["mean"]
savetab(desc, "03_stats_descriptives_quanti.csv")
print(desc.round(2).to_string())

quali = ["mbsmoke", "smoke_cat", "mmarried", "fbaby", "prenatal_cat", "alcohol", "mrace",
         "mhisp", "foreign", "deadkids", "lbweight", "medu_cat", "mage_cat"]
freq_rows = []
for v in quali:
    vc = df[v].value_counts(dropna=False).sort_index()
    for k, n in vc.items():
        freq_rows.append((v, str(k), int(n), n / len(df)))
freq = pd.DataFrame(freq_rows, columns=["variable", "modalite", "effectif", "frequence"])
savetab(freq, "03_frequences_quali.csv", index=False)
print(freq.to_string(index=False))

jb_stat, jb_p, _, _ = jarque_bera(df.bweight)
ks = stats.kstest(stats.zscore(df.bweight), "norm")
print(f"Jarque-Bera bweight : {jb_stat:.1f} (p={jb_p:.3g}); KS : D={ks.statistic:.4f} p={ks.pvalue:.3g}")
RESULTS["s3"] = {"bw_desc": desc.loc["bweight"].to_dict(), "jb": [float(jb_stat), float(jb_p)],
                 "desc": desc.round(4).to_dict(orient="index")}

# Figures
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].hist(df.bweight, bins=50, color=C_NON, edgecolor="white", density=True)
xs = np.linspace(df.bweight.min(), df.bweight.max(), 300)
ax[0].plot(xs, stats.norm.pdf(xs, df.bweight.mean(), df.bweight.std()), color="#191919", lw=1.5,
           label="Loi normale ajustée")
ax[0].axvline(2500, color=C_SMK, ls="--", lw=1.2, label="Seuil 2 500 g")
ax[0].set(title="Distribution du poids de naissance", xlabel="Poids (g)", ylabel="Densité")
ax[0].legend(frameon=False)
stats.probplot(df.bweight, dist="norm", plot=ax[1])
ax[1].get_lines()[0].set(markersize=2, color=C_NON)
ax[1].get_lines()[1].set(color="#191919")
ax[1].set(title="Q-Q plot (normalité)", xlabel="Quantiles théoriques", ylabel="Quantiles observés")
savefig("03_hist_qq_bweight.png")

fig, axes = plt.subplots(2, 4, figsize=(13, 5.5))
labels_q = {"bweight": "Poids (g)", "mage": "Âge mère", "medu": "Études mère (ans)",
            "fage": "Âge père", "fedu": "Études père (ans)", "nprenatal": "Visites prénatales",
            "monthslb": "Mois depuis dernière naissance", "order": "Rang de naissance"}
for a, v in zip(axes.ravel(), quanti):
    a.hist(df[v].dropna(), bins=30, color=C_NON, edgecolor="white")
    a.set(title=labels_q[v], ylabel="Effectif")
savefig("03_histogrammes_quanti.png")

fig, axes = plt.subplots(1, 4, figsize=(13, 3.6))
for a, v in zip(axes, ["bweight", "mage", "medu", "nprenatal"]):
    a.boxplot(df[v].dropna(), vert=True, widths=.5, patch_artist=True,
              boxprops=dict(facecolor="#cfe2f8", color=C_NON), medianprops=dict(color="#191919"),
              flierprops=dict(markersize=2, markerfacecolor=C_SMK, markeredgecolor=C_SMK))
    a.set(title=labels_q[v], xticks=[])
savefig("03_boxplots_quanti.png")

bin_vars = ["mbsmoke", "mmarried", "fbaby", "prenatal1", "alcohol", "mrace", "mhisp", "foreign", "lbweight"]
lab_bin = {"mbsmoke": "Fumeuse", "mmarried": "Mariée", "fbaby": "1er enfant", "prenatal1": "Visite T1",
           "alcohol": "Alcool", "mrace": "Mère blanche", "mhisp": "Hispanique", "foreign": "Née étranger",
           "lbweight": "Poids < 2500 g"}
shares = df[bin_vars].mean().sort_values()
fig, ax = plt.subplots(figsize=(7, 4))
ax.barh([lab_bin[v] for v in shares.index], shares.values * 100, color=C_NON, height=.6)
for i, s in enumerate(shares.values):
    ax.text(s * 100 + 1, i, f"{s*100:.1f} %", va="center", fontsize=9)
ax.set(title="Fréquence des caractéristiques binaires (%)", xlabel="% des naissances", xlim=(0, 100))
ax.grid(axis="y", visible=False)
savefig("03_barres_binaires.png")

fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
sc = df.smoke_cat.value_counts().reindex(["0 cig/j", "1-5 cig/j", "6-10 cig/j", "11+ cig/j"])
ax[0].bar(sc.index, sc.values, color=[C_NON, C_SMK, C_SMK, C_SMK], width=.6)
ax[0].set(title="Intensité du tabagisme maternel", ylabel="Effectif")
pc = df.prenatal_cat.value_counts().reindex(["Aucune", "T1", "T2", "T3"])
ax[1].bar(pc.index, pc.values, color=C_NON, width=.6)
ax[1].set(title="Trimestre de la 1re visite prénatale", ylabel="Effectif")
savefig("03_barres_tabac_prenatal.png")

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 3 : DISTRIBUTIONS UNIVARIÉES
# Poids de naissance (Y) : moyenne 3 361,7 g, médiane 3 390 g, écart-type 578,8 g,
# min 340 g, Q1 3 033 g, Q3 3 725 g, max 5 500 g. Asymétrie négative (skewness
# = -0,79) et queues épaisses (kurtosis en excès = 2,79) : la queue gauche est
# formée par les prématurés. Jarque-Bera = 1 980,8 (p < 0,001) et Kolmogorov-Smirnov
# (p < 0,001) rejettent la normalité. Ce n'est pas bloquant pour les MCO (la
# normalité de Y n'est pas requise ; avec n > 4 000, l'inférence repose sur les
# propriétés asymptotiques), mais cela justifie les vérifications robustes
# (régression quantile, section 7). 6,0 % des bébés pèsent moins de 2 500 g.
# Variables quantitatives : âge de la mère 26,5 ans en moyenne (écart-type 5,6 ;
# 13-45 ans) ; études de la mère 12,8 ans (12 ans = fin du secondaire américain,
# mode très marqué) ; âge du père 29,1 ans ; études du père 13,0 ans ; visites
# prénatales 10,8 (0-40, distribution leptokurtique) ; rang de naissance 1,89
# (asymétrie forte : 2,35) ; intervalle intergénésique 44,7 mois (médiane 34,
# très asymétrique).
# Variables qualitatives : 18,6 % de fumeuses (4,3 % : 1-5 cig/j ; 7,3 % : 6-10 ;
# 7,0 % : 11+) ; 70,0 % de mères mariées ; 43,8 % de premiers enfants ; 80,1 %
# de 1re visite au 1er trimestre (15,0 % au 2e, 3,3 % au 3e, 1,5 % aucune) ;
# 3,2 % de consommation d'alcool ; 84,1 % de mères blanches ; 3,4 % d'hispaniques ;
# 5,3 % de mères nées à l'étranger.
# Interprétation : l'échantillon est dominé par des mères blanches, mariées et
# suivies tôt ; les groupes hispanique, étranger et alcool sont petits (< 250
# cas), ce qui limitera la précision des estimations les concernant.
# Figures : 03_hist_qq_bweight, 03_histogrammes_quanti, 03_boxplots_quanti,
# 03_barres_binaires, 03_barres_tabac_prenatal.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 4 — Corrélations entre variables explicatives
# ---------------------------------------------------------------------------
title("SECTION 4 — CORRÉLATIONS ENTRE X")
xvars = ["mbsmoke", "mage", "medu", "fage", "fedu", "nprenatal", "order", "mmarried", "fbaby",
         "prenatal1", "alcohol", "mrace", "mhisp", "foreign"]
corr_p = df[xvars].corr(method="pearson")
corr_s = df[xvars].corr(method="spearman")
savetab(corr_p, "04_correlation_pearson.csv")
savetab(corr_s, "04_correlation_spearman.csv")

pairs = []
for i, a in enumerate(xvars):
    for b in xvars[i + 1:]:
        sub = df[[a, b]].dropna()
        r, p = stats.pearsonr(sub[a], sub[b])
        pairs.append((a, b, r, p, len(sub)))
pairs = pd.DataFrame(pairs, columns=["x1", "x2", "r", "p_value", "n"]).sort_values("r", key=abs, ascending=False)
savetab(pairs, "04_paires_correlations.csv", index=False)
print(pairs.head(12).round(4).to_string(index=False))

fig, ax = plt.subplots(figsize=(9, 7.5))
mask = np.triu(np.ones_like(corr_p, dtype=bool), k=1)
sns.heatmap(corr_p, mask=mask, cmap="RdBu_r", vmin=-1, vmax=1, center=0, annot=True, fmt=".2f",
            annot_kws={"size": 7}, linewidths=.5, cbar_kws={"label": "r de Pearson"}, ax=ax)
ax.set_title("Matrice de corrélation des variables explicatives (Pearson)")
savefig("04_heatmap_correlations.png")

vif_vars = ["mbsmoke", "mage", "medu", "fage", "fedu", "nprenatal", "mmarried", "fbaby",
            "prenatal1", "alcohol", "mrace", "mhisp", "foreign"]
Xv = sm.add_constant(df[vif_vars].dropna())
vif = pd.DataFrame({"variable": vif_vars,
                    "VIF": [variance_inflation_factor(Xv.values, i + 1) for i in range(len(vif_vars))]})
savetab(vif, "04_VIF.csv", index=False)
print(vif.round(3).to_string(index=False))
RESULTS["s4"] = {"top_pairs": pairs.head(8).round(4).to_dict(orient="records"),
                 "vif": dict(zip(vif.variable, vif.VIF.round(3)))}

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 4 : CORRÉLATIONS ENTRE VARIABLES EXPLICATIVES
# Oui, plusieurs X sont corrélées (toutes les corrélations citées : p < 0,001) :
#   * âge de la mère / âge du père : r = 0,76 ;
#   * rang de naissance / premier enfant : r = -0,71 (quasi-redondance par
#     construction) ;
#   * études de la mère / études du père : r = 0,66 (homogamie éducative) ;
#   * nombre de visites / 1re visite au 1er trimestre : r = 0,48 ;
#   * âge de la mère / études (0,46) et / mariage (0,45) ; mariage / mère blanche
#     (0,39) ; hispanique / née à l'étranger (0,36).
# Le tabac est corrélé négativement au capital socio-économique : r(tabac, mariée)
# = -0,23, r(tabac, études) = -0,22, et positivement à l'alcool (r = 0,16). C'est
# précisément ce qui crée un risque de biais de variable omise dans une régression
# simple (section 7).
# Multicollinéarité : les facteurs d'inflation de la variance (VIF) sont tous
# inférieurs à 3 (maximum 2,98 pour l'âge de la mère, 2,45 pour l'âge du père),
# loin du seuil d'alerte usuel (5 ou 10) : pas de multicollinéarité gênante. Pour
# éviter la redondance, on n'introduit pas simultanément order et fbaby, et l'âge
# du père n'est ajouté qu'en test de robustesse. Le « condition number » élevé
# signalé par la sortie MCO vient du terme mage² (colinéarité structurelle
# mage/mage², sans conséquence sur l'effet du tabac).
# Figure : 04_heatmap_correlations.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 5 — Lien statistique entre X et Y
# ---------------------------------------------------------------------------
title("SECTION 5 — LIEN X / Y")
g0 = df.loc[df.mbsmoke == 0, "bweight"]
g1 = df.loc[df.mbsmoke == 1, "bweight"]
tt = stats.ttest_ind(g1, g0, equal_var=False)
mw = stats.mannwhitneyu(g1, g0)
diff = g1.mean() - g0.mean()
cohen_d = diff / np.sqrt(((len(g0) - 1) * g0.var() + (len(g1) - 1) * g1.var()) / (len(g0) + len(g1) - 2))
print(f"Poids moyen non-fumeuses {g0.mean():.1f}, fumeuses {g1.mean():.1f}, écart {diff:.1f} g")
print(f"Welch t={tt.statistic:.3f}, p={tt.pvalue:.3g}; Mann-Whitney p={mw.pvalue:.3g}; d de Cohen={cohen_d:.3f}")

groups = [df.loc[df.msmoke == k, "bweight"] for k in range(4)]
anova = stats.f_oneway(*groups)
kw = stats.kruskal(*groups)
means_dose = df.groupby("smoke_cat").bweight.agg(["count", "mean", "median", "std"]).reindex(
    ["0 cig/j", "1-5 cig/j", "6-10 cig/j", "11+ cig/j"])
savetab(means_dose, "05_poids_par_intensite_tabac.csv")
print(means_dose.round(1).to_string())
print(f"ANOVA F={anova.statistic:.2f} p={anova.pvalue:.3g}; Kruskal-Wallis H={kw.statistic:.2f} p={kw.pvalue:.3g}")

ct = pd.crosstab(df.smoker, df.lbweight)
chi2, chi_p, _, _ = stats.chi2_contingency(ct)
lbw_rate = df.groupby("smoker").lbweight.mean()
print(ct, f"\nChi2={chi2:.2f} p={chi_p:.3g}; taux PFN : {lbw_rate.to_dict()}")

rows = []
for v in ["mage", "medu", "fage", "fedu", "nprenatal", "order", "monthslb"]:
    sub = df[[v, "bweight"]].dropna()
    r, p = stats.pearsonr(sub[v], sub.bweight)
    rho, ps = stats.spearmanr(sub[v], sub.bweight)
    rows.append((v, "corrélation", r, p, rho, ps, len(sub)))
for v in ["mmarried", "fbaby", "prenatal1", "alcohol", "mrace", "mhisp", "foreign", "deadkids"]:
    a, b = df.loc[df[v] == 1, "bweight"], df.loc[df[v] == 0, "bweight"]
    t = stats.ttest_ind(a, b, equal_var=False)
    rows.append((v, "écart moyen (1-0)", a.mean() - b.mean(), t.pvalue, np.nan, np.nan, len(df)))
bivar = pd.DataFrame(rows, columns=["variable", "mesure", "valeur", "p_value", "spearman_rho", "spearman_p", "n"])
savetab(bivar, "05_tests_bivaries_Y.csv", index=False)
print(bivar.round(4).to_string(index=False))
RESULTS["s5"] = {"mean0": float(g0.mean()), "mean1": float(g1.mean()), "diff": float(diff),
                 "welch_t": float(tt.statistic), "welch_p": float(tt.pvalue), "cohen_d": float(cohen_d),
                 "anova_F": float(anova.statistic), "kw_H": float(kw.statistic),
                 "dose_means": means_dose["mean"].round(2).to_dict(),
                 "chi2": float(chi2), "chi2_p": float(chi_p), "lbw_rate": lbw_rate.round(4).to_dict(),
                 "bivar": bivar.round(5).to_dict(orient="records")}

fig, ax = plt.subplots(1, 2, figsize=(11, 4))
order_sc = ["0 cig/j", "1-5 cig/j", "6-10 cig/j", "11+ cig/j"]
sns.boxplot(data=df, x="smoke_cat", y="bweight", order=order_sc, palette=[C_NON, C_SMK, C_SMK, C_SMK],
            fliersize=1.5, width=.55, ax=ax[0])
ax[0].plot(range(4), means_dose["mean"].values, "D", color="#191919", ms=6, label="Moyenne")
ax[0].legend(frameon=False)
ax[0].set(title="Poids de naissance selon l'intensité du tabagisme", xlabel="Cigarettes par jour",
          ylabel="Poids (g)")
for s, c, lab in [(0, C_NON, "Non-fumeuse"), (1, C_SMK, "Fumeuse")]:
    sns.kdeplot(df.loc[df.mbsmoke == s, "bweight"], color=c, lw=2, label=lab, ax=ax[1])
ax[1].axvline(2500, color=C_GREY, ls="--", lw=1)
ax[1].set(title="Densité du poids selon le statut tabagique", xlabel="Poids (g)", ylabel="Densité")
ax[1].legend(frameon=False)
savefig("05_bweight_par_tabac.png")

fig, axes = plt.subplots(1, 3, figsize=(13, 3.8))
for a, v in zip(axes, ["mage", "medu", "nprenatal"]):
    sub = df[[v, "bweight"]].dropna()
    a.scatter(sub[v] + np.random.uniform(-.25, .25, len(sub)), sub.bweight, s=3, alpha=.25, color=C_NON)
    lw = sm.nonparametric.lowess(sub.bweight, sub[v], frac=.4)
    a.plot(lw[:, 0], lw[:, 1], color=C_SMK, lw=2, label="LOWESS")
    a.set(title=f"Poids vs {labels_q[v].lower()}", xlabel=labels_q[v], ylabel="Poids (g)")
    a.legend(frameon=False)
savefig("05_nuages_bweight_quanti.png")

bars = bivar[bivar.mesure.str.startswith("écart")].set_index("variable")
fig, ax = plt.subplots(figsize=(7, 3.8))
cols = [C_SMK if v < 0 else C_NON for v in bars.valeur]
ax.barh([lab_bin.get(v, "Enfants décédés") for v in bars.index], bars.valeur, color=cols, height=.6)
ax.axvline(0, color="#191919", lw=.8)
ax.set(title="Écart de poids moyen (g) : modalité 1 - modalité 0", xlabel="Écart (g)")
ax.grid(axis="y", visible=False)
savefig("05_ecarts_binaires.png")

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 5 : LIEN STATISTIQUE ENTRE X ET Y
# Tabac : poids moyen de 3 412,9 g chez les non-fumeuses contre 3 137,7 g chez
# les fumeuses, soit un écart brut de -275,3 g. Test t de Welch : t = -12,97,
# p < 0,001 ; test non paramétrique de Mann-Whitney : p < 0,001. Le d de Cohen
# (-0,48) correspond à un effet « moyen ». Le lien existe donc a priori et il est
# très significatif.
# Dose-réponse : 3 412,9 g (0 cig/j), 3 194,4 g (1-5), 3 135,3 g (6-10),
# 3 105,4 g (11+). ANOVA : F = 55,90, p < 0,001 ; Kruskal-Wallis : H = 188,0,
# p < 0,001. Le poids décroît de façon monotone avec l'intensité (H1 confirmée
# au niveau descriptif).
# Faible poids : 11,0 % chez les fumeuses contre 4,9 % chez les non-fumeuses
# (risque x 2,2) ; khi-deux = 45,07, p < 0,001.
# Autres X (corrélation de Pearson avec Y, toutes p < 0,001 sauf mention) :
# visites prénatales r = 0,23 ; études du père 0,12 ; études de la mère 0,11 ;
# âge de la mère 0,11 ; âge du père 0,08 ; rang de naissance 0,02 (p = 0,12, non
# significatif) ; intervalle intergénésique -0,02 (p = 0,26, n.s.). Les liens
# sont réels mais faibles.
# Écarts de moyennes (modalité 1 - modalité 0) : mère blanche +324 g, mariée
# +228 g, 1re visite au 1er trimestre +146 g (p < 0,001) ; alcool -175 g
# (p < 0,001) ; premier enfant -57 g (p < 0,001) ; hispanique -31 g (p = 0,42)
# et née à l'étranger -43 g (p = 0,25) non significatifs.
# Limite : ces comparaisons sont bivariées ; les fumeuses étant plus souvent non
# mariées et moins diplômées, l'écart brut de -275 g mélange l'effet du tabac et
# celui de ces caractéristiques -> modélisation multivariée (section 6).
# Figures : 05_bweight_par_tabac, 05_nuages_bweight_quanti, 05_ecarts_binaires.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 6 — Régression
# ---------------------------------------------------------------------------
title("SECTION 6 — RÉGRESSIONS MCO")
reg_vars = ["bweight", "mbsmoke", "msmoke", "mage", "medu", "mmarried", "fbaby", "prenatal1",
            "nprenatal", "alcohol", "mrace", "mhisp", "foreign", "fage", "fedu", "lbweight"]
d_m = df.dropna(subset=["bweight", "mbsmoke", "mage", "medu", "mmarried", "fbaby", "prenatal1",
                        "nprenatal", "alcohol", "mrace", "mhisp", "foreign"]).copy()
d_f = d_m.dropna(subset=["fage", "fedu"]).copy()
print(f"Échantillon modèles 1-4 : {len(d_m)} ; modèle 5 (avec père) : {len(d_f)}")

ctrl = "mage + I(mage**2) + medu + mmarried + fbaby + prenatal1 + nprenatal + alcohol + mrace + mhisp + foreign"
formulas = {
    "M1_simple": "bweight ~ mbsmoke",
    "M2_mere_socio": "bweight ~ mbsmoke + mage + I(mage**2) + medu + mmarried",
    "M3_complet": f"bweight ~ mbsmoke + {ctrl}",
    "M4_dose": f"bweight ~ C(msmoke) + {ctrl}",
    "M5_pere": f"bweight ~ mbsmoke + {ctrl} + fage + fedu",
}
models, models_rob = {}, {}
for k, f in formulas.items():
    data = d_f if k == "M5_pere" else d_m
    models[k] = smf.ols(f, data).fit()
    models_rob[k] = smf.ols(f, data).fit(cov_type="HC1")

coef_rows = []
for k, m in models.items():
    mr = models_rob[k]
    for term in m.params.index:
        coef_rows.append((k, term, m.params[term], m.bse[term], m.pvalues[term], mr.bse[term], mr.pvalues[term]))
coefs = pd.DataFrame(coef_rows, columns=["modele", "terme", "coef", "se_ols", "p_ols", "se_HC1", "p_HC1"])
savetab(coefs, "06_coefficients_modeles.csv", index=False)

fit_rows = []
for k, m in models.items():
    fit_rows.append((k, int(m.nobs), m.rsquared, m.rsquared_adj, m.fvalue, m.f_pvalue, m.aic, m.bic,
                     np.sqrt(m.mse_resid)))
fits = pd.DataFrame(fit_rows, columns=["modele", "n", "R2", "R2_ajuste", "F", "p_F", "AIC", "BIC", "RMSE"])
savetab(fits, "06_qualite_ajustement.csv", index=False)
print(fits.round(4).to_string(index=False))
print(models_rob["M3_complet"].summary())

# Test F de la contrainte dose-réponse linéaire / égalité des 3 coefficients
m4 = models["M4_dose"]
f_eq = m4.f_test("C(msmoke)[T.1] = C(msmoke)[T.2], C(msmoke)[T.2] = C(msmoke)[T.3]")
print(f"Test égalité des 3 intensités : F={float(f_eq.fvalue):.3f} p={float(f_eq.pvalue):.4f}")
# Test F joint : contrôles nuls (M1 emboîté dans M3)
f_nest = models["M3_complet"].compare_f_test(models["M1_simple"])
print(f"Test F M3 vs M1 : F={f_nest[0]:.2f} p={f_nest[1]:.3g}")

# Test joint de l'effet de l'âge (mage et mage² simultanément nuls)
f_age = models_rob["M3_complet"].wald_test("mage = 0, I(mage ** 2) = 0", scalar=True, use_f=True)
print(f"Test joint âge (mage, mage²) : F={float(f_age.statistic):.3f} p={float(f_age.pvalue):.4f}")

# Logit complémentaire pour le faible poids
logit = smf.logit(f"lbweight ~ mbsmoke + {ctrl}", d_m).fit(disp=0, cov_type="HC1")
or_tab = pd.DataFrame({"OR": np.exp(logit.params), "IC95_bas": np.exp(logit.conf_int()[0]),
                       "IC95_haut": np.exp(logit.conf_int()[1]), "p": logit.pvalues})
savetab(or_tab, "06_logit_faible_poids_OR.csv")
ame = logit.get_margeff(at="overall").summary_frame()
savetab(ame, "06_logit_effets_marginaux.csv")
print(or_tab.round(4).to_string())
print(f"Effet marginal moyen du tabac sur P(PFN) : {ame.loc['mbsmoke','dy/dx']:.4f}")

RESULTS["s6"] = {
    "fits": fits.round(5).to_dict(orient="records"),
    "coef_smoke": {k: [float(models[k].params.get("mbsmoke", np.nan)),
                       float(models_rob[k].bse.get("mbsmoke", np.nan)),
                       float(models_rob[k].pvalues.get("mbsmoke", np.nan))] for k in models},
    "M3": {t: [float(models_rob["M3_complet"].params[t]), float(models_rob["M3_complet"].bse[t]),
               float(models_rob["M3_complet"].pvalues[t])] for t in models["M3_complet"].params.index},
    "M4_dose": {t: float(m4.params[t]) for t in m4.params.index if "msmoke" in t},
    "F_equal_dose": [float(f_eq.fvalue), float(f_eq.pvalue)],
    "F_age": [float(f_age.statistic), float(f_age.pvalue)], "F_nested_M3_M1": [float(f_nest[0]), float(f_nest[1])],
    "logit_OR_smoke": float(or_tab.loc["mbsmoke", "OR"]),
    "logit_OR_ci": [float(or_tab.loc["mbsmoke", "IC95_bas"]), float(or_tab.loc["mbsmoke", "IC95_haut"])],
    "AME_smoke": float(ame.loc["mbsmoke", "dy/dx"]),
}

# Graphique des coefficients du modèle complet (IC 95 % robustes)
m3r = models_rob["M3_complet"]
lab_terms = {"mbsmoke": "Fumeuse", "mage": "Âge mère", "I(mage ** 2)": "Âge mère²", "medu": "Études mère",
             "mmarried": "Mariée", "fbaby": "1er enfant", "prenatal1": "Visite T1",
             "nprenatal": "Nb visites", "alcohol": "Alcool", "mrace": "Mère blanche", "mhisp": "Hispanique",
             "foreign": "Née étranger"}
terms = [t for t in m3r.params.index if t not in ("Intercept", "mage", "I(mage ** 2)")]
ci = m3r.conf_int().loc[terms]
fig, ax = plt.subplots(figsize=(7.5, 4.5))
y = np.arange(len(terms))
ax.errorbar(m3r.params[terms], y, xerr=[m3r.params[terms] - ci[0], ci[1] - m3r.params[terms]], fmt="o",
            color=C_NON, ecolor=C_NON, capsize=3, ms=6)
ax.axvline(0, color="#191919", lw=.8)
ax.set_yticks(y)
ax.set_yticklabels([lab_terms[t] for t in terms])
ax.set(title="Modèle M3 : coefficients et IC 95 % (erreurs robustes HC1)", xlabel="Effet sur le poids (g)")
savefig("06_coefficients_M3.png")

# Dose-réponse
dose = pd.DataFrame({"cat": ["1-5", "6-10", "11+"],
                     "coef": [m4.params[f"C(msmoke)[T.{k}]"] for k in (1, 2, 3)],
                     "lo": [m4.conf_int().loc[f"C(msmoke)[T.{k}]", 0] for k in (1, 2, 3)],
                     "hi": [m4.conf_int().loc[f"C(msmoke)[T.{k}]", 1] for k in (1, 2, 3)]})
savetab(dose, "06_dose_reponse.csv", index=False)
fig, ax = plt.subplots(figsize=(6, 3.8))
ax.errorbar(dose.cat, dose.coef, yerr=[dose.coef - dose.lo, dose.hi - dose.coef], fmt="o-", color=C_SMK,
            capsize=4, lw=2, ms=7)
ax.axhline(0, color="#191919", lw=.8)
ax.set(title="Effet estimé selon l'intensité (réf. : non-fumeuse)", xlabel="Cigarettes par jour",
       ylabel="Écart de poids ajusté (g)")
savefig("06_dose_reponse.png")

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 6 : RÉGRESSION LINÉAIRE (MCO)
# Modèles (erreurs-types robustes à l'hétéroscédasticité HC1, voir section 7) :
#   M1 bweight ~ tabac                              : b = -274,1 g (se 21,4) ; R² = 0,034
#   M2 + âge, âge², études, mariage                 : b = -219,5 g (se 22,7) ; R² = 0,055
#   M3 + 1er enfant, visites, alcool, origine...    : b = -229,5 g (se 22,6) ; R² = 0,113
#   M5 = M3 + âge et études du père (n = 4 255)     : b = -234,0 g (se 24,2) ; R² = 0,111
# Modèle de référence M3 (n = 4 589) : toutes choses égales par ailleurs, le bébé
# d'une fumeuse pèse en moyenne 229,5 g de moins (IC 95 % : [-273,8 ; -185,2]),
# z = -10,15, p < 0,001 : très significatif, H1 confirmée.
# Autres coefficients de M3 : mère blanche +243,2 g (p < 0,001) ; chaque visite
# prénatale +32,4 g (p < 0,001) ; premier enfant -89,8 g (p < 0,001) ; mariée
# +49,6 g (p = 0,040) ; études +6,8 g par année (p = 0,099, significatif à 10 %
# seulement) ; alcool -22,0 g (p = 0,64), hispanique et née à l'étranger non
# significatifs (groupes trop petits). L'âge n'a pas d'effet propre une fois les
# autres variables contrôlées (test joint âge + âge² : F = 0,047, p = 0,95) :
# l'hypothèse de concavité H4 n'est pas confirmée. La 1re visite au 1er
# trimestre a un coefficient NÉGATIF (-99,5 g, p < 0,001) à nombre de visites
# donné : ce signe contre-intuitif s'explique par la forte corrélation avec
# nprenatal et par la sélection (voir section 7) ; il ne doit pas être interprété
# causalement.
# Qualité d'ajustement : R² = 0,113 et R² ajusté = 0,111 : le modèle explique
# 11 % de la variance du poids, ce qui est habituel pour des données individuelles
# (le poids dépend surtout de la durée de gestation et de facteurs génétiques
# non observés). Le test F global (F = 48,8, p < 0,001) et le test F emboîté M3 vs
# M1 (F = 37,3, p < 0,001) montrent que les contrôles sont conjointement
# significatifs. AIC/BIC sont minimaux pour M3/M4 parmi les modèles estimés sur
# le même échantillon.
# Dose-réponse (M4) : 1-5 cig/j : -131,2 g ; 6-10 : -222,8 g ; 11+ : -299,9 g
# (tous p < 0,001). L'égalité des trois effets est rejetée (F = 5,83, p = 0,003) :
# l'effet augmente avec la consommation, argument fort en faveur d'un lien causal.
# Faible poids (logit) : odds-ratio du tabac = 1,96 (IC 95 % [1,45 ; 2,65],
# p < 0,001) ; effet marginal moyen = +3,5 points de probabilité de faible poids
# (par rapport à un taux de base de 6 %).
# Figures : 06_coefficients_M3, 06_dose_reponse.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 7 — Biais statistiques et diagnostics
# ---------------------------------------------------------------------------
title("SECTION 7 — BIAIS ET DIAGNOSTICS")
m3 = models["M3_complet"]
bp = het_breuschpagan(m3.resid, m3.model.exog)
wh = het_white(m3.resid, m3.model.exog)
reset = linear_reset(m3, power=3, use_f=True)
jb_r = jarque_bera(m3.resid)
print(f"Breusch-Pagan LM={bp[0]:.2f} p={bp[1]:.3g}; White LM={wh[0]:.2f} p={wh[1]:.3g}")
print(f"RESET F={float(reset.fvalue):.3f} p={float(reset.pvalue):.4f}; JB résidus={jb_r[0]:.1f} p={jb_r[1]:.3g}")

infl = m3.get_influence()
cooks = infl.cooks_distance[0]
lev = infl.hat_matrix_diag
stud = infl.resid_studentized_external
n, k_par = int(m3.nobs), len(m3.params)
thr_cook = 4 / n
n_cook = int((cooks > thr_cook).sum())
n_stud = int((np.abs(stud) > 3).sum())
n_lev = int((lev > 2 * k_par / n).sum())
print(f"Cook > 4/n : {n_cook} ; |rés. studentisé| > 3 : {n_stud} ; levier > 2k/n : {n_lev}")

d_noinf = d_m.loc[cooks <= thr_cook]
m3_noinf = smf.ols(formulas["M3_complet"], d_noinf).fit(cov_type="HC1")
rlm = smf.rlm(formulas["M3_complet"], d_m, M=sm.robust.norms.HuberT()).fit()
qr = {q: smf.quantreg(formulas["M3_complet"], d_m).fit(q=q) for q in (0.1, 0.25, 0.5, 0.75, 0.9)}
m3_nonpren = smf.ols(formulas["M3_complet"].replace(" + nprenatal", ""), d_m).fit(cov_type="HC1")

# Estimateurs « effets de traitement » (ajustement par régression et IPW) — robustesse
covs = "mmarried + prenatal1 + fbaby + medu + mage + I(mage**2) + alcohol + mrace + mhisp + foreign"
po = [smf.ols(f"bweight ~ {covs}", d_m[d_m.mbsmoke == s]).fit().predict(d_m).mean() for s in (0, 1)]
ra_ate = po[1] - po[0]
ps_model = smf.logit(f"mbsmoke ~ {covs}", d_m).fit(disp=0)
ps = ps_model.predict(d_m)
w = np.where(d_m.mbsmoke == 1, 1 / ps, 1 / (1 - ps))
ipw_ate = (np.sum(w * d_m.mbsmoke * d_m.bweight) / np.sum(w * d_m.mbsmoke)
           - np.sum(w * (1 - d_m.mbsmoke) * d_m.bweight) / np.sum(w * (1 - d_m.mbsmoke)))
print(f"ATE ajustement par régression : {ra_ate:.2f} g ; ATE IPW : {ipw_ate:.2f} g")

rob = pd.DataFrame([
    ("M1 simple (sans contrôle)", models_rob["M1_simple"].params["mbsmoke"], models_rob["M1_simple"].bse["mbsmoke"], int(models["M1_simple"].nobs)),
    ("M2 socio-démographique", models_rob["M2_mere_socio"].params["mbsmoke"], models_rob["M2_mere_socio"].bse["mbsmoke"], int(models["M2_mere_socio"].nobs)),
    ("M3 complet", m3r.params["mbsmoke"], m3r.bse["mbsmoke"], int(m3.nobs)),
    ("M3 sans nprenatal", m3_nonpren.params["mbsmoke"], m3_nonpren.bse["mbsmoke"], int(m3_nonpren.nobs)),
    ("M5 + caractéristiques du père", models_rob["M5_pere"].params["mbsmoke"], models_rob["M5_pere"].bse["mbsmoke"], int(models["M5_pere"].nobs)),
    ("M3 sans obs. influentes (Cook>4/n)", m3_noinf.params["mbsmoke"], m3_noinf.bse["mbsmoke"], int(m3_noinf.nobs)),
    ("M3 régression robuste (Huber)", rlm.params["mbsmoke"], rlm.bse["mbsmoke"], int(rlm.nobs)),
] + [(f"M3 régression quantile q={q}", qr[q].params["mbsmoke"], qr[q].bse["mbsmoke"], int(qr[q].nobs)) for q in qr]
  + [("ATE ajustement par régression", ra_ate, np.nan, len(d_m)), ("ATE pondération IPW", ipw_ate, np.nan, len(d_m))],
    columns=["specification", "effet_tabac", "se", "n"])
savetab(rob, "07_robustesse_effet_tabac.csv", index=False)
print(rob.round(2).to_string(index=False))

diag = pd.DataFrame([
    ("Breusch-Pagan", bp[0], bp[1]), ("White", wh[0], wh[1]),
    ("RESET (puissances 2-3)", float(reset.fvalue), float(reset.pvalue)),
    ("Jarque-Bera résidus", jb_r[0], jb_r[1]),
], columns=["test", "statistique", "p_value"])
savetab(diag, "07_tests_diagnostics.csv", index=False)

# Biais de variable omise : formule du biais (corrélations tabac / contrôles)
ovb = pd.DataFrame({
    "corr_avec_tabac": d_m[["medu", "mmarried", "prenatal1", "nprenatal", "alcohol", "mage"]].corrwith(d_m.mbsmoke),
    "coef_dans_M3": m3.params[["medu", "mmarried", "prenatal1", "nprenatal", "alcohol", "mage"]],
})
savetab(ovb, "07_biais_variable_omise.csv")
print(ovb.round(4).to_string())

RESULTS["s7"] = {"BP": [float(bp[0]), float(bp[1])], "White": [float(wh[0]), float(wh[1])],
                 "RESET": [float(reset.fvalue), float(reset.pvalue)], "JB_resid": [float(jb_r[0]), float(jb_r[1])],
                 "n_cook": n_cook, "n_stud3": n_stud, "n_lev": n_lev,
                 "robust": rob.round(3).to_dict(orient="records"), "RA_ATE": float(ra_ate), "IPW_ATE": float(ipw_ate)}

fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
ax[0].scatter(m3.fittedvalues, m3.resid, s=3, alpha=.3, color=C_NON)
ax[0].axhline(0, color="#191919", lw=.8)
ax[0].set(title="Résidus vs valeurs ajustées", xlabel="Valeurs ajustées (g)", ylabel="Résidus (g)")
sm.qqplot(m3.resid, line="s", ax=ax[1], markersize=2, color=C_NON)
ax[1].set(title="Q-Q plot des résidus", xlabel="Quantiles théoriques", ylabel="Quantiles des résidus")
ax[2].scatter(lev, stud, s=4, alpha=.4, color=C_NON)
big = cooks > thr_cook
ax[2].scatter(lev[big], stud[big], s=6, color=C_SMK, label=f"Cook > 4/n ({n_cook})")
ax[2].axhline(3, color=C_GREY, ls="--", lw=.8)
ax[2].axhline(-3, color=C_GREY, ls="--", lw=.8)
ax[2].set(title="Levier vs résidus studentisés", xlabel="Levier h_ii", ylabel="Résidu studentisé")
ax[2].legend(frameon=False)
savefig("07_diagnostics_residus.png")

qq = np.array([[q, qr[q].params["mbsmoke"], *qr[q].conf_int().loc["mbsmoke"]] for q in qr])
fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.fill_between(qq[:, 0], qq[:, 2], qq[:, 3], color=C_SMK, alpha=.2, label="IC 95 %")
ax.plot(qq[:, 0], qq[:, 1], "o-", color=C_SMK, lw=2, label="Régression quantile")
ax.axhline(m3.params["mbsmoke"], color=C_NON, ls="--", label="MCO (moyenne)")
ax.set(title="Effet du tabac le long de la distribution du poids", xlabel="Quantile du poids",
       ylabel="Effet du tabac (g)")
ax.legend(frameon=False)
savefig("07_regression_quantile.png")

fig, ax = plt.subplots(figsize=(7.5, 4.8))
rp = rob.iloc[::-1]
ax.errorbar(rp.effet_tabac, range(len(rp)), xerr=1.96 * rp.se.fillna(0), fmt="o", color=C_SMK, capsize=3)
ax.set_yticks(range(len(rp)))
ax.set_yticklabels(rp.specification, fontsize=8)
ax.axvline(0, color="#191919", lw=.8)
ax.set(title="Sensibilité de l'effet du tabac aux spécifications", xlabel="Effet estimé (g) et IC 95 %")
savefig("07_robustesse.png")

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 7 : BIAIS STATISTIQUES ET DIAGNOSTICS
# 1) Biais de variable omise : l'effet passe de -274,1 g (M1) à -219,5 g (M2) dès
#    que l'on contrôle l'âge, les études et le mariage : environ 20 % de l'écart
#    brut reflète le profil socio-économique des fumeuses (corrélées négativement
#    au mariage et aux études, eux-mêmes associés à un poids plus élevé). Ajouter
#    ensuite les autres contrôles (M3 : -229,5 g) et les caractéristiques du père
#    (M5 : -234,0 g) ne modifie presque plus l'estimation : l'effet est stable.
#    Les estimateurs d'effet de traitement donnent la même chose : ajustement par
#    régression ATE = -229,2 g ; pondération par l'inverse du score de propension
#    (IPW) ATE = -235,2 g. Il subsiste un risque de biais dû à des variables non
#    observées (revenu, alimentation, stress, autres drogues, tabagisme passif),
#    probablement dans le sens d'une surestimation de l'effet en valeur absolue.
# 2) Causalité inverse : le poids du bébé ne peut pas causer le tabagisme
#    antérieur, donc pas de causalité inverse pour la variable d'intérêt. En
#    revanche, nprenatal est endogène : une naissance prématurée (donc légère)
#    raccourcit mécaniquement la période de suivi, ce qui explique en partie son
#    coefficient fortement positif. En retirant nprenatal, l'effet du tabac
#    devient -237,5 g : la conclusion ne dépend pas de cette « mauvaise variable de
#    contrôle ». Le tabac déclaré est aussi sujet à une sous-déclaration (erreur de
#    mesure) qui atténue l'effet vers 0.
# 3) Valeurs aberrantes / influentes : 253 observations ont une distance de Cook
#    > 4/n, 55 ont un résidu studentisé |t| > 3 et 523 un levier > 2k/n. Sans les
#    observations influentes : -215,7 g ; régression robuste de Huber : -224,4 g.
#    Les outliers ne pilotent donc pas le résultat.
# 4) Tests de spécification : Breusch-Pagan (LM = 97,3, p < 0,001) et White
#    (LM = 344,7, p < 0,001) rejettent l'homoscédasticité -> nous utilisons des
#    erreurs-types robustes HC1 (les conclusions restent inchangées). Le test RESET
#    (F = 16,7, p < 0,001) indique une forme fonctionnelle imparfaite (relations
#    non linéaires, par exemple avec le nombre de visites). Les résidus ne sont pas
#    normaux (Jarque-Bera = 1 299, p < 0,001 ; asymétrie gauche), sans gravité vu n.
# 5) Hétérogénéité le long de la distribution (régression quantile) : -257,9 g au
#    10e centile, -222,2 g (25e), -215,4 g (médiane), -231,0 g (75e), -265,0 g
#    (90e). L'effet est significatif partout et plus fort dans la queue basse,
#    là où se situent les bébés les plus vulnérables.
# Conclusion : l'effet négatif du tabac (entre -215 et -265 g selon les
# spécifications) est robuste ; la causalité n'est pas démontrée au sens strict
# (données observationnelles), mais la stabilité de l'estimation, la
# dose-réponse et la cohérence avec la littérature médicale la rendent très
# plausible.
# Figures : 07_diagnostics_residus, 07_regression_quantile, 07_robustesse.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 8 — Analyse par groupes
# ---------------------------------------------------------------------------
title("SECTION 8 — ANALYSE PAR GROUPES")
d_m["mage_cat"] = pd.cut(d_m.mage, [0, 19, 34, 99], labels=["<20 ans", "20-34 ans", "35+ ans"])
d_m["edu_grp"] = np.where(d_m.medu > 12, "Études > 12 ans", "Études <= 12 ans")
grp_defs = {
    "Statut marital": ("mmarried", {1: "Mariée", 0: "Non mariée"}, "mmarried"),
    "Origine": ("mrace", {1: "Blanche", 0: "Non blanche"}, "mrace"),
    "Rang": ("fbaby", {1: "Premier enfant", 0: "Enfant de rang 2+"}, "fbaby"),
    "Éducation": ("edu_grp", {"Études <= 12 ans": "Études <= 12 ans", "Études > 12 ans": "Études > 12 ans"}, "C(edu_grp)"),
    "Âge": ("mage_cat", {"<20 ans": "<20 ans", "20-34 ans": "20-34 ans", "35+ ans": "35+ ans"}, "C(mage_cat)"),
}
grp_rows, inter_rows = [], []
for gname, (var, labs, term) in grp_defs.items():
    f_g = formulas["M3_complet"]
    for v in [var] if var in ("mmarried", "mrace", "fbaby") else []:
        f_g = f_g.replace(f" + {v}", "")
    for val, lab in labs.items():
        sub = d_m[d_m[var] == val]
        if var == "mage_cat":
            f_sub = f_g.replace("mage + I(mage**2)", "mage")
        else:
            f_sub = f_g
        m = smf.ols(f_sub, sub).fit(cov_type="HC1")
        lo, hi = m.conf_int().loc["mbsmoke"]
        grp_rows.append((gname, lab, len(sub), sub.mbsmoke.mean(), sub.bweight.mean(), m.params["mbsmoke"],
                         m.bse["mbsmoke"], m.pvalues["mbsmoke"], lo, hi, m.rsquared))
    # Test d'interaction (Chow partiel sur le coefficient du tabac)
    f_int = formulas["M3_complet"] + f" + mbsmoke:{term}"
    if var in ("edu_grp", "mage_cat"):
        f_int += f" + {term}"
    mi = smf.ols(f_int, d_m).fit(cov_type="HC1")
    int_terms = [t for t in mi.params.index if t.startswith("mbsmoke:")]
    wt = mi.wald_test(" , ".join(f"{t} = 0" for t in int_terms), scalar=True, use_f=True)
    inter_rows.append((gname, ", ".join(int_terms), float(wt.statistic), float(wt.pvalue)))
grp = pd.DataFrame(grp_rows, columns=["critere", "groupe", "n", "part_fumeuses", "poids_moyen", "effet_tabac",
                                      "se_HC1", "p_value", "IC95_bas", "IC95_haut", "R2"])
inter = pd.DataFrame(inter_rows, columns=["critere", "termes_interaction", "Wald_F", "p_value"])
savetab(grp, "08_effet_tabac_par_groupe.csv", index=False)
savetab(inter, "08_tests_interaction.csv", index=False)
print(grp.round(3).to_string(index=False))
print(inter.round(4).to_string(index=False))

# Test de Chow complet (tous les coefficients) selon le statut marital
f_chow = formulas["M3_complet"].replace(" + mmarried", "")
rss_p = smf.ols(f_chow, d_m).fit().ssr
fits_g = [smf.ols(f_chow, d_m[d_m.mmarried == s]).fit() for s in (0, 1)]
k_c = len(fits_g[0].params)
rss_u = sum(m.ssr for m in fits_g)
chow_F = ((rss_p - rss_u) / k_c) / (rss_u / (len(d_m) - 2 * k_c))
chow_p = 1 - stats.f.cdf(chow_F, k_c, len(d_m) - 2 * k_c)
print(f"Test de Chow (mariée vs non mariée, tous coefficients) : F={chow_F:.3f} p={chow_p:.4f}")
RESULTS["s8"] = {"groups": grp.round(4).to_dict(orient="records"),
                 "interactions": inter.round(5).to_dict(orient="records"), "chow": [float(chow_F), float(chow_p)]}

fig, ax = plt.subplots(figsize=(7.5, 5))
gp = grp.iloc[::-1].reset_index(drop=True)
ax.errorbar(gp.effet_tabac, range(len(gp)), xerr=[gp.effet_tabac - gp.IC95_bas, gp.IC95_haut - gp.effet_tabac],
            fmt="o", color=C_SMK, capsize=3)
ax.set_yticks(range(len(gp)))
ax.set_yticklabels([f"{c} : {g} (n={n})" for c, g, n in zip(gp.critere, gp.groupe, gp.n)], fontsize=8)
ax.axvline(m3.params["mbsmoke"], color=C_NON, ls="--", label="Échantillon complet")
ax.axvline(0, color="#191919", lw=.8)
ax.set(title="Effet du tabac par sous-groupe (M3, IC 95 % robustes)", xlabel="Effet estimé (g)")
ax.legend(frameon=False, loc="upper left")
savefig("08_effet_par_groupe.png")

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 8 : ANALYSE PAR GROUPES
# Le modèle M3 est ré-estimé séparément par sous-groupe (effet du tabac, IC 95 %
# robustes), puis on teste l'égalité des effets par un terme d'interaction
# tabac x groupe (test de Wald robuste) :
#   * Statut marital : mariées -259,3 g ; non mariées -195,9 g ; interaction
#     p = 0,14 (non significative). Test de Chow sur l'ensemble des coefficients :
#     F = 1,385, p = 0,165 -> pas de différence structurelle.
#   * Origine : mères blanches -257,7 g (p < 0,001) ; non blanches -78,6 g
#     (p = 0,21, non significatif, n = 706) ; interaction p = 0,012 : l'effet est
#     significativement plus fort chez les mères blanches.
#   * Rang : premier enfant -152,0 g ; rang 2 et plus -284,9 g ; interaction
#     p = 0,005 : l'effet est plus fort pour les naissances de rang >= 2
#     (tabagisme plus ancien / cumulé).
#   * Éducation : <= 12 ans -232,0 g ; > 12 ans -214,5 g ; interaction p = 0,92 :
#     pas de différence.
#   * Âge : < 20 ans -127,5 g ; 20-34 ans -241,0 g ; 35 ans et + -392,8 g (IC très
#     large, n = 366) ; test joint p = 0,013 : l'effet s'aggrave avec l'âge de la
#     mère (exposition cumulée plus longue).
# Interprétation : le tabac réduit le poids dans tous les groupes où l'effectif
# est suffisant, mais l'intensité de l'effet varie avec l'âge, le rang de
# naissance et l'origine. Limites : petits sous-groupes (non blanches, 35+ ans)
# -> intervalles larges ; tests multiples (5 comparaisons) -> une différence au
# seuil de 5 % doit être lue avec prudence.
# Figure : 08_effet_par_groupe.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 9 — ACP sur les variables quantitatives
# ---------------------------------------------------------------------------
title("SECTION 9 — ACP")
pca_vars = ["bweight", "mage", "medu", "fage", "fedu", "nprenatal", "order"]
d_pca = df.dropna(subset=pca_vars).copy()
Z = StandardScaler().fit_transform(d_pca[pca_vars])
pca = PCA(random_state=SEED).fit(Z)
eig = pca.explained_variance_ * (len(Z) - 1) / len(Z)  # valeurs propres de la matrice de corrélation
eig_tab = pd.DataFrame({"composante": [f"CP{i+1}" for i in range(len(eig))], "valeur_propre": eig,
                        "pct_variance": eig / eig.sum() * 100, "pct_cumule": np.cumsum(eig) / eig.sum() * 100})
savetab(eig_tab, "09_ACP_valeurs_propres.csv", index=False)
print(f"n ACP = {len(d_pca)}")
print(eig_tab.round(3).to_string(index=False))

loadings = pca.components_.T * np.sqrt(eig)  # corrélations variables-composantes
load_tab = pd.DataFrame(loadings, index=pca_vars, columns=[f"CP{i+1}" for i in range(len(eig))])
cos2 = load_tab ** 2
contrib = cos2.div(eig, axis=1) * 100
# convention de signe : CP1 orientée positivement avec medu (comme FactoMineR peut différer -> on aligne)
for j in range(len(eig)):
    col = f"CP{j+1}"
    ref = load_tab[col].abs().idxmax()
    if load_tab.loc[ref, col] < 0:
        load_tab[col] *= -1
savetab(load_tab, "09_ACP_correlations_variables.csv")
savetab(cos2, "09_ACP_cos2_variables.csv")
savetab(contrib, "09_ACP_contributions_variables.csv")
print(load_tab.iloc[:, :3].round(3).to_string())
print(contrib.iloc[:, :3].round(2).to_string())
kaiser = int((eig > 1).sum())
RESULTS["s9"] = {"n": int(len(d_pca)), "eig": eig.round(4).tolist(), "pct": (eig / eig.sum() * 100).round(3).tolist(),
                 "kaiser": kaiser, "loadings": load_tab.iloc[:, :3].round(4).to_dict(orient="index"),
                 "contrib": contrib.iloc[:, :3].round(3).to_dict(orient="index")}

scores = Z @ pca.components_.T
signs = np.sign(load_tab.values[0] / loadings[0])  # alignement des signes avec load_tab
scores = scores * signs

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
ax[0].bar(eig_tab.composante, eig_tab.valeur_propre, color=C_NON, width=.6)
ax[0].axhline(1, color=C_SMK, ls="--", label="Critère de Kaiser (λ = 1)")
ax[0].set(title="Éboulis des valeurs propres", ylabel="Valeur propre")
ax[0].legend(frameon=False)
ax[1].plot(eig_tab.composante, eig_tab.pct_cumule, "o-", color=C_NON)
ax[1].set(title="Variance expliquée cumulée (%)", ylabel="%", ylim=(0, 105))
savefig("09_ACP_eboulis.png")

lab_pca = {"bweight": "Poids", "mage": "Âge mère", "medu": "Études mère", "fage": "Âge père",
           "fedu": "Études père", "nprenatal": "Visites", "order": "Rang"}
for (i, j), fname in [((0, 1), "09_ACP_cercle_CP1_CP2.png"), ((0, 2), "09_ACP_cercle_CP1_CP3.png")]:
    fig, ax = plt.subplots(figsize=(5.6, 5.6))
    ax.add_patch(plt.Circle((0, 0), 1, fill=False, color=C_GREY))
    for v in pca_vars:
        x, yv = load_tab.loc[v].iloc[i], load_tab.loc[v].iloc[j]
        c = C_SMK if v == "bweight" else C_NON
        ax.arrow(0, 0, x, yv, head_width=.03, color=c, length_includes_head=True)
        ax.text(x * 1.12, yv * 1.12 + (0.04 if v in ("fage", "fedu") else -0.04 if v in ("mage", "medu") else 0),
                lab_pca[v], ha="center", fontsize=9)
    ax.axhline(0, color=C_GREY, lw=.6)
    ax.axvline(0, color=C_GREY, lw=.6)
    ax.set(xlim=(-1.15, 1.15), ylim=(-1.15, 1.15), aspect="equal",
           title=f"Cercle des corrélations (CP{i+1} - CP{j+1})",
           xlabel=f"CP{i+1} ({eig_tab.pct_variance[i]:.1f} %)", ylabel=f"CP{j+1} ({eig_tab.pct_variance[j]:.1f} %)")
    savefig(fname)

fig, ax = plt.subplots(figsize=(6.5, 5))
for s, c, lab in [(0, C_NON, "Non-fumeuse"), (1, C_SMK, "Fumeuse")]:
    msk = d_pca.mbsmoke.values == s
    ax.scatter(scores[msk, 0], scores[msk, 1], s=4, alpha=.35, color=c, label=lab)
    ax.scatter(scores[msk, 0].mean(), scores[msk, 1].mean(), s=120, marker="X", color=c, edgecolor="#191919")
ax.set(title="Individus sur le premier plan factoriel", xlabel=f"CP1 ({eig_tab.pct_variance[0]:.1f} %)",
       ylabel=f"CP2 ({eig_tab.pct_variance[1]:.1f} %)")
ax.legend(frameon=False, markerscale=3)
savefig("09_ACP_individus.png")
RESULTS["s9"]["mean_scores_smoke"] = {str(s): [float(scores[d_pca.mbsmoke.values == s, 0].mean()),
                                               float(scores[d_pca.mbsmoke.values == s, 1].mean())] for s in (0, 1)}

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 9 : ANALYSE EN COMPOSANTES PRINCIPALES (ACP NORMÉE)
# Variables actives : poids, âge et études de la mère, âge et études du père,
# nombre de visites, rang de naissance (n = 4 251 cas complets, variables
# centrées-réduites -> ACP sur la matrice des corrélations).
# Valeurs propres : 2,603 (37,2 %), 1,454 (20,8 %), 1,080 (15,4 %), puis 0,767,
# 0,542, 0,344, 0,210. Critère de Kaiser (valeur propre > 1) : 3 composantes,
# qui résument 73,4 % de l'inertie ; le coude de l'éboulis est après la 3e.
#   * CP1 (37,2 %) : âge de la mère (corrélation 0,84), âge du père (0,78), études
#     de la mère (0,74) et du père (0,73) -> axe de « maturité et capital
#     socio-économique du couple ».
#   * CP2 (20,8 %) : rang de naissance (0,81) opposé au nombre de visites
#     (-0,45) et aux études (-0,38 / -0,36) -> axe « famille nombreuse vs suivi et
#     diplôme ».
#   * CP3 (15,4 %) : poids de naissance (0,78 ; contribution 55,7 %) et visites
#     (0,51) -> axe « santé néonatale / suivi de grossesse ».
# Le poids de naissance est mal représenté sur le premier plan (cos² = 0,06 sur
# CP1 et 0,05 sur CP2) : il est presque indépendant des caractéristiques
# démographiques du couple, ce qui confirme que la variance du poids provient
# d'autres facteurs (tabac, gestation, génétique). Sur le plan des individus,
# les fumeuses ont un score moyen de -0,70 sur CP1 contre +0,14 pour les
# non-fumeuses : elles sont en moyenne plus jeunes et moins diplômées (cohérent
# avec la section 4).
# Limites : l'ACP est descriptive ; elle ne contient pas le tabac (qualitatif)
# et suppose des relations linéaires.
# Figures : 09_ACP_eboulis, 09_ACP_cercle_CP1_CP2, 09_ACP_cercle_CP1_CP3,
# 09_ACP_individus.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 10 — Discussion des résultats
# ---------------------------------------------------------------------------
title("SECTION 10 — SYNTHÈSE")
synth = rob[["specification", "effet_tabac", "se"]].copy()
print(synth.round(1).to_string(index=False))

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 10 : DISCUSSION DES RÉSULTATS
# Principaux enseignements :
#   1. Le tabagisme maternel est associé à une baisse du poids de naissance
#      d'environ 230 g toutes choses égales par ailleurs (M3 : -229,5 g,
#      p < 0,001), soit 0,4 écart-type, et double presque le risque de faible poids
#      (odds-ratio 1,96).
#   2. L'effet est dose-dépendant (-131 g pour 1-5 cig/j jusqu'à -300 g pour 11+).
#   3. Il est robuste : entre -215 et -265 g quelles que soient la spécification,
#      l'exclusion des valeurs influentes, la méthode (Huber, quantiles,
#      ajustement par régression, IPW) ou l'ajout des caractéristiques du père.
#   4. Environ 20 % de l'écart brut (-274 g) est dû au profil socio-économique
#      des fumeuses (biais de variable omise corrigé par les contrôles).
#   5. L'effet est plus marqué pour les mères plus âgées, les naissances de
#      rang >= 2 et les mères blanches.
# Limites : données observationnelles (causalité non démontrée), absence de la
# durée de gestation (canal principal), du revenu, de l'IMC et de la prise de
# poids, tabac auto-déclaré, R² modeste (11 %), forme fonctionnelle imparfaite
# (RESET), données anciennes d'un seul État.
# Recommandations : (i) santé publique : programmes d'aide au sevrage
# tabagique ciblés dès la 1re visite prénatale, en priorité pour les femmes
# jeunes, non mariées et peu diplômées où la prévalence est la plus élevée
# (32,5 % chez les non mariées) ; (ii) toute réduction de la consommation est
# utile (dose-réponse) ; (iii) recherche : utiliser des données récentes
# (CDC Natality), des méthodes quasi-expérimentales (hausses de taxes sur le
# tabac comme instrument, comparaisons entre frères et sœurs) et inclure la
# durée de gestation pour décomposer les canaux.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# SECTION 11 — ACM sur les variables qualitatives
# ---------------------------------------------------------------------------
title("SECTION 11 — ACM")
mca_vars = {"smoke_cat": "Tabac", "mmarried": "Mariée", "mrace": "Blanche", "mhisp": "Hisp",
            "foreign": "Étranger", "alcohol": "Alcool", "fbaby": "1erEnf", "prenatal_cat": "Prénatal",
            "lbweight": "PFN", "medu_cat": "Études", "mage_cat": "Âge"}
d_mca = df[list(mca_vars)].dropna().copy()
for v in ["mmarried", "mrace", "mhisp", "foreign", "alcohol", "fbaby", "lbweight"]:
    d_mca[v] = d_mca[v].map({0: "non", 1: "oui"})
d_mca = d_mca.astype(str)
d_mca = d_mca.rename(columns=mca_vars)  # prince nomme les modalités « variable__modalité »
n_cat = sum(d_mca[c].nunique() for c in d_mca.columns)
Q = d_mca.shape[1]
K = n_cat
mca = prince.MCA(n_components=K - Q, one_hot=True, random_state=SEED, correction=None, engine="sklearn")
mca = mca.fit(d_mca)
eig_mca = np.array(mca.eigenvalues_)
mca_tab = pd.DataFrame({"dimension": [f"Dim{i+1}" for i in range(len(eig_mca))], "valeur_propre": eig_mca,
                        "pct_inertie": eig_mca / eig_mca.sum() * 100,
                        "pct_cumule": np.cumsum(eig_mca) / eig_mca.sum() * 100})
# Correction de Benzécri
bz = np.where(eig_mca > 1 / Q, (Q / (Q - 1) * (eig_mca - 1 / Q)) ** 2, 0)
mca_tab["benzecri_pct"] = bz / bz.sum() * 100
savetab(mca_tab, "11_ACM_valeurs_propres.csv", index=False)
print(f"n ACM = {len(d_mca)} ; Q = {Q} variables ; K = {K} modalités ; inertie totale = {(K-Q)/Q:.4f}")
print(mca_tab.head(8).round(4).to_string(index=False))

col_coord = mca.column_coordinates(d_mca).iloc[:, :3]
col_coord.index = col_coord.index.str.replace("__", "_")
col_coord.columns = ["Dim1", "Dim2", "Dim3"]
col_contrib = mca.column_contributions_.iloc[:, :3] * 100
col_contrib.columns = ["Dim1", "Dim2", "Dim3"]
col_contrib.index = col_contrib.index.str.replace("__", "_")
col_cos2 = mca.column_cosine_similarities(d_mca).iloc[:, :3]
col_cos2.columns = ["Dim1", "Dim2", "Dim3"]
col_cos2.index = col_cos2.index.str.replace("__", "_")
# Convention de signe (identique en R) : la modalité qui contribue le plus à chaque dimension a une coordonnée positive
for dcol in ["Dim1", "Dim2", "Dim3"]:
    anchor = col_contrib[dcol].idxmax()
    if col_coord.loc[anchor, dcol] < 0:
        col_coord[dcol] *= -1
mca_cat = pd.concat([col_coord.add_prefix("coord_"), col_contrib.add_prefix("contrib_"), col_cos2.add_prefix("cos2_")], axis=1)
savetab(mca_cat, "11_ACM_modalites.csv")
print(mca_cat.round(3).sort_values("contrib_Dim1", ascending=False).head(12).to_string())

# Rapport de corrélation (eta²) variables / dimensions
row_coord = mca.row_coordinates(d_mca).iloc[:, :2]
eta2 = {}
for c in d_mca.columns:
    eta2[c] = [float(sm.OLS(row_coord.iloc[:, j].values, pd.get_dummies(d_mca[c], dtype=float).values).fit().rsquared)
               for j in range(2)]
eta2 = pd.DataFrame(eta2, index=["Dim1", "Dim2"]).T
savetab(eta2, "11_ACM_eta2_variables.csv")
print(eta2.round(3).to_string())
RESULTS["s11"] = {"n": int(len(d_mca)), "Q": Q, "K": K, "eig": eig_mca[:6].round(5).tolist(),
                  "pct": (eig_mca / eig_mca.sum() * 100)[:6].round(3).tolist(),
                  "benzecri": mca_tab.benzecri_pct[:4].round(3).tolist(),
                  "top_contrib_dim1": col_contrib.Dim1.sort_values(ascending=False).head(8).round(3).to_dict(),
                  "top_contrib_dim2": col_contrib.Dim2.sort_values(ascending=False).head(8).round(3).to_dict(),
                  "coord": col_coord.round(4).to_dict(orient="index"), "eta2": eta2.round(4).to_dict(orient="index")}

fig, ax = plt.subplots(figsize=(7, 3.6))
ax.bar(mca_tab.dimension[:10], mca_tab.pct_inertie[:10], color=C_NON, width=.6)
ax.set(title="ACM : part d'inertie des 10 premières dimensions", ylabel="% inertie")
savefig("11_ACM_eboulis.png")

fig, ax = plt.subplots(figsize=(9, 7))
var_of = {m: m.split("_")[0] for m in col_coord.index}
pal = dict(zip(d_mca.columns, sns.color_palette("tab20", len(d_mca.columns))))
texts = []
for m, (x, yv) in col_coord[["Dim1", "Dim2"]].iterrows():
    v = var_of[m]
    col = C_SMK if v == "Tabac" else ("#191919" if v == "PFN" else C_NON)
    ax.scatter(x, yv, color=col, s=25 + 3 * col_contrib.loc[m, "Dim1"])
    texts.append(ax.text(x, yv, m, fontsize=7.5, color=col))
adjust_text(texts, ax=ax, arrowprops=dict(arrowstyle="-", color=C_GREY, lw=.5))
ax.axhline(0, color=C_GREY, lw=.6)
ax.axvline(0, color=C_GREY, lw=.6)
ax.set(title="ACM : carte des modalités (Dim1 - Dim2)\norange = tabac, noir = faible poids, bleu = autres",
       xlabel=f"Dim1 ({mca_tab.pct_inertie[0]:.1f} %)", ylabel=f"Dim2 ({mca_tab.pct_inertie[1]:.1f} %)")
savefig("11_ACM_modalites.png")

fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(eta2.Dim1, eta2.Dim2, color=C_NON, s=30)
for v, (x, yv) in eta2.iterrows():
    ax.annotate(v, (x, yv), fontsize=8, xytext=(3, 3), textcoords="offset points")
ax.set(title="ACM : rapport de corrélation η² des variables", xlabel="η² Dim1", ylabel="η² Dim2")
savefig("11_ACM_eta2_variables.png")

top = col_contrib.Dim1.sort_values(ascending=True).tail(12)
fig, ax = plt.subplots(figsize=(6.5, 4.2))
ax.barh(top.index, top.values, color=C_NON, height=.6)
ax.axvline(100 / K, color=C_SMK, ls="--", label=f"Contribution moyenne (100/K = {100/K:.1f} %)")
ax.set(title="ACM : contributions des modalités à Dim1 (%)", xlabel="Contribution (%)")
ax.legend(frameon=False)
ax.grid(axis="y", visible=False)
savefig("11_ACM_contributions_dim1.png")

# ---------------------------------------------------------------------------
# RÉPONSE — SECTION 11 : ANALYSE DES CORRESPONDANCES MULTIPLES (ACM)
# Variables qualitatives actives (Q = 11, K = 29 modalités, n = 4 600) : intensité
# du tabac, mariage, mère blanche, hispanique, née à l'étranger, alcool, premier
# enfant, trimestre de 1re visite, faible poids, classe d'études, classe d'âge.
# Inertie totale = (K - Q) / Q = 1,636. Valeurs propres : Dim1 = 0,225 (13,7 %),
# Dim2 = 0,130 (7,9 %), Dim3 = 0,122 (7,4 %). Les pourcentages bruts sont
# faibles, comme toujours en ACM (codage disjonctif) ; avec la correction de
# Benzécri, Dim1 représente 86,4 % et Dim2 7,2 % de l'inertie « utile ». Six
# dimensions dépassent l'inertie moyenne 1/Q = 0,091.
#   * Dim1 = axe de PRÉCARITÉ SOCIALE. Contributions principales : non mariée
#     (17,2 %), âge < 20 ans (15,4 %), études < 12 ans (15,1 %), non blanche
#     (8,5 %), mariée (7,3 %), 1re visite au 2e trimestre (6,3 %), études 16+
#     (5,1 %). Rapports de corrélation η² : mariage 0,61, études 0,52, âge 0,45,
#     suivi prénatal 0,36, origine 0,25, tabac 0,13. Le côté positif regroupe
#     mères jeunes, non mariées, peu diplômées, suivies tardivement ; le côté
#     négatif mères mariées, diplômées, de 35 ans et plus, suivies au 1er trimestre.
#   * Dim2 = axe MIGRATOIRE / ORIGINE : née à l'étranger (contribution 35,3 %,
#     η² = 0,53) et hispanique (contribution 35,2 %, η² = 0,52).
# Lien avec la question étudiée : les modalités de tabagisme (1-5, 6-10 et 11+
# cig/j) et le faible poids (PFN_oui : 0,88 ; -0,81) se situent du côté
# « précarité » de Dim1 et dans le quadrant négatif de Dim2, très près les uns
# des autres et de la consommation d'alcool, alors que « 0 cig/j » et « poids
# normal » sont près de l'origine (profil moyen). L'ACM confirme donc que tabac,
# faible poids et désavantage social forment un même profil, ce qui illustre
# visuellement le risque de confusion traité en sections 6-7.
# Limites : l'ACM est descriptive (proximités, pas de causalité) ; les modalités
# rares (aucune visite, hispanique, alcool) ont des coordonnées extrêmes et une
# qualité de représentation faible (cos² < 0,1) ; la discrétisation de l'âge et
# des études fait perdre de l'information.
# Figures : 11_ACM_eboulis, 11_ACM_modalites, 11_ACM_eta2_variables,
# 11_ACM_contributions_dim1.
# ---------------------------------------------------------------------------

with open(os.path.join(TAB, "results_python.json"), "w", encoding="utf-8") as fh:
    json.dump(RESULTS, fh, ensure_ascii=False, indent=1, default=float)
print("\nTerminé. Figures :", len(os.listdir(FIG)), "; tableaux :", len(os.listdir(TAB)))
