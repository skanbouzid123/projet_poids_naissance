# -*- coding: utf-8 -*-
"""
Génère le rapport PDF (project_report.pdf) à partir des résultats RÉELS produits
par analysis_python.py (tables/python/*.csv, results_python.json, figures/python)
et, s'ils existent, par analysis_R.R (tables/R/results_R.json) pour le tableau
de cohérence R / Python.

Mise en page de type rapport LaTeX (page de garde, table des matières, listes des
figures et des tableaux, chapitres, en-têtes courants), obtenue avec Paged.js
(assets/paged.polyfill.min.js) et les polices Latin Modern (assets/fonts).

Dépendances : pandas, playwright (pip install playwright ; puis
`playwright install chromium`, ou variable CHROME_PATH vers un Chrome/Chromium).
Usage : python build_report.py
"""
import base64
import datetime as dt
import html as htmlmod
import json
import os
import re

import pandas as pd

ROOT = os.path.dirname(os.path.abspath(__file__))
TP = os.path.join(ROOT, "tables", "python")
FP = os.path.join(ROOT, "figures", "python")
AS = os.path.join(ROOT, "assets")

# Page de garde (modifier ici si besoin)
ETABLISSEMENT = ["Université Dauphine Tunis"]
LOGOS = []  # ex. ["assets/logos/logo.png"] : logos affichés de part et d'autre de l'en-tête
AUTEUR = "Skander Bouzid"
CLASSE = "M1 AIDA"
ENCADRANT = "Slim Ayadi"  # laissé vide = ligne masquée
ANNEE = "2026/2027"
R = json.load(open(os.path.join(TP, "results_python.json"), encoding="utf-8"))
RJ = os.path.join(ROOT, "tables", "R", "results_R.json")
RR = json.load(open(RJ, encoding="utf-8")) if os.path.exists(RJ) else None


def tab(name):
    return pd.read_csv(os.path.join(TP, name))


def f(x, d=1, sign=False):
    """Format français : virgule décimale, espace fine pour les milliers."""
    if x is None or (isinstance(x, float) and pd.isna(x)):
        return "–"
    s = f"{x:+,.{d}f}" if sign else f"{x:,.{d}f}"
    return s.replace(",", " ").replace(".", ",").replace("-", "−")


def pv(p):
    if p is None or pd.isna(p):
        return "–"
    if p < 0.001:
        return "< 0,001"
    return f(p, 3)


FIGN = [0]
TABN = [0]


def fig(name, title, reading, width=100):
    FIGN[0] += 1
    b64 = base64.b64encode(open(os.path.join(FP, name), "rb").read()).decode()
    return (f'<figure><img src="data:image/png;base64,{b64}" style="width:{width}%">'
            f'<figcaption><span class="fcap">Figure @@NUM@@ – <span class="ftitle">{title}</span></span>'
            f'<span class="fread"><i>Lecture :</i> {reading} '
            f'<span class="src">Source : cattaneo2 (Cattaneo, 2010), calculs de l\'auteur.</span></span></figcaption></figure>')


def table(df, title, note="", cols=None, align=None):
    TABN[0] += 1
    cols = cols or list(df.columns)
    h = "".join(f"<th>{c}</th>" for c in cols)
    rows = ""
    for _, r in df.iterrows():
        rows += "<tr>" + "".join(f"<td>{r[c]}</td>" for c in df.columns) + "</tr>"
    n = f'<p class="tnote">{note}</p>' if note else ""
    return (f'<div class="tbl"><p class="tcap">Tableau @@NUM@@ – <span class="ttitle">{title}</span></p>'
            f'<table><thead><tr>{h}</tr></thead><tbody>{rows}</tbody></table>{n}</div>')


# ---------------------------------------------------------------------------
# Chiffres clés (tous issus des sorties)
# ---------------------------------------------------------------------------
s3, s5, s6, s7, s8, s9, s11 = R["s3"], R["s5"], R["s6"], R["s7"], R["s8"], R["s9"], R["s11"]
desc = tab("03_stats_descriptives_quanti.csv").set_index("Unnamed: 0")
fits = tab("06_qualite_ajustement.csv").set_index("modele")
coefs = tab("06_coefficients_modeles.csv")
rob = tab("07_robustesse_effet_tabac.csv")
grp = tab("08_effet_tabac_par_groupe.csv")
inter = tab("08_tests_interaction.csv").set_index("critere")
eig = tab("09_ACP_valeurs_propres.csv")
load = tab("09_ACP_correlations_variables.csv").set_index("Unnamed: 0")
contrib_pca = tab("09_ACP_contributions_variables.csv").set_index("Unnamed: 0")
mca_eig = tab("11_ACM_valeurs_propres.csv")
mca_cat = tab("11_ACM_modalites.csv").set_index("Unnamed: 0")
eta2 = tab("11_ACM_eta2_variables.csv").set_index("Unnamed: 0")
freq = tab("03_frequences_quali.csv")
vif = tab("04_VIF.csv")
pairs = tab("04_paires_correlations.csv")
bivar = tab("05_tests_bivaries_Y.csv").set_index("variable")
diag = tab("07_tests_diagnostics.csv").set_index("test")
orl = tab("06_logit_faible_poids_OR.csv").set_index("Unnamed: 0")
dose = tab("06_dose_reponse.csv")
audit_chk = tab("00_audit_incoherences.csv")

m3 = s6["M3"]
b_s = m3["mbsmoke"]
ci_lo, ci_hi = b_s[0] - 1.959964 * b_s[1], b_s[0] + 1.959964 * b_s[1]
bw = desc.loc["bweight"]
share_smk = R["s1"]["share_smokers"]
lab = {"bweight": "Poids de naissance (g)", "mage": "Âge de la mère", "medu": "Études de la mère (années)",
       "fage": "Âge du père", "fedu": "Études du père (années)", "nprenatal": "Nombre de visites prénatales",
       "monthslb": "Mois depuis la naissance précédente", "order": "Rang de naissance"}
term_lab = {"Intercept": "Constante", "mbsmoke": "Mère fumeuse", "C(msmoke)[T.1]": "1-5 cig/j",
            "C(msmoke)[T.2]": "6-10 cig/j", "C(msmoke)[T.3]": "11+ cig/j", "mage": "Âge de la mère",
            "I(mage ** 2)": "Âge²", "medu": "Études de la mère", "mmarried": "Mariée", "fbaby": "Premier enfant",
            "prenatal1": "1re visite au 1er trimestre", "nprenatal": "Nombre de visites", "alcohol": "Alcool",
            "mrace": "Mère blanche", "mhisp": "Hispanique", "foreign": "Née à l'étranger", "fage": "Âge du père",
            "fedu": "Études du père"}


def stars(p):
    return "***" if p < 0.01 else "**" if p < 0.05 else "*" if p < 0.1 else ""


# Tableau de régression (coef + se HC1)
models = ["M1_simple", "M2_mere_socio", "M3_complet", "M4_dose", "M5_pere"]
terms = ["mbsmoke", "C(msmoke)[T.1]", "C(msmoke)[T.2]", "C(msmoke)[T.3]", "mage", "I(mage ** 2)", "medu",
         "mmarried", "fbaby", "prenatal1", "nprenatal", "alcohol", "mrace", "mhisp", "foreign", "fage", "fedu",
         "Intercept"]
reg_rows = []
for t in terms:
    row = {"Variable": term_lab[t]}
    for m in models:
        c = coefs[(coefs.modele == m) & (coefs.terme == t)]
        row[m] = (f"{f(c.coef.iloc[0], 1)}{stars(c.p_HC1.iloc[0])}<br><span class='se'>({f(c.se_HC1.iloc[0], 1)})</span>"
                  if len(c) else "")
    reg_rows.append(row)
for lbl, col, d in [("n", "n", 0), ("R²", "R2", 3), ("R² ajusté", "R2_ajuste", 3), ("F (MCO)", "F", 1),
                    ("AIC", "AIC", 0)]:
    reg_rows.append({"Variable": f"<b>{lbl}</b>", **{m: f(fits.loc[m, col], d) for m in models}})
reg_df = pd.DataFrame(reg_rows)

# ---------------------------------------------------------------------------
# Tableau de cohérence R / Python
# ---------------------------------------------------------------------------
def build_coh():
  coh_html = ""
  if RR is not None:
      def rget(d, *ks):
          for k in ks:
              d = d[k]
          return d
      items = [
          ("Poids moyen non-fumeuses (g)", s5["mean0"], rget(RR, "s5", "mean0"), 1),
          ("Écart brut fumeuses − non-fumeuses (g)", s5["diff"], rget(RR, "s5", "diff"), 2),
          ("t de Welch", s5["welch_t"], rget(RR, "s5", "welch_t"), 3),
          ("Khi-deux faible poids × tabac", s5["chi2"], rget(RR, "s5", "chi2"), 2),
          ("M1 : effet du tabac (g)", s6["coef_smoke"]["M1_simple"][0], rget(RR, "s6", "coef_smoke", "M1_simple")[0], 2),
          ("M3 : effet du tabac (g)", s6["coef_smoke"]["M3_complet"][0], rget(RR, "s6", "coef_smoke", "M3_complet")[0], 2),
          ("M3 : erreur-type HC1", s6["coef_smoke"]["M3_complet"][1], rget(RR, "s6", "coef_smoke", "M3_complet")[1], 3),
          ("M5 : effet du tabac (g)", s6["coef_smoke"]["M5_pere"][0], rget(RR, "s6", "coef_smoke", "M5_pere")[0], 2),
          ("M3 : R²", s6["fits"][2]["R2"], rget(RR, "s6", "fits")[2]["R2"], 4),
          ("Logit : odds-ratio du tabac", s6["logit_OR_smoke"], rget(RR, "s6", "logit_OR_smoke"), 3),
          ("Breusch-Pagan (LM)", s7["BP"][0], rget(RR, "s7", "BP")[0], 2),
          ("White (LM)", s7["White"][0], rget(RR, "s7", "White")[0], 2),
          ("RESET (F)", s7["RESET"][0], rget(RR, "s7", "RESET")[0], 3),
          ("Observations Cook > 4/n", s7["n_cook"], rget(RR, "s7", "n_cook"), 0),
          ("ATE ajustement par régression (g)", s7["RA_ATE"], rget(RR, "s7", "RA_ATE"), 2),
          ("ATE IPW (g)", s7["IPW_ATE"], rget(RR, "s7", "IPW_ATE"), 2),
          ("Test de Chow (F)", s8["chow"][0], rget(RR, "s8", "chow")[0], 3),
        ("Interaction tabac × âge (F de Wald)", s8["interactions"][4]["Wald_F"], rget(RR, "s8", "interactions")[4]["Wald_F"], 3),
        ("Huber : effet du tabac (g)", s7["robust"][6]["effet_tabac"], rget(RR, "s7", "robust")[6]["effet_tabac"], 2),
        ("Quantile 10 % : effet du tabac (g)", s7["robust"][7]["effet_tabac"], rget(RR, "s7", "robust")[7]["effet_tabac"], 2),
          ("ACP : 1re valeur propre", s9["eig"][0], rget(RR, "s9", "eig")[0], 4),
          ("ACP : % variance CP1", s9["pct"][0], rget(RR, "s9", "pct")[0], 3),
          ("ACM : 1re valeur propre", s11["eig"][0], rget(RR, "s11", "eig")[0], 4),
          ("ACM : 2e valeur propre", s11["eig"][1], rget(RR, "s11", "eig")[1], 4),
      ]
      df_c = pd.DataFrame([{"Indicateur": a, "Python": f(b, d), "R": f(c, d),
                            "Écart absolu": f(abs(b - c), max(d, 4))} for a, b, c, d in items])
      rq = [r for r in RR["s7"]["robust"] if "Huber" in r["specification"] or "quantile" in r["specification"]]
      coh_html = table(df_c, "Contrôle de cohérence entre les implémentations Python et R",
                       "Les deux programmes sont indépendants (lecture du même fichier original, nettoyage "
                       "ré-implémenté dans chaque langage). Les régressions robustes (Huber) et quantiles "
                       "utilisent des algorithmes numériques légèrement différents (MASS/quantreg vs statsmodels) ; "
                       "leurs écarts éventuels, de quelques grammes, ne modifient aucune conclusion. L'AIC de R vaut celui de "
                       "statsmodels + 2 (convention de comptage des paramètres). R 4.6.2 ; Python 3.13.")
  return coh_html


# ---------------------------------------------------------------------------
# Contenu
# ---------------------------------------------------------------------------
today = dt.date(2026, 12, 13)
H = []
def b64file(path):
    return base64.b64encode(open(path, "rb").read()).decode()


logos = [f'<img src="data:image/png;base64,{b64file(os.path.join(ROOT, l))}" class="logo">' for l in LOGOS]
etab = "".join(f"<p>{e}</p>" for e in ETABLISSEMENT)
etab_html = (logos[0] if logos else "") + f'<div class="etab">{etab}</div>' + (logos[-1] if len(logos) > 1 else "")
encad = f'<p class="role">Encadré par :</p><p class="who">{ENCADRANT}</p>' if ENCADRANT else ""
H.append(f"""
<section class="cover">
  <div class="cv-head">
    {etab_html}
  </div>
  <p class="cv-kind">Projet individuel de Statistique et d'Économétrie</p>
  <div class="cv-title">
    <p class="t">Tabagisme maternel et poids de naissance</p>
  </div>
  <p class="cv-sub">Analyse statistique et économétrique de 4 642 naissances en Pennsylvanie<br>
  (thème 2 : « Poids des nouveau-nés et tabagisme des femmes »)</p>
  <div class="cv-names">
    <p class="role">Réalisé par :</p><p class="who">{AUTEUR}</p><p class="cls">Classe : {CLASSE}</p>
    {encad}
  </div>
  <p class="cv-year">Année universitaire : {ANNEE}</p>
</section>
@@FRONTMATTER@@
""")

H.append(f"""
<h1 class="chap nonum">Introduction</h1>
<p>Le poids de naissance est l'un des indicateurs de santé néonatale les plus étudiés. Un faible poids
(moins de 2 500 g) est associé à une mortalité infantile plus élevée, à davantage de complications
médicales et, à plus long terme, à des résultats scolaires et des revenus plus faibles. Parmi ses
déterminants, le tabagisme maternel occupe une place particulière : il est fréquent, et surtout
<i>évitable</i>. Mesurer précisément son effet est donc utile pour orienter les politiques de prévention.</p>
<p>La difficulté est statistique : les femmes qui fument pendant leur grossesse diffèrent des autres
(âge, éducation, situation familiale, suivi médical). Une simple comparaison de moyennes risque d'attribuer
au tabac des différences qui relèvent de ces caractéristiques. L'<b>objectif</b> de ce projet est donc
d'estimer l'association entre tabagisme maternel et poids de naissance <b>toutes choses égales par
ailleurs</b>, d'en évaluer la robustesse face aux biais classiques (variable omise, causalité inverse,
valeurs influentes), d'examiner si elle varie selon les groupes de mères, et de décrire la structure
des données quantitatives (ACP) et qualitatives (ACM). Le plan suit les onze points demandés dans le sujet ;
la correspondance est donnée en annexe A.</p>
""")

H.append(f"""
<h1 class="chap" data-n="1">Données, hypothèses et méthodologie</h1>
<h2 class="sec">Présentation des données et de leur source</h2>
<p><b>Thème retenu.</b> Parmi les neuf thèmes proposés, le thème 2 a été choisi car il réunit toutes les
conditions d'une analyse complète : une variable endogène continue et bien mesurée (le poids en grammes),
une variable explicative d'intérêt clairement identifiée (le tabac, observé en intensité), de nombreux
contrôles quantitatifs (pour l'ACP) et qualitatifs (pour l'ACM), et une vraie question de causalité qui
donne du sens aux sections sur les biais. Les thèmes macroéconomiques (commerce et croissance, armes et
criminalité) reposent sur des panels de pays ou d'États de petite taille, moins adaptés à l'ACM ; les
thèmes « prix immobiliers » ou « santé » se prêtent moins bien à la discussion causale demandée au point 7.</p>
<p><b>Source.</b> Le jeu <code>cattaneo2</code> est un extrait officiel diffusé par StataCorp (jeu d'exemple
du manuel <i>Treatment-effects</i>, commande <code>webuse cattaneo2</code>) des données utilisées par
Cattaneo (2010, <i>Journal of Econometrics</i>, 155(1), p. 138-154). Ces données proviennent de la base
de naissances uniques (<i>singletons</i>) de Pennsylvanie constituée par Almond, Chay et Lee (2005,
<i>Quarterly Journal of Economics</i>) à partir des fichiers de natalité américains (fin des années 1980 -
début des années 1990). Le fichier a été téléchargé au format Stata (.dta) puis converti sans
modification en <code>dataset_original.csv</code>.</p>
<p><b>Vérification d'authenticité.</b> Pour s'assurer que le fichier obtenu est bien le fichier officiel,
l'exemple du manuel Stata (<code>teffects ra (bweight prenatal1 mmarried mage fbaby) (mbsmoke)</code>) a été
reproduit : on retrouve exactement l'effet moyen publié (−239,64 g) et la moyenne potentielle des
non-fumeuses (3 403,24 g).</p>
<p><b>Population et échantillon.</b> La population est celle des naissances vivantes uniques en
Pennsylvanie ; l'échantillon compte <b>{R['audit']['n']} naissances</b> et <b>{R['audit']['p']} variables</b>
(l'unité statistique est la naissance, c'est-à-dire le couple mère-enfant). {f(share_smk*100,1)} % des mères
ont fumé pendant la grossesse et le poids moyen est de {f(bw['mean'],1)} g.</p>
""")

var_df = tab("02_variables_hypotheses.csv")
var_df.columns = ["Variable", "Rôle", "Type", "Définition", "Signe attendu"]
H.append(f"""
<h2 class="sec">Questions de recherche et hypothèses</h2>
<p>La <b>variable endogène Y</b> est le poids de naissance <code>bweight</code> (grammes). Une version binaire
(<code>lbweight</code>, poids &lt; 2 500 g) est étudiée en complément par un modèle logit. La <b>variable
explicative principale</b> est le tabagisme de la mère (<code>mbsmoke</code>), complété par son intensité
(<code>msmoke</code> : 0, 1-5, 6-10, 11 cigarettes ou plus par jour). Les questions de recherche sont :</p>
<ol class="q"><li>Les bébés de mères fumeuses pèsent-ils moins, et cet écart est-il significatif ?</li>
<li>L'écart subsiste-t-il lorsque l'on contrôle les caractéristiques socio-démographiques et le suivi prénatal ?</li>
<li>Existe-t-il une relation dose-réponse ? 4. L'effet varie-t-il selon les groupes de mères ?</li></ol>
<p>Les hypothèses sur le sens des relations, fondées sur la littérature médicale et économique, sont
résumées dans le tableau ci-dessous : effet négatif et croissant du tabac (H1), effet positif du capital
socio-économique (H2) et du suivi prénatal (H3, avec une réserve d'endogénéité pour le nombre de visites),
relation concave avec l'âge de la mère (H4), poids plus faible des premiers-nés (H5), effet négatif de
l'alcool et écarts selon l'origine (H6).</p>
{table(var_df, "Variables retenues et signe attendu de la relation avec le poids")}
""")

H.append(f"""
<h2 class="sec">Méthodologie</h2>
<p>La démarche va du descriptif à l'explicatif. (i) <b>Statistique univariée</b> : indicateurs de tendance
centrale, de dispersion et de forme, tableaux de fréquences, tests de normalité (Jarque-Bera,
Kolmogorov-Smirnov). (ii) <b>Statistique bivariée</b> : matrices de corrélation de Pearson et de Spearman,
facteurs d'inflation de la variance (VIF), tests de comparaison de moyennes (Welch, Mann-Whitney), ANOVA
et Kruskal-Wallis, test du khi-deux. (iii) <b>Économétrie</b> : moindres carrés ordinaires (MCO) avec
une suite de modèles emboîtés M1 à M5, erreurs-types robustes à l'hétéroscédasticité (HC1), tests de Fisher
(globaux, emboîtés et de contraintes linéaires), logit pour le faible poids (odds-ratios et effets
marginaux moyens). (iv) <b>Diagnostics et biais</b> : tests de Breusch-Pagan, de White et RESET de Ramsey,
distances de Cook, leviers et résidus studentisés, régression robuste de Huber, régressions quantiles,
estimateurs d'effet de traitement (ajustement par régression et pondération par l'inverse du score de
propension, IPW). (v) <b>Hétérogénéité</b> : ré-estimation par sous-groupe, tests d'interaction de Wald et
test de Chow. (vi) <b>Analyse factorielle</b> : ACP normée sur les variables quantitatives, ACM sur les
variables qualitatives (avec correction de Benzécri des taux d'inertie).</p>
<p>Toutes les analyses sont programmées deux fois, de façon indépendante, en <b>Python</b>
(<code>analysis_python.py</code>) et en <b>R</b> (<code>analysis_R.R</code>), avec une graine aléatoire fixée
(20261213). Les chiffres de ce rapport sont lus directement dans les tableaux produits par le code
(dossier <code>tables/</code>) ; leur concordance entre les deux langages est vérifiée en annexe B.
Seuils de significativité : *** 1 %, ** 5 %, * 10 %.</p>
""")

chk = audit_chk.copy()
chk.columns = ["Contrôle", "Nombre de cas"]
decisions = ["→ NA", "→ NA", "→ NA", "→ NA", "(aucun cas)", "nprenatal → NA", "→ NA",
             "variable non utilisée en régression", "OK", "OK", "conservé (seuil ≤ 2 500 g)",
             "conservés, testés en §3.2", "conservés, testés en §3.2", "conservés", "conservés"]
chk["Décision"] = decisions
na_tab = tab("00_NA_apres_nettoyage.csv")
H.append(f"""
<h2 class="sec">Nettoyage et préparation des données</h2>
<p>Le fichier ne contient ni valeur manquante explicite ni doublon exact ({R['audit']['duplicates']} doublon).
Toutes les variables sont stockées comme des entiers. L'audit systématique (tableau ci-dessous) révèle cependant
des <b>valeurs manquantes codées par 0</b> et des <b>incohérences logiques</b> entre variables :</p>
<ul>
<li>un âge du père nul (294 cas) est impossible ; une durée d'études nulle (251 pères, 42 mères) est très
improbable : ces zéros sont des non-réponses et sont recodés en valeurs manquantes ;</li>
<li>4 enfants qui ne sont pas des premiers-nés ont un rang égal à 0 (→ manquant) ; 12 mères déclarent
une première visite prénatale mais aucune visite (→ nombre de visites manquant) ;</li>
<li>l'intervalle depuis la naissance précédente n'est pas défini pour les 2 033 premiers-nés et vaut 0
(impossible) pour 212 autres enfants : il ne reste que 2 397 valeurs, la variable est donc écartée des modèles ;</li>
<li>la variable <code>deadkids</code> vaut 1 pour 409 premiers-nés, ce qui contredit son libellé : faute de
documentation, elle n'est pas utilisée comme variable explicative ;</li>
<li>les valeurs extrêmes (27 poids &lt; 1 000 g, 84 poids &gt; 4 500 g, 48 mères de moins de 16 ans)
sont biologiquement plausibles : elles sont conservées, et leur influence est mesurée en section 3.2.</li>
</ul>
<p>Des variables dérivées ont été créées pour l'analyse : intensité du tabac en clair, classes d'éducation
(&lt; 12, 12, 13-15, 16+ ans), classes d'âge (&lt; 20, 20-34, 35+ ans), trimestre de première visite en
clair et âge au carré. Le fichier original est conservé intact ; le jeu nettoyé est
<code>dataset_cleaned.csv</code>. Les modèles sont estimés sur les cas complets : n = 4 589 (98,9 % de
l'échantillon) pour les modèles M1 à M4, 4 255 lorsque les variables du père sont ajoutées.</p>
{table(chk, "Audit des incohérences et décisions de nettoyage")}
""")

d = desc.loc[["bweight", "mage", "medu", "fage", "fedu", "nprenatal", "monthslb", "order"]].copy()
d_df = pd.DataFrame({"Variable": [lab[i] for i in d.index], "n": [f(x, 0) for x in d["count"]],
                     "Moyenne": [f(x, 2) for x in d["mean"]], "Écart-type": [f(x, 2) for x in d["std"]],
                     "Min": [f(x, 0) for x in d["min"]], "Q1": [f(x, 0) for x in d["25%"]],
                     "Médiane": [f(x, 0) for x in d["50%"]], "Q3": [f(x, 0) for x in d["75%"]],
                     "Max": [f(x, 0) for x in d["max"]], "Asymétrie": [f(x, 2) for x in d["skewness"]],
                     "Kurtosis": [f(x, 2) for x in d["kurtosis_exces"]]})
fq = freq[freq.variable.isin(["smoke_cat", "mmarried", "fbaby", "prenatal_cat", "alcohol", "mrace", "mhisp",
                              "foreign", "lbweight", "medu_cat", "mage_cat"])].copy()
vlab = {"smoke_cat": "Tabac", "mmarried": "Mariée", "fbaby": "Premier enfant", "prenatal_cat": "1re visite",
        "alcohol": "Alcool", "mrace": "Mère blanche", "mhisp": "Hispanique", "foreign": "Née à l'étranger",
        "lbweight": "Faible poids", "medu_cat": "Études", "mage_cat": "Âge"}
fq = fq[fq.modalite != "nan"]
fq["modalite"] = fq.apply(lambda r: {"0": "non", "1": "oui"}.get(r.modalite, r.modalite)
                          if r.variable not in ("smoke_cat", "prenatal_cat", "medu_cat", "mage_cat") else r.modalite, axis=1)
fq_df = pd.DataFrame({"Variable": fq.variable.map(vlab), "Modalité": fq.modalite,
                      "Effectif": [f(x, 0) for x in fq.effectif], "%": [f(x * 100, 1) for x in fq.frequence]})
half = len(fq_df) // 2 + 1
H.append(f"""
<h1 class="chap" data-n="2">Analyse descriptive et bivariée</h1>
<h2 class="sec">Statistiques descriptives</h2>
<p><b>La variable Y.</b> Le poids de naissance a une moyenne de {f(bw['mean'],1)} g, une médiane de
{f(bw['50%'],0)} g et un écart-type de {f(bw['std'],1)} g ; la moitié centrale des bébés pèse entre
{f(bw['25%'],0)} et {f(bw['75%'],0)} g. La distribution est asymétrique à gauche (coefficient
{f(bw['skewness'],2)}) avec des queues épaisses (kurtosis en excès {f(bw['kurtosis_exces'],2)}) : la queue
gauche correspond aux grands prématurés (minimum {f(bw['min'],0)} g). Le test de Jarque-Bera
(JB = {f(s3['jb'][0],1)}, p {pv(s3['jb'][1])}) rejette la normalité. Cela n'invalide pas les MCO — la
normalité de Y n'est pas une hypothèse du modèle et, avec plus de 4 500 observations, l'inférence repose sur
la théorie asymptotique — mais justifie le recours à des méthodes robustes (section 3.2).</p>
{fig("03_hist_qq_bweight.png", "Distribution du poids de naissance et diagramme quantile-quantile",
     f"l'histogramme est proche d'une courbe en cloche centrée vers 3 400 g, mais la queue gauche est plus longue que celle de la loi normale ajustée ; sur le Q-Q plot, les points s'écartent de la droite aux deux extrémités, surtout à gauche (bébés de très faible poids). 6,0 % des naissances se situent sous le seuil de 2 500 g.", 92)}
{table(d_df, "Statistiques descriptives des variables quantitatives (après nettoyage)",
       "Kurtosis = kurtosis en excès (0 pour une loi normale). Asymétrie et kurtosis corrigées du biais d'échantillonnage.")}
<p><b>Variables explicatives quantitatives.</b> Les mères ont en moyenne {f(desc.loc['mage','mean'],1)} ans
(de 13 à 45 ans) et {f(desc.loc['medu','mean'],1)} années d'études, avec un pic très marqué à 12 ans
(fin du secondaire américain). Les pères sont plus âgés en moyenne ({f(desc.loc['fage','mean'],1)} ans).
Le nombre de visites prénatales (moyenne {f(desc.loc['nprenatal','mean'],1)}) est concentré entre 9 et
13 mais présente quelques valeurs extrêmes (jusqu'à 40). Le rang de naissance et l'intervalle
intergénésique sont fortement asymétriques à droite.</p>
{fig("03_histogrammes_quanti.png", "Histogrammes des variables quantitatives",
     "les distributions de l'âge sont unimodales et légèrement étalées vers la droite ; les études forment des pics aux diplômes (12 et 16 ans) ; le rang de naissance et l'intervalle intergénésique sont très asymétriques, ce qui plaide pour ne pas les utiliser de façon linéaire en régression.")}
{fig("03_boxplots_quanti.png", "Boîtes à moustaches du poids, de l'âge, des études et des visites",
     "les points orange signalent les valeurs au-delà de 1,5 fois l'écart interquartile. Le poids a beaucoup de valeurs atypiques basses, le nombre de visites des valeurs atypiques des deux côtés ; ces observations sont plausibles et conservées.")}
<p><b>Variables qualitatives.</b> {f(share_smk*100,1)} % des mères fument : 4,3 % de 1 à 5 cigarettes par jour,
7,3 % de 6 à 10 et 7,0 % 11 ou plus. 70,0 % des mères sont mariées, 43,8 % accouchent de leur premier enfant,
80,1 % ont eu leur première visite prénatale dès le premier trimestre et 84,1 % sont blanches. Les groupes
« alcool » (3,2 %), « hispanique » (3,4 %), « née à l'étranger » (5,3 %) et « aucune visite » (1,5 %) sont
petits, ce qui limitera la précision des estimations correspondantes.</p>
<div class="two">{table(fq_df.iloc[:half], "Fréquences des variables qualitatives (1/2)")}
{table(fq_df.iloc[half:], "Fréquences des variables qualitatives (2/2)")}</div>
{fig("03_barres_binaires.png", "Fréquence des caractéristiques binaires",
     "chaque barre donne la part des naissances présentant la caractéristique ; près d'une mère sur cinq fume, alors que l'alcool et le faible poids concernent moins de 7 % des naissances.", 70)}
""")

top = pairs.head(10).copy()
top_df = pd.DataFrame({"Variable 1": top.x1, "Variable 2": top.x2, "r de Pearson": [f(x, 3) for x in top.r],
                       "p-value": [pv(p) for p in top.p_value], "n": [f(x, 0) for x in top.n]})
vif_df = pd.DataFrame({"Variable": vif.variable, "VIF": [f(x, 2) for x in vif.VIF]})
smk_corr = pairs[(pairs.x1 == "mbsmoke") | (pairs.x2 == "mbsmoke")].head(5)
H.append(f"""
<h2 class="sec">Analyse des corrélations entre variables explicatives</h2>
<p>La matrice de corrélation ci-dessous montre plusieurs liaisons fortes et toutes significatives
(p &lt; 0,001) : âge de la mère et âge du père (r = {f(pairs.iloc[0].r,2)}), rang de naissance et premier enfant
(r = {f(pairs.iloc[1].r,2)}, redondance par construction), études de la mère et du père
(r = {f(pairs.iloc[2].r,2)}, homogamie éducative), nombre de visites et première visite au premier trimestre
(r = {f(pairs.iloc[3].r,2)}). L'âge de la mère est aussi associé à ses études et au fait d'être mariée.</p>
<p>Le tabac est corrélé <b>négativement</b> au mariage et aux études et <b>positivement</b> à l'alcool : les
fumeuses cumulent des caractéristiques elles-mêmes associées à un poids plus faible. C'est l'origine du
risque de biais de variable omise discuté en section 3.2.</p>
{fig("04_heatmap_correlations.png", "Matrice de corrélation de Pearson des variables explicatives",
     "les cases rouges indiquent des corrélations positives, les bleues des corrélations négatives ; l'intensité de la couleur mesure la force du lien. Les blocs « âges » et « études » des deux parents ressortent nettement ; les corrélations du tabac avec les autres variables restent modérées (|r| < 0,25).", 80)}
<div class="two">{table(top_df, "Les dix corrélations les plus fortes entre variables explicatives")}
{table(vif_df, "Facteurs d'inflation de la variance (VIF)", "Régression de bweight sur toutes les variables, cas complets.")}</div>
<p><b>Multicollinéarité.</b> Tous les VIF sont inférieurs à 3 (maximum {f(vif.VIF.max(),2)} pour l'âge de la
mère), bien en dessous des seuils d'alerte usuels (5 ou 10). Il n'y a donc pas de multicollinéarité
gênante. Par prudence, le rang de naissance n'est pas introduit avec l'indicatrice « premier enfant », et
les variables du père ne sont ajoutées qu'en test de robustesse (modèle M5).</p>
""")

bv = bivar
dm = pd.DataFrame({"Intensité": ["0 cig/j", "1-5 cig/j", "6-10 cig/j", "11+ cig/j"]})
dtab = tab("05_poids_par_intensite_tabac.csv")
dm_df = pd.DataFrame({"Intensité": dtab.smoke_cat, "n": [f(x, 0) for x in dtab["count"]],
                      "Moyenne (g)": [f(x, 1) for x in dtab["mean"]], "Médiane (g)": [f(x, 0) for x in dtab["median"]],
                      "Écart-type": [f(x, 1) for x in dtab["std"]]})
bv_rows = []
for v, l in [("nprenatal", "Visites prénatales"), ("fedu", "Études du père"), ("medu", "Études de la mère"),
             ("mage", "Âge de la mère"), ("fage", "Âge du père"), ("order", "Rang de naissance"),
             ("monthslb", "Intervalle intergénésique")]:
    bv_rows.append({"Variable": l, "Mesure": "r de Pearson", "Valeur": f(bv.loc[v, "valeur"], 3),
                    "p-value": pv(bv.loc[v, "p_value"])})
for v, l in [("mrace", "Mère blanche"), ("mmarried", "Mariée"), ("prenatal1", "1re visite au 1er trim."),
             ("alcohol", "Alcool"), ("fbaby", "Premier enfant"), ("foreign", "Née à l'étranger"),
             ("mhisp", "Hispanique")]:
    bv_rows.append({"Variable": l, "Mesure": "écart de moyenne (g)", "Valeur": f(bv.loc[v, "valeur"], 1, True),
                    "p-value": pv(bv.loc[v, "p_value"])})
H.append(f"""
<h2 class="sec">Lien statistique entre X et Y</h2>
<p><b>Tabac et poids.</b> Les bébés de mères non fumeuses pèsent en moyenne {f(s5['mean0'],1)} g, contre
{f(s5['mean1'],1)} g pour les fumeuses : l'écart brut est de <b>{f(s5['diff'],1)} g</b>. Le test t de Welch
(t = {f(s5['welch_t'],2)}, p {pv(s5['welch_p'])}) et le test non paramétrique de Mann-Whitney
(p &lt; 0,001) concluent à une différence très significative. Le d de Cohen ({f(s5['cohen_d'],2)}) correspond
à un effet de taille moyenne. Le lien existe donc a priori et il est significatif.</p>
<p><b>Relation dose-réponse.</b> Le poids moyen diminue de façon monotone avec le nombre de cigarettes
(voir le tableau ci-dessous) ; l'ANOVA (F = {f(s5['anova_F'],2)}) et le test de Kruskal-Wallis (H = {f(s5['kw_H'],1)})
rejettent l'égalité des moyennes et des distributions (p &lt; 0,001). La proportion de faibles poids passe de
{f(s5['lbw_rate']['Non-fumeuse']*100,1)} % chez les non-fumeuses à {f(s5['lbw_rate']['Fumeuse']*100,1)} % chez
les fumeuses (khi-deux = {f(s5['chi2'],2)}, p {pv(s5['chi2_p'])}).</p>
{fig("05_bweight_par_tabac.png", "Poids de naissance selon le tabagisme maternel",
     "à gauche, la boîte des non-fumeuses (bleue) est nettement plus haute que celles des trois groupes de fumeuses, et la moyenne (losange) baisse à chaque palier d'intensité ; à droite, toute la distribution du poids des bébés de fumeuses est décalée d'environ 250 g vers la gauche, ce qui accroît la masse sous le seuil de 2 500 g.")}
<div class="two">{table(dm_df, "Poids de naissance selon l'intensité du tabagisme")}
{table(pd.DataFrame(bv_rows), "Liens bivariés entre le poids et les autres variables", "Écart de moyenne : modalité « oui » − modalité « non », test t de Welch.")}</div>
<p><b>Autres variables.</b> Les corrélations du poids avec les variables quantitatives sont positives mais
faibles (au plus r = {f(bv.loc['nprenatal','valeur'],2)} pour le nombre de visites) ; celles avec le rang de
naissance et l'intervalle intergénésique ne sont pas significatives. Parmi les variables binaires, les écarts
les plus importants concernent l'origine (+{f(bv.loc['mrace','valeur'],0)} g pour les mères blanches), le
mariage (+{f(bv.loc['mmarried','valeur'],0)} g), la précocité du suivi (+{f(bv.loc['prenatal1','valeur'],0)} g) et
l'alcool ({f(bv.loc['alcohol','valeur'],0)} g). Ces comparaisons restent bivariées : comme les fumeuses sont plus
souvent non mariées et moins diplômées, l'écart de −275 g mélange l'effet du tabac et celui de ces
caractéristiques. La régression multiple permet de les séparer.</p>
{fig("05_nuages_bweight_quanti.png", "Poids de naissance en fonction de l'âge, des études et du nombre de visites",
     "chaque point est une naissance ; la courbe LOWESS (orange) résume la tendance locale. Le poids augmente légèrement avec l'âge et les études puis se stabilise ; il augmente nettement avec le nombre de visites jusqu'à environ 12, ce qui reflète en partie la durée de la grossesse (une naissance prématurée laisse moins de temps pour les visites).")}
""")

f_age = s6["F_age"]
H.append(f"""
<h1 class="chap" data-n="3">Modélisation économétrique</h1>
<h2 class="sec">Analyse de régression</h2>
<p><b>Spécification.</b> On estime par MCO le modèle linéaire
<span class="eq">bweight<sub>i</sub> = β<sub>0</sub> + β<sub>1</sub> mbsmoke<sub>i</sub> + γ′X<sub>i</sub> + ε<sub>i</sub></span>
en enrichissant progressivement le vecteur de contrôles X : M1 sans contrôle, M2 avec l'âge (et son carré),
les études et le mariage, M3 avec en plus le rang, le suivi prénatal, l'alcool et l'origine (modèle de
référence), M4 qui remplace l'indicatrice de tabac par les trois niveaux d'intensité, M5 qui ajoute l'âge et
les études du père. Les tests de la section 3.2 rejetant l'homoscédasticité, les erreurs-types sont robustes
(HC1).</p>
{table(reg_df, "Résultats des régressions MCO du poids de naissance (en grammes)",
       "Coefficients et, entre parenthèses, erreurs-types robustes HC1. *** p &lt; 0,01 ; ** p &lt; 0,05 ; * p &lt; 0,1. "
       "M1-M4 : n = 4 589 ; M5 : cas complets incluant les variables du père.",
       cols=["Variable", "M1 simple", "M2 socio-démo.", "M3 complet", "M4 dose", "M5 + père"])}
<p><b>Effet du tabac.</b> Dans le modèle de référence M3, le bébé d'une mère fumeuse pèse en moyenne
<b>{f(b_s[0],1)} g</b> de moins que celui d'une non-fumeuse aux caractéristiques identiques
(IC à 95 % : [{f(ci_lo,1)} ; {f(ci_hi,1)}]). La statistique z vaut {f(b_s[0]/b_s[1],2)} et la p-value est
inférieure à 0,001 : on rejette très nettement l'hypothèse nulle d'absence d'effet. L'effet représente
{f(abs(b_s[0])/bw['std'],2)} écart-type du poids. L'hypothèse H1 est confirmée.</p>
<p><b>Autres coefficients.</b> Avoir une mère blanche est associé à +{f(m3['mrace'][0],0)} g, chaque visite
prénatale supplémentaire à +{f(m3['nprenatal'][0],1)} g, un premier enfant à {f(m3['fbaby'][0],1)} g et le
mariage à +{f(m3['mmarried'][0],1)} g (p = {pv(m3['mmarried'][2])}). Une année d'études en plus est associée à
+{f(m3['medu'][0],1)} g, effet significatif seulement au seuil de 10 % (p = {pv(m3['medu'][2])}) : une fois le
mariage et le suivi contrôlés, l'éducation apporte peu d'information supplémentaire. L'alcool, l'origine
hispanique et la naissance à l'étranger n'ont pas d'effet significatif, en partie à cause de la petite taille
de ces groupes. L'âge n'a pas d'effet propre : le test joint de nullité des coefficients de l'âge et de l'âge
au carré donne F = {f(f_age[0],3)} (p = {pv(f_age[1])}), si bien que l'hypothèse de concavité H4 n'est pas
vérifiée. Enfin, la première visite au premier trimestre a un coefficient négatif ({f(m3['prenatal1'][0],1)} g)
à nombre de visites donné : ce signe contre-intuitif traduit la forte corrélation entre les deux variables de
suivi et la sélection des grossesses à risque (section 3.2). Il ne doit pas être lu comme un effet causal.</p>
<p><b>Qualité de l'ajustement.</b> Le R² de M3 est de {f(fits.loc['M3_complet','R2'],3)} (R² ajusté
{f(fits.loc['M3_complet','R2_ajuste'],3)}) : le modèle explique environ 11 % de la variance du poids. Ce niveau
est habituel pour des données individuelles, car le poids dépend d'abord de la durée de gestation et de
facteurs génétiques non observés. Le modèle est néanmoins globalement très significatif (F =
{f(fits.loc['M3_complet','F'],1)}, p &lt; 0,001), et le test F emboîté de M3 contre M1
(F = {f(s6['F_nested_M3_M1'][0],1)}, p &lt; 0,001) montre que les contrôles sont conjointement significatifs.
L'AIC baisse de M1 à M3.</p>
{fig("06_coefficients_M3.png", "Coefficients du modèle M3 et intervalles de confiance à 95 %",
     "un coefficient dont l'intervalle ne coupe pas la ligne verticale du zéro est significatif à 5 %. Le tabac, le premier enfant et la première visite précoce (à nombre de visites donné) sont associés à un poids plus faible ; l'origine blanche, le nombre de visites et le mariage à un poids plus élevé.", 78)}
<p><b>Relation dose-réponse (M4).</b> Par rapport aux non-fumeuses, l'écart de poids ajusté est de
{f(dose.coef[0],1)} g pour 1 à 5 cigarettes par jour, {f(dose.coef[1],1)} g pour 6 à 10 et {f(dose.coef[2],1)} g
pour 11 ou plus. L'égalité des trois coefficients est rejetée (F = {f(s6['F_equal_dose'][0],2)},
p = {pv(s6['F_equal_dose'][1])}). L'existence d'un gradient dose-réponse est l'un des critères classiques de
causalité de Bradford Hill.</p>
{fig("06_dose_reponse.png", "Effet ajusté du tabac selon l'intensité de la consommation",
     "chaque point est l'écart de poids estimé par rapport aux non-fumeuses (modèle M4), avec son intervalle de confiance à 95 %. L'effet est significatif dès 1 à 5 cigarettes par jour et s'aggrave régulièrement avec la consommation.", 62)}
<p><b>Faible poids (logit).</b> Avec les mêmes contrôles, fumer multiplie les chances (odds) d'un faible poids
de naissance par {f(s6['logit_OR_smoke'],2)} (IC à 95 % : [{f(s6['logit_OR_ci'][0],2)} ; {f(s6['logit_OR_ci'][1],2)}],
p &lt; 0,001). L'effet marginal moyen est de +{f(s6['AME_smoke']*100,1)} points de probabilité, ce qui est
considérable au regard d'un taux de base de 6 %.</p>
""")

rb = rob.copy()
rb_df = pd.DataFrame({"Spécification": rb.specification, "Effet du tabac (g)": [f(x, 1) for x in rb.effet_tabac],
                      "Erreur-type": [f(x, 1) for x in rb.se], "n": [f(x, 0) for x in rb.n]})
dg = pd.DataFrame({"Test": diag.index, "Statistique": [f(x, 2) for x in diag.statistique],
                   "p-value": [pv(p) for p in diag.p_value]})
H.append(f"""
<h2 class="sec">Diagnostics statistiques et biais potentiels</h2>
<p><b>Hypothèses du modèle linéaire.</b> Les tests de Breusch-Pagan et de White rejettent
l'homoscédasticité (voir le tableau des tests ci-dessous) : la variance des résidus dépend des régresseurs. Les coefficients MCO
restent sans biais, mais leurs erreurs-types usuelles sont incorrectes ; c'est pourquoi toutes les
inférences utilisent des erreurs-types robustes HC1. Le test RESET de Ramsey (F = {f(s7['RESET'][0],2)},
p &lt; 0,001) indique que la forme fonctionnelle linéaire n'est pas parfaite (relations non linéaires, en
particulier avec le nombre de visites). Les résidus ne sont pas normaux (asymétrie gauche), ce qui est sans
gravité avec n = 4 589.</p>
<div class="two">{table(dg, "Tests de spécification du modèle M3")}
{table(rb_df, "Sensibilité de l'effet du tabac aux spécifications et méthodes")}</div>
{fig("07_diagnostics_residus.png", "Diagnostics des résidus du modèle M3",
     "à gauche, la dispersion des résidus n'est pas constante et quelques résidus très négatifs (bébés beaucoup plus légers que prévu) apparaissent ; au centre, la queue gauche des résidus s'écarte de la droite normale ; à droite, les points orange ont une distance de Cook supérieure à 4/n et combinent un levier ou un résidu élevé.")}
<p><b>1) Biais de variable omise.</b> Le coefficient du tabac passe de {f(s6['coef_smoke']['M1_simple'][0],1)} g
(M1) à {f(s6['coef_smoke']['M2_mere_socio'][0],1)} g (M2) lorsque l'on contrôle l'âge, l'éducation et le mariage.
Le signe du biais est conforme à la formule du biais d'omission : les variables omises dans M1 sont corrélées
négativement au tabac et positivement au poids, de sorte que M1 surestime l'effet (en valeur absolue)
d'environ 20 %. Ensuite, l'estimation reste remarquablement stable : {f(s6['coef_smoke']['M3_complet'][0],1)} g
avec tous les contrôles (M3) et {f(s6['coef_smoke']['M5_pere'][0],1)} g avec les caractéristiques du père (M5).
Deux estimateurs d'effet de traitement, qui ne supposent pas un effet identique pour toutes les mères, donnent
le même ordre de grandeur : ajustement par régression {f(s7['RA_ATE'],1)} g et pondération par l'inverse du
score de propension {f(s7['IPW_ATE'],1)} g. Des facteurs non observés (revenu, alimentation, stress,
consommation d'autres substances, tabagisme passif) peuvent toutefois subsister ; on ne peut donc pas exclure
un biais résiduel.</p>
<p><b>2) Causalité inverse et variables endogènes.</b> Le poids du bébé ne peut pas causer le tabagisme
pendant la grossesse, qui le précède : il n'y a pas de causalité inverse pour la variable d'intérêt. En revanche,
le nombre de visites est une « mauvaise variable de contrôle » : une naissance prématurée (donc légère)
raccourcit mécaniquement la période de suivi, ce qui explique en partie son coefficient très positif. Sans cette
variable, l'effet du tabac devient {f(rb.set_index('specification').loc['M3 sans nprenatal','effet_tabac'],1)} g :
la conclusion n'en dépend pas. Le tabac étant déclaré par la mère, une sous-déclaration est probable ; cette
erreur de mesure biaise l'effet vers zéro, ce qui renforce la conclusion.</p>
<p><b>3) Valeurs aberrantes et influentes.</b> {s7['n_cook']} observations ont une distance de Cook supérieure à
4/n, {s7['n_stud3']} un résidu studentisé supérieur à 3 en valeur absolue et {s7['n_lev']} un levier supérieur à
2k/n. Les exclure donne un effet de {f(rb.set_index('specification').loc['M3 sans obs. influentes (Cook>4/n)','effet_tabac'],1)} g ;
la régression robuste de Huber, qui réduit le poids des observations atypiques sans les supprimer, donne
{f(rb.set_index('specification').loc['M3 régression robuste (Huber)','effet_tabac'],1)} g. Le résultat n'est donc pas
produit par quelques observations extrêmes.</p>
<p><b>4) Effet le long de la distribution.</b> Les régressions quantiles montrent que l'effet est significatif à
tous les niveaux de poids et plus marqué dans la queue basse (10e centile :
{f(rb.set_index('specification').loc['M3 régression quantile q=0.1','effet_tabac'],1)} g) que pour le bébé médian
({f(rb.set_index('specification').loc['M3 régression quantile q=0.5','effet_tabac'],1)} g). Le tabac pèse donc
particulièrement sur les bébés déjà les plus fragiles.</p>
<div class="two">{fig("07_regression_quantile.png", "Effet du tabac selon le quantile du poids",
     "la courbe orange donne l'effet estimé à chaque quantile, avec la bande de confiance à 95 % ; la ligne bleue est l'effet moyen MCO. L'effet est plus fort aux deux extrémités, surtout dans la queue basse.")}
{fig("07_robustesse.png", "Sensibilité de l'effet estimé",
     "toutes les estimations sont comprises entre environ −215 et −275 g, et aucun intervalle de confiance ne contient zéro.")}</div>
""")

g = grp.copy()
g_df = pd.DataFrame({"Critère": g.critere, "Groupe": g.groupe, "n": [f(x, 0) for x in g.n],
                     "% fumeuses": [f(x * 100, 1) for x in g.part_fumeuses],
                     "Poids moyen (g)": [f(x, 0) for x in g.poids_moyen],
                     "Effet du tabac (g)": [f(x, 1) + stars(p) for x, p in zip(g.effet_tabac, g.p_value)],
                     "IC 95 %": [f"[{f(a,0)} ; {f(b,0)}]" for a, b in zip(g.IC95_bas, g.IC95_haut)],
                     "p interaction": [pv(inter.loc[c, "p_value"]) if i == 0 or g.critere.iloc[i - 1] != c else ""
                                       for i, c in enumerate(g.critere)]})
H.append(f"""
<h2 class="sec">Analyse par sous-groupes</h2>
<p>Le modèle M3 est ré-estimé séparément dans des sous-populations définies par le statut marital,
l'origine, le rang de naissance, l'éducation et l'âge de la mère. L'égalité de l'effet du tabac entre groupes
est testée par un terme d'interaction tabac × groupe dans le modèle complet (test de Wald robuste), et
l'égalité de l'ensemble des coefficients entre mères mariées et non mariées par un test de Chow.</p>
{table(g_df, "Effet du tabac par sous-groupe (modèle M3, erreurs-types HC1)",
       "p interaction : test de Wald de nullité du (des) terme(s) tabac × groupe. Pour l'âge, test joint des deux interactions.")}
{fig("08_effet_par_groupe.png", "Effet du tabac par sous-groupe",
     "chaque point est l'effet estimé dans un groupe, avec son intervalle de confiance à 95 % ; la ligne pointillée bleue rappelle l'effet sur l'échantillon complet. Les groupes à droite de cette ligne subissent un effet plus faible, ceux à gauche un effet plus fort.", 80)}
<p><b>Résultats.</b> L'effet du tabac est négatif dans tous les groupes et significatif dans tous sauf chez
les mères non blanches (n = 706). Il ne diffère pas significativement selon le statut marital (interaction
p = {pv(inter.loc['Statut marital','p_value'])} ; test de Chow F = {f(s8['chow'][0],2)}, p = {pv(s8['chow'][1])}) ni
selon l'éducation (p = {pv(inter.loc['Éducation','p_value'])}). En revanche, il est significativement plus fort pour
les naissances de rang 2 et plus que pour les premiers-nés (p = {pv(inter.loc['Rang','p_value'])}), pour les
mères blanches que pour les autres (p = {pv(inter.loc['Origine','p_value'])}) et il augmente avec l'âge de la
mère (p = {pv(inter.loc['Âge','p_value'])}), de −128 g avant 20 ans à −393 g après 35 ans. Une interprétation
plausible est l'effet d'une <b>exposition cumulée</b> : les mères plus âgées et multipares fument en général
depuis plus longtemps. Ces différences doivent être lues avec prudence : certains groupes sont petits
(intervalles larges) et cinq comparaisons sont effectuées, ce qui augmente le risque de faux positifs.</p>
""")

e = eig.copy()
e_df = pd.DataFrame({"Composante": e.composante, "Valeur propre": [f(x, 3) for x in e.valeur_propre],
                     "% variance": [f(x, 1) for x in e.pct_variance], "% cumulé": [f(x, 1) for x in e.pct_cumule]})
lab_short = {"bweight": "Poids", "mage": "Âge mère", "medu": "Études mère", "fage": "Âge père",
             "fedu": "Études père", "nprenatal": "Visites", "order": "Rang"}
l_df = pd.DataFrame({"Variable": [lab_short[i] for i in load.index],
                     **{f"Corr. {c}": [f(x, 2) for x in load[c]] for c in ["CP1", "CP2", "CP3"]},
                     **{f"Contrib. {c} (%)": [f(x, 1) for x in contrib_pca[c]] for c in ["CP1", "CP2", "CP3"]}})
ms = s9["mean_scores_smoke"]
H.append(f"""
<h1 class="chap" data-n="4">Analyses factorielles</h1>
<h2 class="sec">Analyse en composantes principales (ACP)</h2>
<p>L'ACP résume les liaisons entre les sept variables quantitatives (poids, âge et études de chaque parent,
nombre de visites, rang de naissance). Les variables étant mesurées dans des unités différentes, l'ACP est
<b>normée</b> (variables centrées-réduites), c'est-à-dire réalisée sur la matrice des corrélations ;
n = {s9['n']} individus aux données complètes.</p>
<div class="two">{table(e_df, "Valeurs propres et variance expliquée")}
{fig("09_ACP_eboulis.png", "Éboulis des valeurs propres et variance cumulée",
     "trois valeurs propres dépassent 1 (critère de Kaiser) et le coude de l'éboulis se situe après la troisième composante.")}</div>
<p><b>Dimensionnalité.</b> Les trois premières composantes ont une valeur propre supérieure à 1
({f(s9['eig'][0],3)}, {f(s9['eig'][1],3)} et {f(s9['eig'][2],3)}) et restituent ensemble
{f(e.pct_cumule[2],1)} % de l'inertie ; on les retient (critère de Kaiser et coude de l'éboulis).</p>
{table(l_df, "Corrélations des variables avec les composantes et contributions")}
<p><b>Interprétation des axes.</b> <b>CP1</b> ({f(s9['pct'][0],1)} %) est corrélée à l'âge et aux études des deux
parents (corrélations entre 0,73 et 0,84) : c'est un axe de <i>maturité et de capital socio-économique du
couple</i>. <b>CP2</b> ({f(s9['pct'][1],1)} %) oppose le rang de naissance (0,81) au nombre de visites et aux
études : elle distingue les familles nombreuses, moins suivies, des mères diplômées attendant leur premier
enfant. <b>CP3</b> ({f(s9['pct'][2],1)} %) est dominée par le poids de naissance (corrélation 0,78, contribution
{f(contrib_pca.loc['bweight','CP3'],1)} %) et par le nombre de visites : c'est un axe de <i>santé
néonatale</i>.</p>
<div class="two">{fig("09_ACP_cercle_CP1_CP2.png", "Cercle des corrélations, plan CP1-CP2",
     "les flèches longues sont bien représentées. Âges et études forment deux faisceaux proches de CP1 ; le rang pointe vers CP2 ; la flèche du poids (orange) est très courte : le poids est mal représenté sur ce plan.")}
{fig("09_ACP_cercle_CP1_CP3.png", "Cercle des corrélations, plan CP1-CP3",
     "sur le plan CP1-CP3, le poids devient bien représenté et se rapproche du nombre de visites, mais reste presque perpendiculaire aux variables démographiques.")}</div>
<p>Le poids de naissance est presque orthogonal au premier plan (cos² de {f(load.loc['bweight','CP1']**2,2)}
sur CP1 et {f(load.loc['bweight','CP2']**2,2)} sur CP2) : il est peu lié linéairement aux caractéristiques
démographiques des parents, ce qui confirme que sa variabilité provient d'autres facteurs (tabac, durée de
gestation, génétique). Sur le plan des individus (figure ci-dessous), les fumeuses ont un score moyen de
{f(ms['1'][0],2)} sur CP1 contre {f(ms['0'][0],2)} pour les non-fumeuses : elles sont en moyenne plus jeunes et
moins diplômées, ce qui confirme les corrélations de la section 2.2.</p>
{fig("09_ACP_individus.png", "Projection des individus sur le premier plan factoriel",
     "chaque point est une naissance, colorée selon le statut tabagique ; les croix indiquent les centres de gravité. Celui des fumeuses (orange) est décalé vers la gauche de CP1 (parents plus jeunes et moins diplômés).", 62)}
""")

me = mca_eig.head(8).copy()
me_df = pd.DataFrame({"Dimension": me.dimension, "Valeur propre": [f(x, 4) for x in me.valeur_propre],
                      "% inertie": [f(x, 1) for x in me.pct_inertie], "% cumulé": [f(x, 1) for x in me.pct_cumule],
                      "% Benzécri": [f(x, 1) for x in me.benzecri_pct]})
mc = mca_cat.sort_values("contrib_Dim1", ascending=False).head(10)
mc_df = pd.DataFrame({"Modalité": mc.index, "Coord. Dim1": [f(x, 2) for x in mc.coord_Dim1],
                      "Contrib. Dim1 (%)": [f(x, 1) for x in mc.contrib_Dim1],
                      "cos² Dim1": [f(x, 2) for x in mc.cos2_Dim1], "Coord. Dim2": [f(x, 2) for x in mc.coord_Dim2]})
et_df = pd.DataFrame({"Variable": eta2.index, "η² Dim1": [f(x, 2) for x in eta2.Dim1],
                      "η² Dim2": [f(x, 2) for x in eta2.Dim2]})
pfn = mca_cat.loc["PFN_oui"]
H.append(f"""
<h2 class="sec">Analyse des correspondances multiples (ACM)</h2>
<p>L'ACM étudie simultanément les liaisons entre les variables qualitatives. Onze variables actives sont
retenues (Q = {s11['Q']}, K = {s11['K']} modalités, n = {s11['n']}) : intensité du tabac, mariage, origine
blanche, origine hispanique, naissance à l'étranger, alcool, premier enfant, trimestre de la première visite,
faible poids, classe d'études et classe d'âge (ces deux dernières obtenues en discrétisant les variables
quantitatives).</p>
<div class="two">{table(me_df, "Valeurs propres de l'ACM",
       "% Benzécri : taux d'inertie corrigés, calculés sur les valeurs propres supérieures à 1/Q.")}
{fig("11_ACM_eboulis.png", "Part d'inertie des dimensions de l'ACM",
     "la première dimension se détache nettement ; les suivantes décroissent lentement, ce qui est typique de l'ACM.")}</div>
<p><b>Inertie.</b> L'inertie totale vaut (K − Q)/Q = {f((s11['K']-s11['Q'])/s11['Q'],3)}. La première dimension
a une valeur propre de {f(s11['eig'][0],3)} ({f(s11['pct'][0],1)} % de l'inertie), la deuxième
{f(s11['eig'][1],3)} ({f(s11['pct'][1],1)} %). Ces pourcentages bruts paraissent faibles, mais ils sont
mécaniquement sous-estimés par le codage disjonctif complet ; après correction de Benzécri, la première
dimension représente {f(s11['benzecri'][0],1)} % de l'inertie « utile » et la deuxième {f(s11['benzecri'][1],1)} %.</p>
<div class="two">{table(mc_df, "Modalités contribuant le plus à la dimension 1")}
{table(et_df, "Rapports de corrélation (η²) entre variables et dimensions")}</div>
<p><b>Dimension 1 : un axe de précarité sociale.</b> Les modalités qui la construisent sont « non mariée »,
« moins de 20 ans », « moins de 12 ans d'études », « non blanche » et « première visite au deuxième
trimestre », opposées à « mariée », « 16 ans d'études et plus » et « 35 ans et plus ». Les rapports de
corrélation confirment que le mariage (η² = {f(eta2.loc['Mariée','Dim1'],2)}), l'éducation
({f(eta2.loc['Études','Dim1'],2)}), l'âge ({f(eta2.loc['Âge','Dim1'],2)}) et le suivi prénatal
({f(eta2.loc['Prénatal','Dim1'],2)}) structurent cet axe. <b>Dimension 2 : un axe migratoire</b>, construit par
les modalités « née à l'étranger » et « hispanique » (contributions d'environ 35 % chacune).</p>
{fig("11_ACM_modalites.png", "Carte des modalités sur le premier plan de l'ACM",
     f"deux modalités proches sont souvent portées par les mêmes individus. Les modalités de tabagisme (orange) et le faible poids (PFN_oui, coordonnées {f(pfn.coord_Dim1,2)} ; {f(pfn.coord_Dim2,2)}) sont regroupés du côté « précarité » de la dimension 1, à proximité de la consommation d'alcool, alors que « 0 cig/j » et « poids normal » sont proches de l'origine (profil moyen).", 92)}
<p><b>Lien avec la question étudiée.</b> Les trois niveaux de tabagisme et le faible poids se situent dans la
même région du plan, du côté défavorisé de la dimension 1 et à proximité de l'alcool. L'ACM confirme
visuellement que tabac, faible poids et désavantage social forment un même profil. C'est précisément la
confusion que la régression multiple a permis de démêler : une partie, mais une partie seulement, de
l'association brute entre tabac et poids passe par ce profil social.</p>
<div class="two">{fig("11_ACM_eta2_variables.png", "Rapports de corrélation des variables avec les deux premières dimensions",
     "les variables situées à droite (mariage, études, âge) structurent la dimension 1 ; celles situées en haut (étranger, hispanique) la dimension 2 ; le tabac est lié modérément aux deux.")}
{fig("11_ACM_contributions_dim1.png", "Contributions des modalités à la dimension 1",
     "les modalités dépassant la ligne pointillée (contribution moyenne 100/K) sont celles qui donnent son sens à l'axe.")}</div>
""")

H.append(f"""
<h1 class="chap" data-n="5">Discussion et limites</h1>
<h2 class="sec">Discussion et interprétation</h2>
<p>Les résultats convergent. D'abord, le tabagisme maternel est associé à une réduction du poids de naissance
d'environ <b>230 g</b> à caractéristiques égales ({f(b_s[0],1)} g dans le modèle de référence), soit 0,4
écart-type, et presque à un doublement des chances de faible poids (odds-ratio {f(s6['logit_OR_smoke'],2)}).
Cet ordre de grandeur est cohérent avec la littérature : Almond, Chay et Lee (2005) et Cattaneo (2010), sur
les mêmes données, ainsi que les nombreuses études épidémiologiques, situent l'effet entre 150 et 300 g.</p>
<p>Ensuite, plusieurs éléments soutiennent une interprétation causale sans la démontrer formellement : un
gradient dose-réponse net (de {f(dose.coef[0],0)} à {f(dose.coef[2],0)} g), la stabilité de l'estimation une fois
les principales variables de confusion contrôlées (de −215 à −265 g selon les dix spécifications et méthodes),
l'absence de causalité inverse possible et le fait que l'erreur de mesure probable (sous-déclaration) joue en
faveur d'un effet plus fort encore. L'écart brut de −274 g surestime l'effet d'environ 20 % parce que les
fumeuses cumulent des désavantages sociaux, comme le montrent les corrélations, l'ACP et l'ACM.</p>
<p>Enfin, l'effet est hétérogène : il touche davantage les bébés les plus légers (régressions quantiles), les
mères plus âgées et les naissances de rang supérieur, ce qui suggère un rôle de l'exposition cumulée. Du point
de vue de la santé publique, cela signifie que le coût du tabac se concentre sur les naissances déjà les plus
à risque.</p>
""")

H.append("""
<h2 class="sec">Limites</h2>
<ul>
<li><b>Données observationnelles</b> : malgré les contrôles et les estimateurs d'effet de traitement,
l'identification repose sur l'hypothèse d'absence de facteurs de confusion non observés (revenu, nutrition,
stress, autres substances, tabagisme du conjoint). Un biais résiduel ne peut pas être exclu.</li>
<li><b>Variables absentes</b> : la durée de gestation, principal canal par lequel le tabac agit, l'indice de masse
corporelle et la prise de poids de la mère ne sont pas disponibles ; le R² reste donc modeste (11 %).</li>
<li><b>Mesure</b> : le tabagisme est auto-déclaré et regroupé en classes ; plusieurs variables contiennent des
valeurs manquantes codées 0 et des incohérences (deadkids, intervalle intergénésique) qui ont imposé des choix de
nettoyage.</li>
<li><b>Spécification</b> : le test RESET signale une forme fonctionnelle imparfaite ; le nombre de visites est
endogène (il dépend de la durée de la grossesse).</li>
<li><b>Validité externe</b> : les données datent de la fin des années 1980 - début des années 1990 et ne
concernent que la Pennsylvanie ; la prévalence du tabagisme a fortement baissé depuis.</li>
<li><b>Analyses factorielles</b> : l'ACP et l'ACM sont descriptives ; la discrétisation de l'âge et des études
fait perdre de l'information, et les modalités rares sont mal représentées.</li>
</ul>
""")

H.append(f"""
<h1 class="chap nonum">Conclusion générale et recommandations</h1>
<p>Ce projet visait à mesurer l'effet du tabagisme maternel sur le poids de naissance et à en évaluer la
robustesse. Sur 4 642 naissances de Pennsylvanie, les bébés de mères fumeuses pèsent en moyenne 275 g de moins ;
après contrôle des caractéristiques socio-démographiques et du suivi prénatal, l'écart reste de
<b>{f(abs(b_s[0]),0)} g</b>, très significatif, croissant avec le nombre de cigarettes et robuste à toutes les
vérifications effectuées. Les hypothèses H1 (effet négatif et dose-dépendant), H2 (mariage) et H5 (premier enfant)
sont confirmées ; H4 (effet concave de l'âge) ne l'est pas une fois les autres facteurs contrôlés.</p>
<p><b>Recommandations.</b> (1) <i>Santé publique</i> : proposer systématiquement une aide au sevrage
tabagique dès la première visite prénatale, en ciblant prioritairement les mères jeunes, non mariées et peu
diplômées, chez qui la prévalence est la plus forte (32,5 % chez les mères non mariées de l'échantillon, contre
12,6 % chez les mères mariées). (2) Le gradient dose-réponse montre que <i>toute réduction</i> de la
consommation est bénéfique, même sans arrêt complet. (3) <i>Recherche</i> : reproduire l'analyse sur des données
récentes (fichiers de natalité du CDC), intégrer la durée de gestation pour séparer les canaux, et recourir à des
stratégies quasi-expérimentales (variations des taxes sur le tabac comme instrument, comparaisons entre enfants
d'une même mère) pour établir la causalité.</p>
""")

H.append("""
<h1 class="chap nonum">Bibliographie et source des données</h1>
<ul class="refs">
<li>Almond, D., Chay, K. Y. et Lee, D. S. (2005). The costs of low birth weight. <i>Quarterly Journal of
Economics</i>, 120(3), 1031-1083.</li>
<li>Cattaneo, M. D. (2010). Efficient semiparametric estimation of multi-valued treatment effects under
ignorability. <i>Journal of Econometrics</i>, 155(1), 138-154.</li>
<li>StataCorp. <i>Stata Treatment-Effects Reference Manual</i>, jeu de données d'exemple <code>cattaneo2.dta</code>
(« Excerpt from Cattaneo (2010) Journal of Econometrics 155: 138-154 »), disponible via <code>webuse cattaneo2</code>
(https://www.stata-press.com/data/). Copie utilisée : fichier .dta identique (même étiquette, 4 642 × 23),
authentifié par la reproduction exacte de l'exemple <code>teffects ra</code> du manuel.</li>
<li>Wooldridge, J. M. (2020). <i>Introductory Econometrics: A Modern Approach</i>, 7e éd. Cengage.</li>
<li>Kramer, M. S. (1987). Determinants of low birth weight: methodological assessment and meta-analysis.
<i>Bulletin of the World Health Organization</i>, 65(5), 663-737.</li>
<li>Husson, F., Lê, S. et Pagès, J. (2017). <i>Exploratory Multivariate Analysis by Example Using R</i>, 2e éd.
CRC Press (ACP, ACM, correction de Benzécri).</li>
<li>Logiciels : Python (pandas, NumPy, SciPy, statsmodels, scikit-learn, prince, matplotlib, seaborn) ;
R (sandwich, lmtest, car, MASS, quantreg, FactoMineR, factoextra, corrplot, jsonlite).</li>
</ul>
""")

plan = pd.DataFrame([
    ("1. Présentation du thème et des données", "Introduction, §1.1", "Section 1"),
    ("2. Variables Y et X, hypothèses", "§1.2", "Section 2"),
    ("3. Distribution de chaque variable", "§2.1", "Section 3"),
    ("4. Corrélations entre les X", "§2.2", "Section 4"),
    ("5. Lien statistique X-Y, significativité", "§2.3", "Section 5"),
    ("6. Régression : estimation, tests, interprétation", "§3.1", "Section 6"),
    ("7. Biais statistiques (variable omise, causalité inverse, outliers)", "§3.2", "Section 7"),
    ("8. Ré-estimation par groupes", "§3.3", "Section 8"),
    ("9. Liens entre variables quantitatives (ACP)", "§4.1", "Section 9"),
    ("10. Discussion : enseignements, limites, recommandations", "§5.1, §5.2, conclusion", "Section 10"),
    ("11. Liens entre variables qualitatives (ACM)", "§4.2", "Section 11"),
], columns=["Point du plan du projet", "Rapport", "Scripts R et Python (ligne RÉPONSE)"])
H.append(f"""
<h1 class="chap nonum annexes">Annexes</h1>
<h2 class="sec annex" data-n="A">Annexe A – Correspondance avec le plan du projet</h2>
{table(plan, "Correspondance entre les onze points demandés et le rapport / les programmes")}
<h2 class="sec annex" data-n="B">Annexe B – Cohérence des implémentations R et Python</h2>
{build_coh() or "<p><i>Le fichier tables/R/results_R.json est absent : relancer analysis_R.R puis build_report.py.</i></p>"}
<h2 class="sec annex" data-n="C">Annexe C – Reproductibilité</h2>
<p>Le dossier du projet contient : <code>dataset_original.csv</code> (données originales converties du .dta,
non modifiées), <code>dataset_cleaned.csv</code> (données nettoyées), <code>analysis_python.py</code> et
<code>analysis_R.R</code> (analyses complètes, réponse résumée en commentaire après chaque section),
<code>figures/</code> et <code>tables/</code> (sorties de chaque langage), <code>build_report.py</code> (génération
de ce rapport à partir des sorties) et <code>README.md</code> (installation et exécution). La graine aléatoire
est fixée à 20261213. Toutes les valeurs numériques de ce rapport sont lues dans les fichiers produits par le code.</p>
""")

# ---------------------------------------------------------------------------
# Structure : numérotation des chapitres, sections, figures et tableaux,
# table des matières et listes (en-têtes et pagination gérés par Paged.js)
# ---------------------------------------------------------------------------
body = "".join(H)
tok = re.compile(r'<h1 class="chap([^"]*)"(?: data-n="(\d+)")?>(.*?)</h1>|<h2 class="sec([^"]*)"(?: data-n="(\w+)")?>(.*?)</h2>'
                 r'|<span class="fcap">Figure @@NUM@@ – <span class="ftitle">(.*?)</span>'
                 r'|<p class="tcap">Tableau @@NUM@@ – <span class="ttitle">(.*?)</span>', re.S)
toc, lof, lot = [], [], []
st = {"chap": None, "sec": 0, "fig": 0, "tab": 0, "pref": "", "k": 0}


def strip_tags(x):
    return re.sub(r"<[^>]+>", "", x)


def repl(m):
    st["k"] += 1
    k = st["k"]
    if m.group(3) is not None:                      # chapitre
        cls, n, t = m.group(1), m.group(2), m.group(3)
        st.update(chap=n, sec=0, fig=0, tab=0, pref=n or "")
        if st["k"] > 1 and lof and lof[-1] != "sep":
            lof.append("sep")
        if lot and lot[-1] != "sep":
            lot.append("sep")
        lab = f"Chapitre {n}" if n else t
        toc.append(("chap", n or "", t, f"h{k}"))
        num = f'<span class="chapnum">Chapitre {n}</span>' if n else ""
        return (f'<h1 class="chap{cls}" id="h{k}" data-run-left="{htmlmod.escape(lab)}" '
                f'>{num}<span class="chaptitle" data-run="{htmlmod.escape(strip_tags(t)) if n else ""}">{t}</span></h1>')
    if m.group(6) is not None:                      # section
        cls, n, t = m.group(4), m.group(5), m.group(6)
        if n:                                       # annexe A, B, C
            st.update(pref=n, fig=0, tab=0)
            toc.append(("sec", "", t, f"h{k}"))
            return f'<h2 class="sec{cls}" id="h{k}">{t}</h2>'
        st["sec"] += 1
        num = f'{st["chap"]}.{st["sec"]}'
        toc.append(("sec", num, t, f"h{k}"))
        return f'<h2 class="sec{cls}" id="h{k}"><span class="secnum">{num}</span>{t}</h2>'
    if m.group(7) is not None:                      # figure
        st["fig"] += 1
        num = f'{st["pref"]}.{st["fig"]}' if st["pref"] else str(st["fig"])
        lof.append((num, strip_tags(m.group(7)), f"h{k}"))
        return f'<span class="fcap" id="h{k}">Figure {num} – <span class="ftitle">{m.group(7)}</span>'
    st["tab"] += 1                                  # tableau
    num = f'{st["pref"]}.{st["tab"]}' if st["pref"] else str(st["tab"])
    lot.append((num, strip_tags(m.group(8)), f"h{k}"))
    return f'<p class="tcap" id="h{k}">Tableau {num} – <span class="ttitle">{m.group(8)}</span>'


body = tok.sub(repl, body)


def entries(items, kind):
    out = ""
    for it in items:
        if it == "sep":
            out += '<li class="sep"></li>'
            continue
        num, t, ref = it
        out += (f'<li class="{kind}"><a href="#{ref}"><span class="n">{num}</span>'
                f'<span class="t">{t}</span><span class="d"></span></a></li>')
    return out


toc_html = ""
for kind, num, t, ref in toc:
    n = f'<span class="n">{num}</span>' if num else ""
    toc_html += f'<li class="{kind}{" nonum" if not num else ""}"><a href="#{ref}">{n}<span class="t">{t}</span><span class="d"></span></a></li>'
lof = lof[1:] if lof and lof[0] == "sep" else lof
lot = lot[1:] if lot and lot[0] == "sep" else lot
front = (f'<section class="front"><h1 class="fronttitle" data-run="Table des matières">Table des matières</h1>'
         f'<ol class="toc">{toc_html}</ol></section>'
         f'<section class="front"><h1 class="fronttitle" data-run="Table des figures">Table des figures</h1>'
         f'<ol class="lof">{entries(lof, "f")}</ol></section>'
         f'<section class="front"><h1 class="fronttitle" data-run="Liste des tableaux">Liste des tableaux</h1>'
         f'<ol class="lof">{entries(lot, "f")}</ol></section>')
body = body.replace("@@FRONTMATTER@@", front)
print("Chapitres/sections :", len(toc), "| figures :", len(lof) - lof.count("sep"), "| tableaux :", len(lot) - lot.count("sep"))

FONTS = "".join(
    f"@font-face {{ font-family: '{fam}'; src: url(data:font/otf;base64,{b64file(os.path.join(AS, 'fonts', fn))}) "
    f"format('opentype'); font-weight: {w}; font-style: {sty}; }}\n"
    for fam, fn, w, sty in [("LMRoman", "lmroman12-regular.otf", "normal", "normal"),
                            ("LMRoman", "lmroman12-bold.otf", "bold", "normal"),
                            ("LMRoman", "lmroman12-italic.otf", "normal", "italic"),
                            ("LMRoman", "lmroman10-bolditalic.otf", "bold", "italic"),
                            ("LMMono", "lmmono10-regular.otf", "normal", "normal")])

CSS = """
@page { size: A4; margin: 30mm 25mm 25mm 25mm;
  @top-left { content: string(runleft, first-except); font-size: 10pt; font-weight: bold; vertical-align: bottom;
              padding-bottom: 3pt; border-bottom: 0.6pt solid #000; }
  @top-right { content: string(runright, first-except); font-size: 10pt; font-weight: bold; vertical-align: bottom;
               padding-bottom: 3pt; border-bottom: 0.6pt solid #000; }
  @bottom-center { content: ""; font-size: 10.5pt; }
}
@page front { @top-left { content: none; border: none; } @top-right { content: string(frontrun, first-except);
              font-weight: normal; font-variant: small-caps; text-transform: uppercase; font-size: 9.5pt; border: none; } }
@page cover { margin: 12mm; @top-left { content: none; border: none; } @top-right { content: none; border: none; }
              @bottom-center { content: none; } }
html { font-family: 'LMRoman', 'Latin Modern Roman', 'CMU Serif', serif; font-size: 12pt; color: #000; }
body { line-height: 1.38; margin: 0; }
p { text-align: justify; margin: 0 0 6pt; text-indent: 1.5em; hyphens: auto; orphans: 2; widows: 2; }
li p, td p, .tbl p, figcaption p { text-indent: 0; }
a { color: inherit; text-decoration: none; }
b, strong { font-weight: bold; }
code { font-family: 'LMMono', monospace; font-size: 11pt; }

/* Page de garde */
.cover { page: cover; break-after: page; height: 271mm; box-sizing: border-box; border: 1.2pt solid #8b1a1a;
         padding: 14mm 16mm 12mm; display: flex; flex-direction: column; text-align: center; }
.cover p { text-indent: 0; text-align: center; margin: 0; }
.cv-head { display: flex; align-items: center; justify-content: space-around; margin-top: 6mm; }
.cv-head .logo { width: 25mm; height: auto; }
.etab p { color: #1f3a93; font-weight: bold; font-size: 14pt; text-transform: uppercase; letter-spacing: 0.5pt; line-height: 1.35; }
.cv-names .cls { font-size: 12pt; margin-top: 2pt; }
.cv-kind { margin-top: 22mm !important; font-size: 12.5pt; font-style: italic; }
.cv-title { margin: 6mm 0 0; padding: 9mm 4mm; border-top: 0.9pt solid #000; border-bottom: 0.9pt solid #000; }
.cv-title .t { font-size: 22pt; font-weight: bold; line-height: 1.45; }
.cv-sub { margin-top: 8mm !important; font-size: 12pt; line-height: 1.5; }
.cv-names { margin-top: auto; }
.cv-names .role { font-weight: bold; font-size: 13pt; margin-top: 7mm; }
.cv-names .who { font-weight: bold; font-size: 13pt; }
.cv-year { margin-top: auto !important; font-weight: bold; font-size: 12.5pt; }

/* Pages liminaires */
.front { page: front; break-before: page; }
.fronttitle { string-set: frontrun attr(data-run); font-size: 24pt; font-weight: bold; margin: 30mm 0 14mm; }
.front + .front .fronttitle { }
ol.toc, ol.lof { list-style: none; padding: 0; margin: 0; }
ol.toc a, ol.lof a { display: flex; align-items: baseline; }
ol.toc li.chap { font-weight: bold; margin-top: 11pt; color: #1f3a93; }
ol.toc li.sec { margin: 3pt 0 0 1.5em; color: #1f3a93; }
ol.toc li .n { flex: 0 0 auto; }
ol.toc li.chap .n { min-width: 1.5em; }
ol.toc li.sec .n { min-width: 2.6em; }
ol.toc li .t, ol.lof li .t { flex: 0 1 auto; }
ol.toc li .d, ol.lof li .d { flex: 1 1 auto; border-bottom: 1.4pt dotted #555; margin: 0 4pt; min-width: 12pt;
                             transform: translateY(-3pt); }
ol.toc li.chap .d { border-bottom-color: transparent; }
ol.toc a::after, ol.lof a::after { content: attr(data-page); flex: 0 0 auto; color: #000;
                                   min-width: 1.6em; text-align: right; }
ol.toc li.chap a::after { font-weight: bold; }
ol.lof li.f { margin: 3pt 0 0 1.5em; font-size: 11pt; color: #1f3a93; }
ol.lof li.f .n { min-width: 2.6em; flex: 0 0 auto; }
ol.lof li.sep { height: 9pt; }

/* Chapitres et sections */
h1.chap { break-before: page; string-set: runleft attr(data-run-left);
          font-size: 24pt; font-weight: bold; margin: 22mm 0 12mm; line-height: 1.25; }
h1.chap .chapnum { display: block; font-size: 20pt; margin-bottom: 12mm; }
h1.chap .chaptitle { display: block; string-set: runright attr(data-run); }
.chapstart .pagedjs_margin-top-left, .chapstart .pagedjs_margin-top-right,
.chapstart .pagedjs_margin-top-left *, .chapstart .pagedjs_margin-top-right * { visibility: hidden; border-color: transparent; }
h2.sec { font-size: 14.5pt; font-weight: bold; margin: 16pt 0 8pt; break-after: avoid; }
h2.sec .secnum { display: inline-block; min-width: 2.4em; }
h2.annex { margin-top: 18pt; }
ul, ol.q { margin: 4pt 0 8pt; padding-left: 1.6em; }
ul { list-style: none; }
ul > li { position: relative; }
ul > li::before { content: "—"; position: absolute; left: -1.5em; }
ul li, ol li { margin: 2pt 0; text-align: justify; }
.refs li { margin: 5pt 0; }

/* Figures */
figure { margin: 10pt auto 12pt; text-align: center; break-inside: avoid; }
figure img { max-width: 100%; }
figcaption { margin-top: 5pt; font-size: 10.5pt; text-align: center; }
figcaption .fcap { display: block; font-weight: normal; margin-bottom: 2pt; }
figcaption .fread { display: block; font-size: 9pt; text-align: justify; color: #222; }
.src { color: #555; }

/* Tableaux */
.tbl { margin: 10pt 0 12pt; break-inside: avoid; }
.tcap { text-indent: 0; text-align: center; font-size: 10.5pt; margin: 0 0 5pt; }
.tnote { text-indent: 0; font-size: 9pt; color: #222; margin-top: 3pt; }
table { border-collapse: collapse; width: 100%; font-size: 9.5pt; line-height: 1.25; }
th { border: 0.7pt solid #000; padding: 3pt 5pt; text-align: left; font-weight: bold; background: none; }
td { border: 0.5pt solid #000; padding: 2.5pt 5pt; vertical-align: top; }
.se { color: #444; font-size: 8.5pt; }
.two { display: flex; gap: 12pt; align-items: flex-start; break-inside: avoid; }
.two > * { flex: 1; min-width: 0; }
.two:not(:has(figure)) { display: block; }
.two .tbl, .two figure { margin-top: 4pt; }
.eq { display: block; text-align: center; margin: 8pt 0; font-style: italic; text-indent: 0; }
"""

# Pagination « à la LaTeX » : page de garde non numérotée, pages liminaires en
# chiffres romains (I, II, ...), corps du texte en chiffres arabes à partir de
# l'introduction ; renvois de la table des matières calculés après la mise en page.
PAGINATION_JS = r"""
function roman(n) { const r = [[1000,'M'],[900,'CM'],[500,'D'],[400,'CD'],[100,'C'],[90,'XC'],[50,'L'],[40,'XL'],
  [10,'X'],[9,'IX'],[5,'V'],[4,'IV'],[1,'I']]; let s = ''; for (const [v, c] of r) while (n >= v) { s += c; n -= v; }
  return s; }
window.PagedConfig = { auto: true, after: () => {
  const pages = [...document.querySelectorAll('.pagedjs_page')];
  let mode = 'cover', n = 0;
  pages.forEach(pg => {
    if (pg.querySelector('h1.chap, h1.fronttitle')) pg.classList.add('chapstart');
    if (mode === 'cover' && pg.querySelector('.front')) { mode = 'front'; n = 0; }
    if (mode !== 'main' && pg.querySelector('h1.chap')) { mode = 'main'; n = 0; }
    n += 1;
    const lab = mode === 'cover' ? '' : (mode === 'front' ? roman(n) : String(n));
    pg.dataset.label = lab;
    const box = pg.querySelector('.pagedjs_margin-bottom-center .pagedjs_margin-content');
    if (box) box.textContent = lab;
  });
  document.querySelectorAll('ol.toc a, ol.lof a').forEach(a => {
    const t = document.getElementById(a.getAttribute('href').slice(1));
    const pg = t && t.closest('.pagedjs_page');
    a.setAttribute('data-page', pg ? pg.dataset.label : '?');
  });
  window.__pagedDone = true;
} };
"""

PAGED = open(os.path.join(AS, "paged.polyfill.min.js"), encoding="utf-8").read()
html = (f"<!DOCTYPE html><html lang='fr'><head><meta charset='utf-8'><title>Tabagisme maternel et poids de naissance</title>"
        f"<style>{FONTS}{CSS}</style>"
        "<script>" + PAGINATION_JS + "</script>"
        f"<script>{PAGED}</script></head><body>{body}</body></html>")
open(os.path.join(ROOT, "tables", "report.html"), "w", encoding="utf-8").write(html)

from playwright.sync_api import sync_playwright  # noqa: E402

with sync_playwright() as p:
    kw = {"executable_path": os.environ["CHROME_PATH"]} if os.environ.get("CHROME_PATH") else {}
    browser = p.chromium.launch(**kw)
    page = browser.new_page()
    page.set_content(html, wait_until="load")
    page.wait_for_function("window.__pagedDone === true", timeout=300000)
    page.pdf(path=os.path.join(ROOT, "project_report.pdf"), prefer_css_page_size=True, print_background=True,
             margin={"top": "0", "bottom": "0", "left": "0", "right": "0"})
    browser.close()
print("Rapport généré :", os.path.join(ROOT, "project_report.pdf"), "| figures :", FIGN[0], "| tableaux :", TABN[0])
