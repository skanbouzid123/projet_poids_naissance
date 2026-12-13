# =============================================================================
#  PROJET DE STATISTIQUE ET D'ÉCONOMÉTRIE
#  Thème 2 : Poids des nouveau-nés et tabagisme des femmes enceintes
#  Implémentation R (équivalente à analysis_python.py)
# =============================================================================
#
#  Données : « cattaneo2 » — extrait de Cattaneo (2010, Journal of Econometrics
#  155 : 138-154), diffusé par Stata (jeu d'exemple officiel `webuse cattaneo2`),
#  construit à partir de la base de naissances uniques (singletons) de
#  Pennsylvanie utilisée par Almond, Chay & Lee (2005, QJE). 4 642 naissances,
#  23 variables.
#
#  Installation : R >= 4.2 (exécution de référence : R 4.6.2, Windows 11). Les paquets manquants sont installés
#  automatiquement depuis CRAN au premier lancement (bloc 0 ci-dessous) :
#      sandwich, lmtest, car, MASS, quantreg, FactoMineR, factoextra,
#      corrplot, jsonlite
#
#  Exécution (depuis le dossier du projet) :
#      Rscript analysis_R.R
#
#  Sorties :
#      figures/R/*.png, tables/R/*.csv, tables/R/results_R.json,
#      tables/R/dataset_cleaned_R.csv (contrôle : identique à dataset_cleaned.csv)
#
#  Les réponses aux questions du professeur figurent dans les blocs de
#  commentaires « RÉPONSE » placés directement après chaque section de code.
# =============================================================================

# -----------------------------------------------------------------------------
# 0. Configuration
# -----------------------------------------------------------------------------
pkgs <- c("sandwich", "lmtest", "car", "MASS", "quantreg", "FactoMineR",
          "factoextra", "corrplot", "jsonlite")
manquants <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(manquants) > 0) {
  # Installation dans la bibliothèque personnelle (évite l'écriture dans Program Files sous Windows)
  lib_user <- Sys.getenv("R_LIBS_USER")
  dir.create(lib_user, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib_user, .libPaths()))
  install.packages(manquants, lib = lib_user, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(sandwich); library(lmtest); library(car); library(MASS)
  library(quantreg); library(FactoMineR); library(factoextra)
  library(corrplot); library(jsonlite)
})

SEED <- 20261213
set.seed(SEED)
options(width = 140, scipen = 6)

# Dossier racine = dossier du script (Rscript) ou répertoire courant
get_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) == 1) return(dirname(normalizePath(f)))
  getwd()
}
ROOT <- get_root()
FIG <- file.path(ROOT, "figures", "R")
TAB <- file.path(ROOT, "tables", "R")
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB, recursive = TRUE, showWarnings = FALSE)

C_NON <- "#257de0"; C_SMK <- "#f47230"; C_GREY <- "#8c8c8c"
RESULTS <- list()

png_open <- function(name, w = 1400, h = 900) {
  png(file.path(FIG, name), width = w, height = h, res = 150)
}
savetab <- function(df, name, row.names = TRUE) {
  write.csv(df, file.path(TAB, name), row.names = row.names, fileEncoding = "UTF-8")
}
titre <- function(txt) cat("\n", strrep("=", 78), "\n", txt, "\n", strrep("=", 78), "\n", sep = "")
# Erreurs-types robustes HC1 (identiques à statsmodels cov_type = "HC1")
rob <- function(m) coeftest(m, vcov. = vcovHC(m, type = "HC1"))

# -----------------------------------------------------------------------------
# AUDIT ET PRÉPARATION DES DONNÉES (Phase 2)
# -----------------------------------------------------------------------------
titre("AUDIT DES DONNÉES")
raw <- read.csv(file.path(ROOT, "dataset_original.csv"))
cat("Dimensions :", dim(raw), "\n")
str(raw)

audit <- data.frame(type = sapply(raw, class), n_NA = colSums(is.na(raw)),
                    n_zero = colSums(raw == 0), min = sapply(raw, min),
                    max = sapply(raw, max), n_unique = sapply(raw, function(x) length(unique(x))))
savetab(audit, "00_audit_variables.csv")
print(audit)

n_dup <- sum(duplicated(raw))
cat("Doublons exacts :", n_dup, "\n")

checks <- c(
  "fage == 0 (âge du père = 0, code manquant)" = sum(raw$fage == 0),
  "fedu == 0 (éducation du père = 0)" = sum(raw$fedu == 0),
  "medu == 0 (éducation de la mère = 0)" = sum(raw$medu == 0),
  "order == 0 alors que fbaby == 0" = sum(raw$order == 0 & raw$fbaby == 0),
  "order == 4 (modalité absente du codage)" = sum(raw$order == 4),
  "prenatal >= 1 mais nprenatal == 0" = sum(raw$prenatal >= 1 & raw$nprenatal == 0),
  "fbaby == 0 mais monthslb == 0" = sum(raw$fbaby == 0 & raw$monthslb == 0),
  "fbaby == 1 mais deadkids == 1" = sum(raw$fbaby == 1 & raw$deadkids == 1),
  "msmoke incohérent avec mbsmoke" = sum((raw$msmoke > 0) != (raw$mbsmoke == 1)),
  "prenatal1 incohérent avec prenatal" = sum((raw$prenatal == 1) != (raw$prenatal1 == 1)),
  "lbweight incohérent avec bweight < 2500" = sum((raw$bweight < 2500) != (raw$lbweight == 1)),
  "bweight < 1000 g (extrême, plausible)" = sum(raw$bweight < 1000),
  "bweight > 4500 g (macrosomie, plausible)" = sum(raw$bweight > 4500),
  "mage < 16 ans" = sum(raw$mage < 16),
  "nprenatal > 25 visites" = sum(raw$nprenatal > 25))
savetab(data.frame(n = checks), "00_audit_incoherences.csv")
print(data.frame(n = checks))

# --- Nettoyage (mêmes règles qu'en Python) ----------------------------------
df <- raw
df$fage[df$fage == 0] <- NA
df$fedu[df$fedu == 0] <- NA
df$medu[df$medu == 0] <- NA
df$order[df$order == 0] <- NA
df$nprenatal[df$prenatal >= 1 & df$nprenatal == 0] <- NA
df$monthslb[df$fbaby == 1] <- NA
df$monthslb[df$fbaby == 0 & df$monthslb == 0] <- NA

df$smoke_cat <- factor(c("0 cig/j", "1-5 cig/j", "6-10 cig/j", "11+ cig/j")[df$msmoke + 1],
                       levels = c("0 cig/j", "1-5 cig/j", "6-10 cig/j", "11+ cig/j"))
df$smoker <- factor(ifelse(df$mbsmoke == 1, "Fumeuse", "Non-fumeuse"), levels = c("Non-fumeuse", "Fumeuse"))
df$medu_cat <- cut(df$medu, c(0, 11, 12, 15, 17), labels = c("<12 ans", "12 ans", "13-15 ans", "16+ ans"))
df$mage_cat <- cut(df$mage, c(0, 19, 34, 99), labels = c("<20 ans", "20-34 ans", "35+ ans"))
df$prenatal_cat <- factor(c("Aucune", "T1", "T2", "T3")[df$prenatal + 1], levels = c("Aucune", "T1", "T2", "T3"))
df$mage2 <- df$mage^2

write.csv(df, file.path(TAB, "dataset_cleaned_R.csv"), row.names = FALSE, na = "")
na_after <- colSums(is.na(df)); na_after <- na_after[na_after > 0]
savetab(data.frame(n_NA_apres_nettoyage = na_after), "00_NA_apres_nettoyage.csv")
print(na_after)
# Contrôle de cohérence avec la version Python, si elle existe
f_py <- file.path(ROOT, "dataset_cleaned.csv")
if (file.exists(f_py)) {
  py <- read.csv(f_py)
  num <- c("bweight", "mage", "medu", "fage", "fedu", "nprenatal", "monthslb", "order")
  same <- all(sapply(num, function(v) isTRUE(all.equal(py[[v]], df[[v]]))))
  cat("Jeu nettoyé identique à la version Python (variables numériques) :", same, "\n")
}
RESULTS$audit <- list(n = nrow(raw), p = ncol(raw), duplicates = n_dup, na_after = as.list(na_after),
                      checks = as.list(checks))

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

# -----------------------------------------------------------------------------
# SECTION 1 — Présentation du thème et de la base de données
# -----------------------------------------------------------------------------
titre("SECTION 1 — PRÉSENTATION")
cat("Observations :", nrow(df), "; variables :", ncol(raw), "\n")
cat(sprintf("Part de mères fumeuses : %.4f\nPoids moyen : %.1f g\n", mean(df$mbsmoke), mean(df$bweight)))
RESULTS$s1 <- list(share_smokers = mean(df$mbsmoke), mean_bw = mean(df$bweight))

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

# -----------------------------------------------------------------------------
# SECTION 2 — Variables d'intérêt et hypothèses
# -----------------------------------------------------------------------------
titre("SECTION 2 — VARIABLES ET HYPOTHÈSES")
variables <- data.frame(
  variable = c("bweight", "mbsmoke", "msmoke", "mage", "medu", "mmarried", "fbaby", "prenatal1",
               "nprenatal", "alcohol", "mrace", "mhisp", "foreign", "fage", "fedu", "order", "lbweight"),
  role = c("Y", "X principal", "X principal", rep("X", 10), "X (contrôle)", "X (contrôle)", "X (ACP)", "Y binaire"),
  signe_attendu = c("variable endogène", "-", "- (dose-réponse)", "+ puis - (concave)", "+", "+", "-", "+",
                    "+ (endogène ?)", "-", "+", "?", "+ (healthy immigrant)", "?", "+", "+", "+ avec tabac"))
savetab(variables, "02_variables_hypotheses.csv", row.names = FALSE)
print(variables)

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

# -----------------------------------------------------------------------------
# SECTION 3 — Distribution de chaque variable
# -----------------------------------------------------------------------------
titre("SECTION 3 — STATISTIQUES UNIVARIÉES")
quanti <- c("bweight", "mage", "medu", "fage", "fedu", "nprenatal", "monthslb", "order")
skew <- function(x) { x <- na.omit(x); n <- length(x); m <- mean(x); s <- sd(x)
  n / ((n - 1) * (n - 2)) * sum(((x - m) / s)^3) }
kurt <- function(x) { x <- na.omit(x); n <- length(x); m <- mean(x); s <- sd(x)
  n * (n + 1) / ((n - 1) * (n - 2) * (n - 3)) * sum(((x - m) / s)^4) - 3 * (n - 1)^2 / ((n - 2) * (n - 3)) }
desc <- t(sapply(df[quanti], function(x) c(
  count = sum(!is.na(x)), mean = mean(x, na.rm = TRUE), std = sd(x, na.rm = TRUE),
  min = min(x, na.rm = TRUE), q25 = unname(quantile(x, .25, na.rm = TRUE)),
  median = median(x, na.rm = TRUE), q75 = unname(quantile(x, .75, na.rm = TRUE)),
  max = max(x, na.rm = TRUE), skewness = skew(x), kurtosis_exces = kurt(x))))
desc <- cbind(desc, cv = desc[, "std"] / desc[, "mean"])
savetab(round(desc, 6), "03_stats_descriptives_quanti.csv")
print(round(desc, 2))

quali <- c("mbsmoke", "smoke_cat", "mmarried", "fbaby", "prenatal_cat", "alcohol", "mrace",
           "mhisp", "foreign", "deadkids", "lbweight", "medu_cat", "mage_cat")
freq <- do.call(rbind, lapply(quali, function(v) {
  tb <- table(df[[v]], useNA = "ifany")
  data.frame(variable = v, modalite = names(tb), effectif = as.integer(tb), frequence = as.numeric(tb) / nrow(df))
}))
savetab(freq, "03_frequences_quali.csv", row.names = FALSE)
print(freq)

jb_test <- function(x) { x <- na.omit(x); n <- length(x); m <- mean(x)
  s <- mean((x - m)^3) / mean((x - m)^2)^1.5; k <- mean((x - m)^4) / mean((x - m)^2)^2
  stat <- n / 6 * (s^2 + (k - 3)^2 / 4); c(stat = stat, p = 1 - pchisq(stat, 2)) }
jb <- jb_test(df$bweight)
ks <- suppressWarnings(ks.test(as.numeric(scale(df$bweight)), "pnorm"))
cat(sprintf("Jarque-Bera bweight : %.1f (p=%.3g) ; KS : D=%.4f p=%.3g\n", jb[1], jb[2], ks$statistic, ks$p.value))
RESULTS$s3 <- list(bw_desc = as.list(desc["bweight", ]), jb = unname(jb))

labels_q <- c(bweight = "Poids (g)", mage = "Âge mère", medu = "Études mère (ans)", fage = "Âge père",
              fedu = "Études père (ans)", nprenatal = "Visites prénatales",
              monthslb = "Mois depuis dernière naissance", order = "Rang de naissance")

png_open("03_hist_qq_bweight.png", 1600, 650)
par(mfrow = c(1, 2))
hist(df$bweight, breaks = 50, freq = FALSE, col = C_NON, border = "white",
     main = "Distribution du poids de naissance", xlab = "Poids (g)", ylab = "Densité")
curve(dnorm(x, mean(df$bweight), sd(df$bweight)), add = TRUE, lwd = 2)
abline(v = 2500, col = C_SMK, lty = 2, lwd = 2)
legend("topleft", c("Loi normale ajustée", "Seuil 2 500 g"), col = c("black", C_SMK), lty = c(1, 2), bty = "n")
qqnorm(df$bweight, pch = 16, cex = .3, col = C_NON, main = "Q-Q plot (normalité)",
       xlab = "Quantiles théoriques", ylab = "Quantiles observés"); qqline(df$bweight, lwd = 2)
dev.off()

png_open("03_histogrammes_quanti.png", 2000, 900)
par(mfrow = c(2, 4))
for (v in quanti) hist(df[[v]], breaks = 30, col = C_NON, border = "white", main = labels_q[v],
                       xlab = "", ylab = "Effectif")
dev.off()

png_open("03_boxplots_quanti.png", 2000, 600)
par(mfrow = c(1, 4))
for (v in c("bweight", "mage", "medu", "nprenatal")) boxplot(df[[v]], col = "#cfe2f8", border = C_NON,
                                                             main = labels_q[v], outcol = C_SMK, outcex = .4)
dev.off()

bin_vars <- c(mbsmoke = "Fumeuse", mmarried = "Mariée", fbaby = "1er enfant", prenatal1 = "Visite T1",
              alcohol = "Alcool", mrace = "Mère blanche", mhisp = "Hispanique", foreign = "Née étranger",
              lbweight = "Poids < 2500 g")
shares <- sort(colMeans(df[names(bin_vars)]))
png_open("03_barres_binaires.png", 1200, 750)
par(mar = c(5, 9, 4, 2))
bp <- barplot(shares * 100, names.arg = bin_vars[names(shares)], horiz = TRUE, las = 1, col = C_NON,
              border = NA, xlim = c(0, 100), main = "Fréquence des caractéristiques binaires (%)",
              xlab = "% des naissances")
text(shares * 100 + 6, bp, sprintf("%.1f %%", shares * 100), cex = .8)
dev.off()

png_open("03_barres_tabac_prenatal.png", 1600, 600)
par(mfrow = c(1, 2))
barplot(table(df$smoke_cat), col = c(C_NON, C_SMK, C_SMK, C_SMK), border = NA,
        main = "Intensité du tabagisme maternel", ylab = "Effectif")
barplot(table(df$prenatal_cat), col = C_NON, border = NA, main = "Trimestre de la 1re visite prénatale",
        ylab = "Effectif")
dev.off()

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

# -----------------------------------------------------------------------------
# SECTION 4 — Corrélations entre variables explicatives
# -----------------------------------------------------------------------------
titre("SECTION 4 — CORRÉLATIONS ENTRE X")
xvars <- c("mbsmoke", "mage", "medu", "fage", "fedu", "nprenatal", "order", "mmarried", "fbaby",
           "prenatal1", "alcohol", "mrace", "mhisp", "foreign")
corr_p <- cor(df[xvars], use = "pairwise.complete.obs", method = "pearson")
corr_s <- cor(df[xvars], use = "pairwise.complete.obs", method = "spearman")
savetab(round(corr_p, 6), "04_correlation_pearson.csv")
savetab(round(corr_s, 6), "04_correlation_spearman.csv")

pairs <- do.call(rbind, combn(xvars, 2, simplify = FALSE, FUN = function(ab) {
  ct <- cor.test(df[[ab[1]]], df[[ab[2]]])
  data.frame(x1 = ab[1], x2 = ab[2], r = unname(ct$estimate), p_value = ct$p.value,
             n = sum(complete.cases(df[ab])))
}))
pairs <- pairs[order(-abs(pairs$r)), ]
savetab(pairs, "04_paires_correlations.csv", row.names = FALSE)
print(head(pairs, 12), digits = 4)

png_open("04_heatmap_correlations.png", 1500, 1300)
corrplot(corr_p, method = "color", type = "lower", addCoef.col = "black", number.cex = .6,
         tl.col = "black", tl.cex = .8, col = colorRampPalette(c("#2166ac", "#f7f7f7", "#b2182b"))(200),
         title = "Matrice de corrélation des variables explicatives (Pearson)", mar = c(0, 0, 2, 0))
dev.off()

vif_vars <- c("mbsmoke", "mage", "medu", "fage", "fedu", "nprenatal", "mmarried", "fbaby",
              "prenatal1", "alcohol", "mrace", "mhisp", "foreign")
vif_df <- na.omit(df[c("bweight", vif_vars)])
vif_val <- car::vif(lm(reformulate(vif_vars, "bweight"), data = vif_df))
savetab(data.frame(variable = names(vif_val), VIF = unname(vif_val)), "04_VIF.csv", row.names = FALSE)
print(round(vif_val, 3))
RESULTS$s4 <- list(top_pairs = head(pairs, 8), vif = as.list(round(vif_val, 3)))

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

# -----------------------------------------------------------------------------
# SECTION 5 — Lien statistique entre X et Y
# -----------------------------------------------------------------------------
titre("SECTION 5 — LIEN X / Y")
g0 <- df$bweight[df$mbsmoke == 0]; g1 <- df$bweight[df$mbsmoke == 1]
tt <- t.test(g1, g0, var.equal = FALSE)
mw <- wilcox.test(g1, g0)
diff <- mean(g1) - mean(g0)
cohen_d <- diff / sqrt(((length(g0) - 1) * var(g0) + (length(g1) - 1) * var(g1)) / (length(g0) + length(g1) - 2))
cat(sprintf("Poids moyen non-fumeuses %.1f, fumeuses %.1f, écart %.1f g\n", mean(g0), mean(g1), diff))
cat(sprintf("Welch t=%.3f, p=%.3g ; Mann-Whitney p=%.3g ; d de Cohen=%.3f\n", tt$statistic, tt$p.value,
            mw$p.value, cohen_d))

anova_res <- oneway.test(bweight ~ smoke_cat, data = df, var.equal = TRUE)
kw <- kruskal.test(bweight ~ smoke_cat, data = df)
means_dose <- do.call(rbind, tapply(df$bweight, df$smoke_cat, function(x)
  data.frame(count = length(x), mean = mean(x), median = median(x), std = sd(x))))
savetab(means_dose, "05_poids_par_intensite_tabac.csv")
print(round(means_dose, 1))
cat(sprintf("ANOVA F=%.2f p=%.3g ; Kruskal-Wallis H=%.2f p=%.3g\n", anova_res$statistic, anova_res$p.value,
            kw$statistic, kw$p.value))

ct <- table(df$smoker, df$lbweight)
chi <- chisq.test(ct)  # correction de Yates (identique à scipy pour un tableau 2x2)
lbw_rate <- tapply(df$lbweight, df$smoker, mean)
print(ct); cat(sprintf("Chi2=%.2f p=%.3g\n", chi$statistic, chi$p.value)); print(lbw_rate)

bivar <- rbind(
  do.call(rbind, lapply(c("mage", "medu", "fage", "fedu", "nprenatal", "order", "monthslb"), function(v) {
    p <- cor.test(df[[v]], df$bweight); s <- suppressWarnings(cor.test(df[[v]], df$bweight, method = "spearman"))
    data.frame(variable = v, mesure = "corrélation", valeur = unname(p$estimate), p_value = p$p.value,
               spearman_rho = unname(s$estimate), spearman_p = s$p.value, n = sum(!is.na(df[[v]])))
  })),
  do.call(rbind, lapply(c("mmarried", "fbaby", "prenatal1", "alcohol", "mrace", "mhisp", "foreign", "deadkids"),
    function(v) {
      a <- df$bweight[df[[v]] == 1]; b <- df$bweight[df[[v]] == 0]
      data.frame(variable = v, mesure = "écart moyen (1-0)", valeur = mean(a) - mean(b),
                 p_value = t.test(a, b)$p.value, spearman_rho = NA, spearman_p = NA, n = nrow(df))
    })))
savetab(bivar, "05_tests_bivaries_Y.csv", row.names = FALSE)
print(bivar, digits = 4)
RESULTS$s5 <- list(mean0 = mean(g0), mean1 = mean(g1), diff = diff, welch_t = unname(tt$statistic),
                   welch_p = tt$p.value, cohen_d = cohen_d, anova_F = unname(anova_res$statistic),
                   kw_H = unname(kw$statistic), dose_means = as.list(setNames(means_dose$mean, rownames(means_dose))),
                   chi2 = unname(chi$statistic), chi2_p = chi$p.value, lbw_rate = as.list(lbw_rate))

png_open("05_bweight_par_tabac.png", 1800, 700)
par(mfrow = c(1, 2))
boxplot(bweight ~ smoke_cat, data = df, col = c(C_NON, C_SMK, C_SMK, C_SMK), outcex = .3,
        main = "Poids de naissance selon l'intensité du tabagisme", xlab = "Cigarettes par jour", ylab = "Poids (g)")
points(1:4, means_dose$mean, pch = 18, cex = 2)
legend("topright", "Moyenne", pch = 18, bty = "n")
d0 <- density(g0); d1 <- density(g1)
plot(d0, col = C_NON, lwd = 2, ylim = range(0, d0$y, d1$y), main = "Densité du poids selon le statut tabagique",
     xlab = "Poids (g)", ylab = "Densité")
lines(d1, col = C_SMK, lwd = 2); abline(v = 2500, col = C_GREY, lty = 2)
legend("topright", c("Non-fumeuse", "Fumeuse"), col = c(C_NON, C_SMK), lwd = 2, bty = "n")
dev.off()

png_open("05_nuages_bweight_quanti.png", 2000, 650)
par(mfrow = c(1, 3))
for (v in c("mage", "medu", "nprenatal")) {
  sub <- na.omit(df[c(v, "bweight")])
  plot(jitter(sub[[v]], amount = .25), sub$bweight, pch = 16, cex = .3, col = adjustcolor(C_NON, .3),
       main = paste("Poids vs", tolower(labels_q[v])), xlab = labels_q[v], ylab = "Poids (g)")
  lines(lowess(sub[[v]], sub$bweight, f = .4), col = C_SMK, lwd = 2)
}
dev.off()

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

# -----------------------------------------------------------------------------
# SECTION 6 — Régression
# -----------------------------------------------------------------------------
titre("SECTION 6 — RÉGRESSIONS MCO")
d_m <- df[complete.cases(df[c("bweight", "mbsmoke", "mage", "medu", "mmarried", "fbaby", "prenatal1",
                              "nprenatal", "alcohol", "mrace", "mhisp", "foreign")]), ]
d_f <- d_m[complete.cases(d_m[c("fage", "fedu")]), ]
cat("Échantillon modèles 1-4 :", nrow(d_m), "; modèle 5 (avec père) :", nrow(d_f), "\n")

ctrl <- "mage + I(mage^2) + medu + mmarried + fbaby + prenatal1 + nprenatal + alcohol + mrace + mhisp + foreign"
formulas <- list(
  M1_simple = "bweight ~ mbsmoke",
  M2_mere_socio = "bweight ~ mbsmoke + mage + I(mage^2) + medu + mmarried",
  M3_complet = paste("bweight ~ mbsmoke +", ctrl),
  M4_dose = paste("bweight ~ factor(msmoke) +", ctrl),
  M5_pere = paste("bweight ~ mbsmoke +", ctrl, "+ fage + fedu"))
models <- lapply(names(formulas), function(k) lm(as.formula(formulas[[k]]), data = if (k == "M5_pere") d_f else d_m))
names(models) <- names(formulas)

coefs <- do.call(rbind, lapply(names(models), function(k) {
  m <- models[[k]]; so <- summary(m)$coefficients; sr <- rob(m)
  data.frame(modele = k, terme = rownames(so), coef = so[, 1], se_ols = so[, 2], p_ols = so[, 4],
             se_HC1 = sr[, 2], p_HC1 = sr[, 4])
}))
savetab(coefs, "06_coefficients_modeles.csv", row.names = FALSE)

fits <- do.call(rbind, lapply(names(models), function(k) {
  m <- models[[k]]; s <- summary(m)
  data.frame(modele = k, n = nobs(m), R2 = s$r.squared, R2_ajuste = s$adj.r.squared,
             F = unname(s$fstatistic[1]),
             p_F = unname(pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE)),
             AIC = AIC(m), BIC = BIC(m), RMSE = s$sigma)
}))
savetab(fits, "06_qualite_ajustement.csv", row.names = FALSE)
print(fits, digits = 5)
m3 <- models$M3_complet
m3r <- rob(m3)
print(summary(m3)); print(m3r)

m4 <- models$M4_dose
f_eq <- linearHypothesis(m4, c("factor(msmoke)1 = factor(msmoke)2", "factor(msmoke)2 = factor(msmoke)3"))
cat(sprintf("Test égalité des 3 intensités : F=%.3f p=%.4f\n", f_eq$F[2], f_eq$`Pr(>F)`[2]))
f_nest <- anova(models$M1_simple, m3)
cat(sprintf("Test F M3 vs M1 : F=%.2f p=%.3g\n", f_nest$F[2], f_nest$`Pr(>F)`[2]))
f_age <- linearHypothesis(m3, c("mage = 0", "I(mage^2) = 0"), vcov. = vcovHC(m3, type = "HC1"))
cat(sprintf("Test joint âge (mage, mage²) : F=%.3f p=%.4f\n", f_age$F[2], f_age$`Pr(>F)`[2]))

logit <- glm(as.formula(paste("lbweight ~ mbsmoke +", ctrl)), data = d_m, family = binomial)
lr <- coeftest(logit, vcov. = vcovHC(logit, type = "HC1"))
ci_l <- cbind(lr[, 1] - qnorm(.975) * lr[, 2], lr[, 1] + qnorm(.975) * lr[, 2])
or_tab <- data.frame(OR = exp(lr[, 1]), IC95_bas = exp(ci_l[, 1]), IC95_haut = exp(ci_l[, 2]), p = lr[, 4])
savetab(or_tab, "06_logit_faible_poids_OR.csv")
p_hat <- fitted(logit)
ame <- coef(logit)[-1] * mean(p_hat * (1 - p_hat))   # effets marginaux moyens (dérivée)
savetab(data.frame(dydx = ame), "06_logit_effets_marginaux.csv")
print(round(or_tab, 4))
cat(sprintf("Effet marginal moyen du tabac sur P(PFN) : %.4f\n", ame["mbsmoke"]))

RESULTS$s6 <- list(
  fits = fits,
  coef_smoke = lapply(models, function(m) { r <- rob(m)
    if ("mbsmoke" %in% rownames(r)) unname(r["mbsmoke", c(1, 2, 4)]) else c(NA, NA, NA) }),
  M3 = as.data.frame(m3r[, c(1, 2, 4)]),
  M4_dose = as.list(coef(m4)[grep("msmoke", names(coef(m4)))]),
  F_equal_dose = c(f_eq$F[2], f_eq$`Pr(>F)`[2]), F_age = c(f_age$F[2], f_age$`Pr(>F)`[2]),
  F_nested_M3_M1 = c(f_nest$F[2], f_nest$`Pr(>F)`[2]),
  logit_OR_smoke = or_tab["mbsmoke", "OR"], logit_OR_ci = unlist(or_tab["mbsmoke", 2:3]),
  AME_smoke = unname(ame["mbsmoke"]))

lab_terms <- c(mbsmoke = "Fumeuse", medu = "Études mère", mmarried = "Mariée", fbaby = "1er enfant",
               prenatal1 = "Visite T1", nprenatal = "Nb visites", alcohol = "Alcool", mrace = "Mère blanche",
               mhisp = "Hispanique", foreign = "Née étranger")
terms <- names(lab_terms)
est <- m3r[terms, 1]; se <- m3r[terms, 2]
png_open("06_coefficients_M3.png", 1300, 850)
par(mar = c(5, 9, 4, 2))
plot(est, seq_along(terms), xlim = range(est - 2 * se, est + 2 * se), pch = 16, col = C_NON, yaxt = "n",
     xlab = "Effet sur le poids (g)", ylab = "", main = "Modèle M3 : coefficients et IC 95 % (HC1)")
segments(est - 1.96 * se, seq_along(terms), est + 1.96 * se, seq_along(terms), col = C_NON, lwd = 2)
axis(2, seq_along(terms), lab_terms, las = 1); abline(v = 0)
dev.off()

ci4 <- confint(m4)[paste0("factor(msmoke)", 1:3), ]
dose <- data.frame(cat = c("1-5", "6-10", "11+"), coef = coef(m4)[paste0("factor(msmoke)", 1:3)],
                   lo = ci4[, 1], hi = ci4[, 2])
savetab(dose, "06_dose_reponse.csv", row.names = FALSE)
png_open("06_dose_reponse.png", 1100, 750)
plot(1:3, dose$coef, type = "b", pch = 16, col = C_SMK, lwd = 2, ylim = range(dose$lo, dose$hi, 0), xaxt = "n",
     xlab = "Cigarettes par jour", ylab = "Écart de poids ajusté (g)",
     main = "Effet estimé selon l'intensité (réf. : non-fumeuse)")
arrows(1:3, dose$lo, 1:3, dose$hi, angle = 90, code = 3, length = .05, col = C_SMK)
axis(1, 1:3, dose$cat); abline(h = 0)
dev.off()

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
# Note R : AIC(lm) de R vaut l'AIC de statsmodels + 2 (R compte la variance
# résiduelle comme paramètre) ; le classement des modèles est identique.
# Dose-réponse (M4) : 1-5 cig/j : -131,2 g ; 6-10 : -222,8 g ; 11+ : -299,9 g
# (tous p < 0,001). L'égalité des trois effets est rejetée (F = 5,83, p = 0,003) :
# l'effet augmente avec la consommation, argument fort en faveur d'un lien causal.
# Faible poids (logit) : odds-ratio du tabac = 1,96 (IC 95 % [1,45 ; 2,65],
# p < 0,001) ; effet marginal moyen = +3,5 points de probabilité de faible poids
# (par rapport à un taux de base de 6 %).
# Figures : 06_coefficients_M3, 06_dose_reponse.
# ---------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# SECTION 7 — Biais statistiques et diagnostics
# -----------------------------------------------------------------------------
titre("SECTION 7 — BIAIS ET DIAGNOSTICS")
bp_t <- bptest(m3)                                  # Breusch-Pagan studentisé (Koenker)
X <- model.matrix(m3)[, -1]
prods <- do.call(cbind, lapply(seq_len(ncol(X)), function(i) X[, i:ncol(X), drop = FALSE] * X[, i]))
Wm <- cbind(X, prods); Wm <- Wm[, apply(Wm, 2, var) > 0, drop = FALSE]
Wm <- Wm[, !duplicated(t(round(Wm, 10))), drop = FALSE]
aux <- lm(residuals(m3)^2 ~ Wm)
white_LM <- nobs(m3) * summary(aux)$r.squared
white_df <- aux$rank - 1
white_p <- pchisq(white_LM, white_df, lower.tail = FALSE)
reset_t <- resettest(m3, power = 2:3, type = "fitted")
jb_r <- jb_test(residuals(m3))
cat(sprintf("Breusch-Pagan LM=%.2f p=%.3g ; White LM=%.2f (df=%d) p=%.3g\n", bp_t$statistic, bp_t$p.value,
            white_LM, white_df, white_p))
cat(sprintf("RESET F=%.3f p=%.4f ; JB résidus=%.1f p=%.3g\n", reset_t$statistic, reset_t$p.value, jb_r[1], jb_r[2]))

cooks <- cooks.distance(m3); lev <- hatvalues(m3); stud <- rstudent(m3)
n <- nobs(m3); k_par <- length(coef(m3))
thr_cook <- 4 / n
n_cook <- sum(cooks > thr_cook); n_stud <- sum(abs(stud) > 3); n_lev <- sum(lev > 2 * k_par / n)
cat("Cook > 4/n :", n_cook, "; |rés. studentisé| > 3 :", n_stud, "; levier > 2k/n :", n_lev, "\n")

m3_noinf <- lm(formula(m3), data = d_m[cooks <= thr_cook, ])
rlm_fit <- rlm(formula(m3), data = d_m, psi = psi.huber, k = 1.345)
qs <- c(.1, .25, .5, .75, .9)
qr_fits <- lapply(qs, function(q) rq(formula(m3), tau = q, data = d_m))
qr_se <- sapply(qr_fits, function(f) summary(f, se = "nid")$coefficients["mbsmoke", 2])
m3_nonpren <- lm(as.formula(sub(" \\+ nprenatal", "", formulas$M3_complet)), data = d_m)

covs <- "mmarried + prenatal1 + fbaby + medu + mage + I(mage^2) + alcohol + mrace + mhisp + foreign"
po <- sapply(0:1, function(s) mean(predict(lm(as.formula(paste("bweight ~", covs)), data = d_m[d_m$mbsmoke == s, ]),
                                           newdata = d_m)))
ra_ate <- po[2] - po[1]
ps <- fitted(glm(as.formula(paste("mbsmoke ~", covs)), data = d_m, family = binomial))
w <- ifelse(d_m$mbsmoke == 1, 1 / ps, 1 / (1 - ps))
ipw_ate <- sum(w * d_m$mbsmoke * d_m$bweight) / sum(w * d_m$mbsmoke) -
  sum(w * (1 - d_m$mbsmoke) * d_m$bweight) / sum(w * (1 - d_m$mbsmoke))
cat(sprintf("ATE ajustement par régression : %.2f g ; ATE IPW : %.2f g\n", ra_ate, ipw_ate))

rr <- function(m) rob(m)["mbsmoke", 1:2]
robust_tab <- rbind(
  data.frame(specification = "M1 simple (sans contrôle)", t(rr(models$M1_simple)), n = nobs(models$M1_simple)),
  data.frame(specification = "M2 socio-démographique", t(rr(models$M2_mere_socio)), n = nobs(models$M2_mere_socio)),
  data.frame(specification = "M3 complet", t(rr(m3)), n = nobs(m3)),
  data.frame(specification = "M3 sans nprenatal", t(rr(m3_nonpren)), n = nobs(m3_nonpren)),
  data.frame(specification = "M5 + caractéristiques du père", t(rr(models$M5_pere)), n = nobs(models$M5_pere)),
  data.frame(specification = "M3 sans obs. influentes (Cook>4/n)", t(rr(m3_noinf)), n = nobs(m3_noinf)),
  data.frame(specification = "M3 régression robuste (Huber)", t(setNames(summary(rlm_fit)$coefficients["mbsmoke", 1:2], c("Estimate", "Std. Error"))),
             n = nrow(d_m)))
names(robust_tab)[2:3] <- c("effet_tabac", "se")
robust_tab <- rbind(robust_tab,
  data.frame(specification = paste0("M3 régression quantile q=", qs),
             effet_tabac = sapply(qr_fits, function(f) coef(f)["mbsmoke"]), se = qr_se, n = nrow(d_m)),
  data.frame(specification = c("ATE ajustement par régression", "ATE pondération IPW"),
             effet_tabac = c(ra_ate, ipw_ate), se = NA, n = nrow(d_m)))
rownames(robust_tab) <- NULL
savetab(robust_tab, "07_robustesse_effet_tabac.csv", row.names = FALSE)
print(robust_tab, digits = 5)

diag_tab <- data.frame(test = c("Breusch-Pagan", "White", "RESET (puissances 2-3)", "Jarque-Bera résidus"),
                       statistique = c(bp_t$statistic, white_LM, reset_t$statistic, jb_r[1]),
                       p_value = c(bp_t$p.value, white_p, reset_t$p.value, jb_r[2]))
savetab(diag_tab, "07_tests_diagnostics.csv", row.names = FALSE)
ovb_vars <- c("medu", "mmarried", "prenatal1", "nprenatal", "alcohol", "mage")
ovb <- data.frame(corr_avec_tabac = sapply(ovb_vars, function(v) cor(d_m[[v]], d_m$mbsmoke)),
                  coef_dans_M3 = coef(m3)[ovb_vars])
savetab(ovb, "07_biais_variable_omise.csv")
print(round(ovb, 4))
RESULTS$s7 <- list(BP = c(unname(bp_t$statistic), bp_t$p.value), White = c(white_LM, white_p),
                   RESET = c(unname(reset_t$statistic), reset_t$p.value), JB_resid = unname(jb_r),
                   n_cook = n_cook, n_stud3 = n_stud, n_lev = n_lev, robust = robust_tab,
                   RA_ATE = ra_ate, IPW_ATE = ipw_ate)

png_open("07_diagnostics_residus.png", 2100, 650)
par(mfrow = c(1, 3))
plot(fitted(m3), residuals(m3), pch = 16, cex = .3, col = adjustcolor(C_NON, .4),
     main = "Résidus vs valeurs ajustées", xlab = "Valeurs ajustées (g)", ylab = "Résidus (g)"); abline(h = 0)
qqnorm(residuals(m3), pch = 16, cex = .3, col = C_NON, main = "Q-Q plot des résidus",
       xlab = "Quantiles théoriques", ylab = "Quantiles des résidus"); qqline(residuals(m3))
plot(lev, stud, pch = 16, cex = .4, col = ifelse(cooks > thr_cook, C_SMK, adjustcolor(C_NON, .4)),
     main = "Levier vs résidus studentisés", xlab = "Levier h_ii", ylab = "Résidu studentisé")
abline(h = c(-3, 3), lty = 2, col = C_GREY)
legend("topright", paste0("Cook > 4/n (", n_cook, ")"), pch = 16, col = C_SMK, bty = "n")
dev.off()

qcoef <- sapply(qr_fits, function(f) coef(f)["mbsmoke"])
png_open("07_regression_quantile.png", 1100, 700)
plot(qs, qcoef, type = "b", pch = 16, col = C_SMK, lwd = 2, ylim = range(qcoef - 2 * qr_se, qcoef + 2 * qr_se),
     xlab = "Quantile du poids", ylab = "Effet du tabac (g)", main = "Effet du tabac le long de la distribution du poids")
arrows(qs, qcoef - 1.96 * qr_se, qs, qcoef + 1.96 * qr_se, angle = 90, code = 3, length = .04, col = C_SMK)
abline(h = coef(m3)["mbsmoke"], col = C_NON, lty = 2)
legend("bottomleft", c("Régression quantile (IC 95 %)", "MCO"), col = c(C_SMK, C_NON), lty = c(1, 2), bty = "n")
dev.off()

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
# 5) Hétérogénéité le long de la distribution (régression quantile) : -257,6 g au
#    10e centile, -222,2 g (25e), -215,4 g (médiane), -231,0 g (75e), -265,0 g
#    (90e) [Python/statsmodels : -257,9 g au 10e centile ; solutions non uniques
#    du programme linéaire ; erreurs-types quantreg « nid »]. L'effet est
#    significatif partout et plus fort dans la queue basse,
#    là où se situent les bébés les plus vulnérables.
# Conclusion : l'effet négatif du tabac (entre -215 et -265 g selon les
# spécifications) est robuste ; la causalité n'est pas démontrée au sens strict
# (données observationnelles), mais la stabilité de l'estimation, la
# dose-réponse et la cohérence avec la littérature médicale la rendent très
# plausible.
# Figures : 07_diagnostics_residus, 07_regression_quantile, 07_robustesse.
# ---------------------------------------------------------------------------

# -----------------------------------------------------------------------------
# SECTION 8 — Analyse par groupes
# -----------------------------------------------------------------------------
titre("SECTION 8 — ANALYSE PAR GROUPES")
d_m$edu_grp <- factor(ifelse(d_m$medu > 12, "Études > 12 ans", "Études <= 12 ans"))
d_m$mage_cat <- cut(d_m$mage, c(0, 19, 34, 99), labels = c("<20 ans", "20-34 ans", "35+ ans"))
grp_defs <- list(
  "Statut marital" = list(var = "mmarried", labs = c("1" = "Mariée", "0" = "Non mariée")),
  "Origine" = list(var = "mrace", labs = c("1" = "Blanche", "0" = "Non blanche")),
  "Rang" = list(var = "fbaby", labs = c("1" = "Premier enfant", "0" = "Enfant de rang 2+")),
  "Éducation" = list(var = "edu_grp", labs = c("Études <= 12 ans" = "Études <= 12 ans", "Études > 12 ans" = "Études > 12 ans")),
  "Âge" = list(var = "mage_cat", labs = c("<20 ans" = "<20 ans", "20-34 ans" = "20-34 ans", "35+ ans" = "35+ ans")))
grp_rows <- list(); inter_rows <- list()
for (gname in names(grp_defs)) {
  v <- grp_defs[[gname]]$var; labs <- grp_defs[[gname]]$labs
  f_g <- formulas$M3_complet
  if (v %in% c("mmarried", "mrace", "fbaby")) f_g <- sub(paste0(" \\+ ", v), "", f_g)
  if (v == "mage_cat") f_g <- sub("mage \\+ I\\(mage\\^2\\)", "mage", f_g)
  for (val in names(labs)) {
    sub_d <- d_m[as.character(d_m[[v]]) == val, ]
    m <- lm(as.formula(f_g), data = sub_d); r <- rob(m)
    grp_rows[[length(grp_rows) + 1]] <- data.frame(
      critere = gname, groupe = labs[[val]], n = nrow(sub_d), part_fumeuses = mean(sub_d$mbsmoke),
      poids_moyen = mean(sub_d$bweight), effet_tabac = r["mbsmoke", 1], se_HC1 = r["mbsmoke", 2],
      p_value = r["mbsmoke", 4], IC95_bas = r["mbsmoke", 1] - qnorm(.975) * r["mbsmoke", 2],
      IC95_haut = r["mbsmoke", 1] + qnorm(.975) * r["mbsmoke", 2], R2 = summary(m)$r.squared)
  }
  term <- if (v %in% c("edu_grp", "mage_cat")) paste0(v, " + mbsmoke:", v) else paste0("mbsmoke:", v)
  mi <- lm(as.formula(paste(formulas$M3_complet, "+", term)), data = d_m)
  it <- grep("^mbsmoke:", names(coef(mi)), value = TRUE)
  wt <- linearHypothesis(mi, paste(it, "= 0"), vcov. = vcovHC(mi, type = "HC1"))
  inter_rows[[length(inter_rows) + 1]] <- data.frame(critere = gname, termes_interaction = paste(it, collapse = ", "),
                                                     Wald_F = wt$F[2], p_value = wt$`Pr(>F)`[2])
}
grp <- do.call(rbind, grp_rows); inter <- do.call(rbind, inter_rows)
savetab(grp, "08_effet_tabac_par_groupe.csv", row.names = FALSE)
savetab(inter, "08_tests_interaction.csv", row.names = FALSE)
print(grp, digits = 4); print(inter, digits = 4)

f_chow <- as.formula(sub(" \\+ mmarried", "", formulas$M3_complet))
rss_p <- sum(residuals(lm(f_chow, data = d_m))^2)
fits_g <- lapply(0:1, function(s) lm(f_chow, data = d_m[d_m$mmarried == s, ]))
k_c <- length(coef(fits_g[[1]]))
rss_u <- sum(sapply(fits_g, function(m) sum(residuals(m)^2)))
chow_F <- ((rss_p - rss_u) / k_c) / (rss_u / (nrow(d_m) - 2 * k_c))
chow_p <- pf(chow_F, k_c, nrow(d_m) - 2 * k_c, lower.tail = FALSE)
cat(sprintf("Test de Chow (mariée vs non mariée) : F=%.3f p=%.4f\n", chow_F, chow_p))
RESULTS$s8 <- list(groups = grp, interactions = inter, chow = c(chow_F, chow_p))

gp <- grp[nrow(grp):1, ]
png_open("08_effet_par_groupe.png", 1400, 950)
par(mar = c(5, 15, 4, 2))
plot(gp$effet_tabac, seq_len(nrow(gp)), xlim = range(gp$IC95_bas, gp$IC95_haut, 0), pch = 16, col = C_SMK,
     yaxt = "n", ylab = "", xlab = "Effet estimé (g)", main = "Effet du tabac par sous-groupe (M3, IC 95 % HC1)")
segments(gp$IC95_bas, seq_len(nrow(gp)), gp$IC95_haut, seq_len(nrow(gp)), col = C_SMK, lwd = 2)
axis(2, seq_len(nrow(gp)), paste0(gp$critere, " : ", gp$groupe, " (n=", gp$n, ")"), las = 1, cex.axis = .7)
abline(v = coef(m3)["mbsmoke"], lty = 2, col = C_NON); abline(v = 0)
dev.off()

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

# -----------------------------------------------------------------------------
# SECTION 9 — ACP sur les variables quantitatives
# -----------------------------------------------------------------------------
titre("SECTION 9 — ACP")
pca_vars <- c("bweight", "mage", "medu", "fage", "fedu", "nprenatal", "order")
d_pca <- df[complete.cases(df[pca_vars]), ]
res_pca <- PCA(d_pca[pca_vars], scale.unit = TRUE, ncp = 7, graph = FALSE)
eig_tab <- as.data.frame(res_pca$eig)
names(eig_tab) <- c("valeur_propre", "pct_variance", "pct_cumule")
savetab(eig_tab, "09_ACP_valeurs_propres.csv")
cat("n ACP =", nrow(d_pca), "\n"); print(round(eig_tab, 3))
load_tab <- res_pca$var$coord
# Convention de signe (identique en Python) : la variable la plus liée à chaque axe a une corrélation positive
sgn <- apply(load_tab, 2, function(col) sign(col[which.max(abs(col))]))
load_tab <- sweep(load_tab, 2, sgn, `*`)
savetab(round(load_tab, 6), "09_ACP_correlations_variables.csv")
savetab(round(res_pca$var$cos2, 6), "09_ACP_cos2_variables.csv")
savetab(round(res_pca$var$contrib, 6), "09_ACP_contributions_variables.csv")
print(round(load_tab[, 1:3], 3)); print(round(res_pca$var$contrib[, 1:3], 2))
RESULTS$s9 <- list(n = nrow(d_pca), eig = eig_tab$valeur_propre, pct = eig_tab$pct_variance,
                   kaiser = sum(eig_tab$valeur_propre > 1), loadings = load_tab[, 1:3],
                   contrib = res_pca$var$contrib[, 1:3])

png_open("09_ACP_eboulis.png", 1100, 700)
print(fviz_eig(res_pca, addlabels = TRUE, barfill = C_NON, barcolor = C_NON,
               main = "Éboulis des valeurs propres (% de variance)") +
        ggplot2::geom_hline(yintercept = 100 / length(pca_vars), linetype = 2, colour = C_SMK))
dev.off()
png_open("09_ACP_cercle_CP1_CP2.png", 1000, 1000)
print(fviz_pca_var(res_pca, axes = c(1, 2), col.var = "contrib", repel = TRUE,
                   gradient.cols = c("#9ecae1", "#2171b5", "#08306b"), title = "Cercle des corrélations (CP1 - CP2)"))
dev.off()
png_open("09_ACP_cercle_CP1_CP3.png", 1000, 1000)
print(fviz_pca_var(res_pca, axes = c(1, 3), col.var = "contrib", repel = TRUE,
                   gradient.cols = c("#9ecae1", "#2171b5", "#08306b"), title = "Cercle des corrélations (CP1 - CP3)"))
dev.off()
png_open("09_ACP_individus.png", 1200, 1000)
print(fviz_pca_ind(res_pca, geom = "point", habillage = factor(d_pca$smoker), palette = c(C_NON, C_SMK),
                   addEllipses = TRUE, alpha.ind = .3, pointsize = .6, title = "Individus sur le premier plan factoriel"))
dev.off()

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

# -----------------------------------------------------------------------------
# SECTION 10 — Discussion des résultats
# -----------------------------------------------------------------------------
titre("SECTION 10 — SYNTHÈSE")
print(robust_tab[, c("specification", "effet_tabac", "se")], digits = 4)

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

# -----------------------------------------------------------------------------
# SECTION 11 — ACM sur les variables qualitatives
# -----------------------------------------------------------------------------
titre("SECTION 11 — ACM")
yn <- function(x) factor(ifelse(x == 1, "oui", "non"), levels = c("non", "oui"))
d_mca <- data.frame(Tabac = df$smoke_cat, Mariée = yn(df$mmarried), Blanche = yn(df$mrace),
                    Hisp = yn(df$mhisp), Étranger = yn(df$foreign), Alcool = yn(df$alcohol),
                    `1erEnf` = yn(df$fbaby), Prénatal = df$prenatal_cat, PFN = yn(df$lbweight),
                    Études = df$medu_cat, Âge = df$mage_cat, check.names = FALSE)
d_mca <- d_mca[complete.cases(d_mca), ]
# Libellés de modalités « Variable_modalité » (comme en Python)
for (v in names(d_mca)) d_mca[[v]] <- factor(paste0(v, "_", d_mca[[v]]),
                                            levels = paste0(v, "_", levels(droplevels(d_mca[[v]]))))
Q <- ncol(d_mca); K <- sum(sapply(d_mca, nlevels))
res_mca <- MCA(d_mca, ncp = K - Q, graph = FALSE)
eig_mca <- res_mca$eig[, 1]
mca_tab <- data.frame(valeur_propre = eig_mca, pct_inertie = res_mca$eig[, 2], pct_cumule = res_mca$eig[, 3])
bz <- ifelse(eig_mca > 1 / Q, (Q / (Q - 1) * (eig_mca - 1 / Q))^2, 0)
mca_tab$benzecri_pct <- bz / sum(bz) * 100
savetab(mca_tab, "11_ACM_valeurs_propres.csv")
cat("n ACM =", nrow(d_mca), "; Q =", Q, "; K =", K, "; inertie totale =", round((K - Q) / Q, 4), "\n")
print(round(head(mca_tab, 8), 4))

coord <- res_mca$var$coord[, 1:3]; contrib <- res_mca$var$contrib[, 1:3]; cos2 <- res_mca$var$cos2[, 1:3]
# Convention de signe (identique en Python) : la modalité qui contribue le plus à chaque dimension est positive
for (j in 1:3) { a <- which.max(contrib[, j]); if (coord[a, j] < 0) coord[, j] <- -coord[, j] }
colnames(coord) <- colnames(contrib) <- colnames(cos2) <- c("Dim1", "Dim2", "Dim3")
mca_cat <- data.frame(coord_ = coord, contrib_ = contrib, cos2_ = cos2)
savetab(round(mca_cat, 6), "11_ACM_modalites.csv")
print(round(mca_cat[order(-mca_cat$contrib_.Dim1), ][1:12, ], 3))
eta2 <- res_mca$var$eta2[, 1:2]
savetab(round(eta2, 6), "11_ACM_eta2_variables.csv")
print(round(eta2, 3))
RESULTS$s11 <- list(n = nrow(d_mca), Q = Q, K = K, eig = head(eig_mca, 6), pct = head(res_mca$eig[, 2], 6),
                    benzecri = head(mca_tab$benzecri_pct, 4),
                    top_contrib_dim1 = head(sort(contrib[, 1], decreasing = TRUE), 8),
                    top_contrib_dim2 = head(sort(contrib[, 2], decreasing = TRUE), 8),
                    coord = coord, eta2 = eta2)

png_open("11_ACM_eboulis.png", 1100, 650)
print(fviz_screeplot(res_mca, addlabels = TRUE, barfill = C_NON, barcolor = C_NON, ncp = 10,
                     main = "ACM : part d'inertie des 10 premières dimensions"))
dev.off()
grp_col <- factor(ifelse(grepl("^Tabac", rownames(res_mca$var$coord)), "Tabac",
                  ifelse(grepl("^PFN", rownames(res_mca$var$coord)), "Faible poids", "Autres")),
                  levels = c("Autres", "Faible poids", "Tabac"))
png_open("11_ACM_modalites.png", 1500, 1200)
print(fviz_mca_var(res_mca, repel = TRUE, col.var = grp_col, palette = c(C_NON, "black", C_SMK),
                   title = "ACM : carte des modalités (Dim1 - Dim2)"))
dev.off()
png_open("11_ACM_eta2_variables.png", 1100, 1000)
print(fviz_mca_var(res_mca, choice = "mca.cor", repel = TRUE, col.var = C_NON,
                   title = "ACM : rapport de corrélation η² des variables"))
dev.off()
png_open("11_ACM_contributions_dim1.png", 1200, 800)
print(fviz_contrib(res_mca, choice = "var", axes = 1, top = 12, fill = C_NON, color = C_NON,
                   title = "ACM : contributions des modalités à Dim1 (%)"))
dev.off()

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

write_json(RESULTS, file.path(TAB, "results_R.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
cat("\nTerminé. Figures :", length(list.files(FIG)), "; tableaux :", length(list.files(TAB)), "\n")
