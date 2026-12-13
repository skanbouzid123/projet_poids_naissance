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
#  Les réponses détaillées aux questions du professeur figurent dans le rapport
#  (project_report.pdf) ; une ligne « RÉPONSE » résume chaque section du code.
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

# RÉPONSE (audit) : 4 642 obs. x 23 var. ; zéros impossibles (fage, fedu, medu, order, monthslb) et 12 nprenatal incohérents recodés en NA ; valeurs extrêmes conservées.

# -----------------------------------------------------------------------------
# SECTION 1 — Présentation du thème et de la base de données
# -----------------------------------------------------------------------------
titre("SECTION 1 — PRÉSENTATION")
cat("Observations :", nrow(df), "; variables :", ncol(raw), "\n")
cat(sprintf("Part de mères fumeuses : %.4f\nPoids moyen : %.1f g\n", mean(df$mbsmoke), mean(df$bweight)))
RESULTS$s1 <- list(share_smokers = mean(df$mbsmoke), mean_bw = mean(df$bweight))

# RÉPONSE (section 1) : cattaneo2 (Cattaneo 2010) : 4 642 naissances uniques en Pennsylvanie ; 18,6 % de fumeuses, poids moyen 3 362 g.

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

# RÉPONSE (section 2) : Y = bweight (g) ; X principale = mbsmoke / msmoke ; H1 : tabac -> poids plus faible, effet croissant avec l'intensité.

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

# RÉPONSE (section 3) : bweight asymétrique à gauche (normalité rejetée, sans gravité vu n) ; 6,0 % < 2 500 g ; mères surtout blanches, mariées, suivies tôt.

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

# RÉPONSE (section 4) : corrélations notables (âges r = 0,76 ; études r = 0,66) mais tous les VIF < 3 : pas de multicollinéarité gênante.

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

# RÉPONSE (section 5) : écart brut fumeuses / non-fumeuses = -275 g (Welch p < 0,001), poids décroissant avec l'intensité du tabac.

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

# RÉPONSE (section 6) : M3 (référence) : tabac = -229,5 g, IC 95 % [-273,8 ; -185,2], p < 0,001, R² = 0,113 ; dose-réponse -131 / -223 / -300 g ; OR logit = 1,96.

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

# RÉPONSE (section 7) : effet stable entre -215 et -265 g (contrôles, IPW, Huber, quantiles) ; hétéroscédasticité -> erreurs-types HC1 ; nprenatal endogène.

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

# RÉPONSE (section 8) : effet présent dans tous les groupes, plus fort pour les mères plus âgées, les rangs >= 2 et les mères blanches.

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

# RÉPONSE (section 9) : 3 axes (73,4 %) : CP1 maturité / capital socio-éco., CP2 rang vs suivi, CP3 poids / visites ; fumeuses plus jeunes et moins diplômées.

# -----------------------------------------------------------------------------
# SECTION 10 — Discussion des résultats
# -----------------------------------------------------------------------------
titre("SECTION 10 — SYNTHÈSE")
print(robust_tab[, c("specification", "effet_tabac", "se")], digits = 4)

# RÉPONSE (section 10) : tabac ≈ -230 g, dose-dépendant et robuste ; limites : données observationnelles, gestation absente ; cibler l'aide au sevrage.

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

# RÉPONSE (section 11) : Dim1 = précarité sociale, Dim2 = origine ; tabac et faible poids du côté précarité (confusion sociale).

write_json(RESULTS, file.path(TAB, "results_R.json"), auto_unbox = TRUE, digits = 8, pretty = TRUE)
cat("\nTerminé. Figures :", length(list.files(FIG)), "; tableaux :", length(list.files(TAB)), "\n")
