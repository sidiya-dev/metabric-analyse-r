# =============================================================================
# Projet individuel - Introduction à R - Master 1 Bioinformatique
# Auteur : Mohamed Mahmoud
# Analyse descriptive de la cohorte METABRIC (cancer du sein)
#
# Exécution : placer le répertoire de travail dans le dossier du projet, puis
#             source("analyse_metabric.R", echo = TRUE, encoding = "UTF-8")
# Les lignes "## ---- nom ----" délimitent les blocs repris par le rapport
# rapport_metabric.Rmd : le script et le rapport utilisent donc le même code.
# =============================================================================

## ---- packages ----
library(dplyr)     # manipulation des données
library(tidyr)     # passage du format large au format long
library(ggplot2)   # graphiques
set.seed(2026)     # graine fixe, par précaution (reproductibilité)
theme_set(theme_minimal(base_size = 11))

# ---- 1-2. IMPORTATION ET EXPLORATION ----------------------------------------

## ---- importation ----
fichier <- "donnees/METABRIC_RNA_Mutation.csv"      # chemin relatif
# Les cellules vides sont déclarées comme valeurs manquantes (NA)
brut <- read.csv(fichier, na.strings = c("", "NA"))
class(brut)                                         # data frame
dim(brut)                                           # lignes, colonnes

## ---- selection ----
# Gènes étudiés, rangés dans une liste selon leur rôle biologique
genes <- list(
  luminal       = c("gata3", "bcl2", "ccnd1", "igf1r"),
  her2          = c("erbb2"),
  basal         = c("egfr", "ccne1", "notch1"),
  proliferation = c("aurka", "ccnb1", "chek1", "e2f2")
)
tous_genes <- unlist(genes, use.names = FALSE)

# Sélection et renommage des variables utiles
donnees <- brut |>
  select(
    id            = patient_id,
    age           = age_at_diagnosis,
    type_cancer   = cancer_type,
    sous_type     = pam50_._claudin.low_subtype,
    er_ihc        = er_status_measured_by_ihc,
    er            = er_status,
    her2          = her2_status,
    grade         = neoplasm_histologic_grade,
    stade         = tumor_stage,
    taille_mm     = tumor_size,
    ganglions     = lymph_nodes_examined_positive,
    mutations     = mutation_count,
    npi_fourni    = nottingham_prognostic_index,
    suivi_mois    = overall_survival_months,
    vivant        = overall_survival,
    all_of(tous_genes)
  )
dim(donnees)

## ---- exploration ----
str(donnees[, 1:15], vec.len = 2)
head(donnees[, c("id", "age", "sous_type", "er", "grade", "taille_mm",
                 "ganglions", "gata3")])
summary(donnees[, c("age", "grade", "taille_mm", "ganglions",
                    "npi_fourni", "suivi_mois")])

# ---- 3. STRUCTURES DE DONNÉES ET PROGRAMMATION ------------------------------

## ---- vecteurs ----
ages <- donnees$age                      # vecteur numérique
ages[1:5]                                # indexation par position
length(ages[ages < 40])                  # indexation logique

# Matrice : une ligne par gène, une colonne par patiente
mat_expr <- t(as.matrix(donnees[, tous_genes]))
colnames(mat_expr) <- paste0("P", donnees$id)
dim(mat_expr)
round(mat_expr[1:3, 1:4], 2)

# Facteur ordonné : le grade est une catégorie, pas une mesure
grade_f <- factor(donnees$grade, levels = 1:3, ordered = TRUE)
levels(grade_f)
table(grade_f, useNA = "ifany")

# Liste : accès à un élément par son nom
genes$proliferation

## ---- fonctions ----
# Fonction 1 : toutes les statistiques descriptives demandées
resumer_quanti <- function(x) {
  if (!is.numeric(x)) stop("La variable doit être numérique.")
  q <- quantile(x, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
  data.frame(
    n = sum(!is.na(x)), moyenne = mean(x, na.rm = TRUE),
    mediane = median(x, na.rm = TRUE), variance = var(x, na.rm = TRUE),
    ecart_type = sd(x, na.rm = TRUE), min = min(x, na.rm = TRUE),
    Q1 = q[1], Q3 = q[2], max = max(x, na.rm = TRUE)
  )
}

# Fonction 2 : effectifs, fréquences et pourcentages
resumer_quali <- function(x) {
  effectif <- table(x)                   # les NA sont exclus
  frequence <- as.numeric(prop.table(effectif))
  data.frame(modalite = names(effectif), effectif = as.integer(effectif),
             frequence = round(frequence, 3),
             pourcentage = round(100 * frequence, 1))
}

# Fonction 3 : indice pronostique de Nottingham (NPI)
# NPI = 0,2 x taille (cm) + grade (1-3) + score ganglionnaire (1-3)
# Score ganglionnaire : 1 si 0 ganglion, 2 si 1 à 3, 3 si 4 ou plus
calculer_npi <- function(taille_mm, grade, ganglions) {
  score <- ifelse(ganglions == 0, 1, ifelse(ganglions <= 3, 2, 3))
  0.2 * (taille_mm / 10) + grade + score
}
calculer_npi(taille_mm = 20, grade = 2, ganglions = 0)   # attendu : 3,4

## ---- boucle ----
# Boucle + conditions : diagnostic automatique de chaque variable quantitative
variables <- c("age", "taille_mm", "ganglions", "mutations", "suivi_mois")
diagnostic <- list()
for (v in variables) {
  x <- donnees[[v]]
  q <- quantile(x, c(0.25, 0.75), na.rm = TRUE, names = FALSE)
  iqr <- q[2] - q[1]
  extremes <- sum(x < q[1] - 1.5 * iqr | x > q[2] + 1.5 * iqr, na.rm = TRUE)
  part <- 100 * extremes / sum(!is.na(x))
  if (part == 0) {
    avis <- "aucune valeur extrême"
  } else if (part < 5) {
    avis <- "peu de valeurs extrêmes"
  } else {
    avis <- "distribution très étalée"
  }
  diagnostic[[v]] <- data.frame(variable = v, manquants = sum(is.na(x)),
                                extremes = extremes, avis = avis)
}
diagnostic <- do.call(rbind, diagnostic)
rownames(diagnostic) <- NULL
diagnostic

# ---- 4. NETTOYAGE ET PRÉPARATION --------------------------------------------

## ---- manquants ----
manquants <- donnees |>
  summarise(across(everything(), ~ sum(is.na(.x)))) |>
  pivot_longer(everything(), names_to = "variable", values_to = "nb_na") |>
  filter(nb_na > 0) |>
  mutate(pourcentage = round(100 * nb_na / nrow(donnees), 1)) |>
  arrange(desc(nb_na))
manquants

## ---- doublons ----
sum(duplicated(brut))                    # lignes entièrement identiques
sum(duplicated(brut$patient_id))         # identifiants répétés
sum(duplicated(brut[, -1]))              # mêmes données, identifiant différent

## ---- incoherences ----
table(donnees$type_cancer)               # un seul sarcome
table(donnees$er_ihc, useNA = "ifany")   # faute de frappe : "Positve"
table(donnees$sous_type)                 # "NC" = non classé

## ---- verif_npi ----
# Le NPI fourni correspond-il à la formule officielle ?
score_gg <- with(donnees, ifelse(ganglions == 0, 1,
                                 ifelse(ganglions <= 3, 2, 3)))
base <- donnees$grade + score_gg
ecart_officiel <- donnees$npi_fourni - (base + 0.02 * donnees$taille_mm)
ecart_div10 <- donnees$npi_fourni - (base + 0.002 * donnees$taille_mm)
npi_test <- c(
  verifiables = sum(!is.na(ecart_officiel)),
  formule_officielle = sum(abs(ecart_officiel) < 0.0015, na.rm = TRUE),
  taille_divisee_par_10 = sum(abs(ecart_div10) < 0.0015, na.rm = TRUE)
)
npi_test
# Quand le grade manque, quelle valeur de grade le NPI fourni suppose-t-il ?
sans_grade <- is.na(donnees$grade)
grade_suppose <- with(donnees[sans_grade, ],
                      round(npi_fourni - score_gg[sans_grade] -
                              0.002 * taille_mm))
table(grade_suppose, useNA = "ifany")

## ---- nettoyage ----
propre <- donnees |>
  filter(type_cancer == "Breast Cancer") |>          # retire le sarcome
  mutate(
    # corrections
    er_ihc    = recode(er_ihc, "Positve" = "Positive"),
    sous_type = na_if(sous_type, "NC"),
    # conversion en facteurs, avec des libellés français
    sous_type = factor(sous_type,
      levels = c("LumA", "LumB", "Her2", "Basal", "claudin-low", "Normal")),
    er     = factor(er, c("Negative", "Positive"), c("ER-", "ER+")),
    her2   = factor(her2, c("Negative", "Positive"), c("HER2-", "HER2+")),
    grade_f = factor(grade, levels = 1:3, ordered = TRUE),
    statut = factor(vivant, c(1, 0), c("Vivante", "Décédée")),
    # nouvelles variables
    classe_age = cut(age, c(0, 40, 50, 60, 70, Inf), right = FALSE,
      labels = c("<40", "40-49", "50-59", "60-69", "70+")),
    classe_taille = cut(taille_mm, c(0, 20, 50, Inf),
      labels = c("20 mm ou moins", "21 à 50 mm", "plus de 50 mm")),
    npi = calculer_npi(taille_mm, grade, ganglions),
    pronostic = cut(round(npi, 3), c(0, 3.4, 5.4, Inf),
      labels = c("Bon", "Intermédiaire", "Mauvais"))
  ) |>
  select(-type_cancer, -vivant)
dim(propre)

## ---- effet_npi ----
# Conséquence de la correction sur le groupe pronostique
propre <- propre |>
  mutate(pronostic_fourni = cut(npi_fourni, c(0, 3.4, 5.4, Inf),
                                labels = levels(pronostic)))
reclassement <- table(Fourni = propre$pronostic_fourni,
                      Corrige = propre$pronostic)
reclassement
nb_reclasses <- sum(reclassement) - sum(diag(reclassement))
nb_reclasses

# ---- 5. ANALYSE STATISTIQUE DESCRIPTIVE -------------------------------------

## ---- quali ----
quali <- c(sous_type = "Sous-type", er = "Statut ER", her2 = "Statut HER2",
           grade_f = "Grade", classe_age = "Classe d'âge",
           classe_taille = "Taille", pronostic = "Pronostic (NPI)",
           statut = "Statut vital")
tab_quali <- lapply(names(quali), function(v) {
  cbind(variable = quali[[v]], resumer_quali(propre[[v]]))
}) |> bind_rows()

## ---- quanti ----
quanti <- c(age = "Âge (ans)", taille_mm = "Taille (mm)",
            ganglions = "Ganglions", mutations = "Mutations",
            npi = "NPI corrigé", suivi_mois = "Suivi (mois)")
tab_quanti <- lapply(names(quanti), function(v) {
  cbind(variable = quanti[[v]], resumer_quanti(propre[[v]]))
}) |> bind_rows()

## ---- comp_taille ----
# Comparaison 1 : taille tumorale selon le statut ER
comp_taille <- propre |>
  filter(!is.na(taille_mm)) |>
  group_by(er) |>
  summarise(n = n(), moyenne = mean(taille_mm), mediane = median(taille_mm),
            ecart_type = sd(taille_mm))
comp_taille
test_taille <- wilcox.test(taille_mm ~ er, data = propre)
test_taille$p.value
# Taille d'effet : corrélation bisériale de rangs, en valeur absolue
# (0 = aucune différence, 1 = séparation totale des deux groupes)
effet_rangs <- function(test, n) abs(unname(2 * test$statistic / prod(n) - 1))
effet_taille <- effet_rangs(test_taille, comp_taille$n)
effet_taille

## ---- comp_grade ----
# Comparaison 2 : grade selon le sous-type moléculaire
tab_grade <- table(propre$sous_type, propre$grade_f)
round(100 * prop.table(tab_grade, margin = 1), 1)    # % en ligne
test_grade <- chisq.test(tab_grade)
min(test_grade$expected)                             # condition : >= 5
test_grade$p.value
# Taille d'effet : V de Cramér (0 = indépendance, 1 = liaison totale)
v_cramer <- sqrt(unname(test_grade$statistic) /
                   (sum(tab_grade) * (min(dim(tab_grade)) - 1)))
v_cramer

# ---- 6. VISUALISATION -------------------------------------------------------

## ---- fig_barres ----
couleurs_er <- c("ER-" = "#D55E00", "ER+" = "#0072B2")   # lisible (daltonisme)
g_barres <- propre |>
  filter(!is.na(sous_type)) |>
  count(sous_type) |>
  mutate(pct = 100 * n / sum(n),
         texte = paste0(n, " (", formatC(pct, digits = 1, format = "f",
                                         decimal.mark = ","), " %)")) |>
  ggplot(aes(reorder(sous_type, -n), n)) +
  geom_col(fill = "#0072B2", width = 0.7) +
  geom_text(aes(label = texte), vjust = -0.5, size = 3) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(x = "Sous-type moléculaire", y = "Nombre de patientes")
g_barres

## ---- fig_histo ----
g_histo <- ggplot(propre, aes(age)) +
  geom_histogram(binwidth = 5, boundary = 0, fill = "#0072B2",
                 colour = "white") +
  geom_vline(xintercept = median(propre$age), linetype = "dashed") +
  labs(x = "Âge au diagnostic (ans)", y = "Nombre de patientes")
g_histo

## ---- fig_boite ----
g_boite <- ggplot(propre, aes(er, gata3, fill = er)) +
  geom_boxplot(width = 0.5, outlier.size = 0.7, outlier.alpha = 0.4) +
  scale_fill_manual(values = couleurs_er, guide = "none") +
  labs(x = "Statut des récepteurs aux œstrogènes",
       y = "Expression de GATA3 (z-score)")
g_boite
test_gata3 <- wilcox.test(gata3 ~ er, data = propre)
effet_gata3 <- effet_rangs(test_gata3, table(propre$er))
effet_gata3

## ---- fig_nuage ----
g_nuage <- ggplot(propre, aes(gata3, bcl2, colour = er)) +
  geom_point(alpha = 0.35, size = 0.9) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE) +
  scale_colour_manual(values = couleurs_er, name = NULL) +
  labs(x = "Expression de GATA3 (z-score)",
       y = "Expression de BCL2 (z-score)")
g_nuage
# Corrélation de Spearman, globale puis dans chaque groupe
rho_global <- cor(propre$gata3, propre$bcl2, method = "spearman")
rho_groupes <- propre |>
  group_by(er) |>
  summarise(rho = cor(gata3, bcl2, method = "spearman"))
rho_global
rho_groupes

# ---- 7. OUVERTURE BIOINFORMATIQUE : BIOCONDUCTOR ----------------------------

## ---- bioc_se ----
suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(ComplexHeatmap)
})
classees <- propre |> dplyr::filter(!is.na(sous_type))
expr <- t(as.matrix(classees[, tous_genes]))
colnames(expr) <- paste0("P", classees$id)
se <- SummarizedExperiment(
  assays  = list(zscore = expr),
  rowData = DataFrame(role = rep(names(genes), lengths(genes))),
  colData = DataFrame(classees[, c("sous_type", "er", "her2", "age")],
                      row.names = colnames(expr))
)
se
# Un seul filtre agit à la fois sur l'expression et sur les données cliniques
se_basal <- se[, se$sous_type == "Basal"]
dim(se_basal)
round(rowMeans(assay(se_basal))[c("gata3", "egfr", "aurka")], 2)

## ---- bioc_heatmap ----
# Expression moyenne de chaque gène dans chaque sous-type
moyennes <- sapply(levels(se$sous_type), function(s) {
  rowMeans(assay(se)[, se$sous_type == s])
})
rownames(moyennes) <- toupper(rownames(moyennes))
carte <- Heatmap(
  moyennes, name = "z-score\nmoyen",
  col = circlize::colorRamp2(c(-1.5, 0, 1.5), c("#0072B2", "white", "#D55E00")),
  row_split = factor(rowData(se)$role, names(genes)),
  cluster_row_slices = FALSE, row_title_rot = 0,
  row_title_gp = grid::gpar(fontsize = 9),
  row_names_gp = grid::gpar(fontsize = 9, fontface = "italic"),
  column_names_rot = 30,
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid::grid.text(sprintf("%.1f", moyennes[i, j]), x, y,
                    gp = grid::gpar(fontsize = 8))
  }
)
draw(carte)

## ---- export ----
# Sauvegarde des données nettoyées et des graphiques (script seul)
dir.create("resultats", showWarnings = FALSE)
write.csv(propre, "resultats/metabric_nettoye.csv", row.names = FALSE)
graphiques <- list(barres = g_barres, histogramme = g_histo,
                   boite = g_boite, nuage = g_nuage)
for (nom in names(graphiques)) {
  ggsave(file.path("resultats", paste0(nom, ".png")), graphiques[[nom]],
         width = 7, height = 4.2, dpi = 200, bg = "white")
}
png("resultats/heatmap.png", width = 1400, height = 1000, res = 200)
draw(carte)
dev.off()

## ---- session ----
R.version.string
paquets <- c("dplyr", "tidyr", "ggplot2", "SummarizedExperiment",
             "ComplexHeatmap", "circlize")
sapply(paquets, function(p) as.character(packageVersion(p)))
