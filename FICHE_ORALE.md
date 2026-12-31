# Fiche de préparation à l'oral (à ne pas remettre)

## Présentation en une minute
J'ai étudié METABRIC : 1 904 patientes atteintes d'un cancer du sein, avec données cliniques et expression génique. Ma question : comment les sous-types moléculaires diffèrent-ils ? Au nettoyage, j'ai découvert que l'indice pronostique fourni était mal calculé et je l'ai corrigé. Résultat : le grade et l'expression des gènes distinguent nettement les sous-types, alors que la taille tumorale distingue peu les tumeurs ER+ et ER-.

## Chiffres à connaître
| Élément | Valeur |
|---|---|
| Données brutes / nettoyées | 1 904 / 1 903 patientes |
| Colonnes | 693 = 31 cliniques + 489 expression + 173 mutations |
| Stade manquant | 501 (26,3 %) |
| NPI : erreur d'unité retrouvée | 1 812 cas sur 1 815 |
| Patientes changeant de groupe pronostique | 476 (190 + 285 + 1) |
| Patientes de mauvais pronostic après correction | 476 aussi (285 + 191) : simple coïncidence |
| Taille médiane ER- / ER+ | 25 / 22 mm ; p = 0,013 ; effet 0,08 |
| Grade 3 : Basal / LumA | 90,5 % / 25,9 % |
| Grade et sous-type | V de Cramér = 0,33 |
| GATA3 selon ER | effet 0,95 |
| GATA3-BCL2 (Spearman) | global 0,64 ; ER+ 0,45 ; ER- -0,08 |

## Questions probables
**Pourquoi le grade est-il qualitatif alors que c'est un nombre ?**
Il est ordinal : 3 est plus grave que 2, mais l'écart entre 1 et 2 n'est pas forcément égal à l'écart entre 2 et 3.

**Comment avez-vous trouvé l'erreur du NPI ?**
La formule est 0,2 × taille en cm + grade + score ganglionnaire. Je l'ai recalculée : aucune valeur ne correspondait. Avec une taille divisée par 10, 1 812 sur 1 815 correspondaient.

**Pourquoi ne pas remplacer les valeurs manquantes par la moyenne ?**
Cela inventerait des données et réduirait artificiellement la variance. Il manque peu de valeurs, sauf pour le stade, que je n'analyse pas.

**Pourquoi garder les valeurs extrêmes ?**
Elles sont cliniquement possibles. J'utilise la médiane et des tests de rangs, peu sensibles aux extrêmes.

**Pourquoi Wilcoxon et pas le test t ?**
La taille est très asymétrique. Wilcoxon compare des rangs et ne suppose pas la normalité.

**p = 0,013 : la différence est-elle importante ?**
Non. Elle est significative car l'échantillon est grand, mais l'effet (0,08) est très faible.

**Qu'est-ce que le V de Cramér ?**
Une mesure de la force du lien entre deux variables qualitatives, de 0 (aucun lien) à 1 (lien total).

**Pourquoi la corrélation change-t-elle dans les groupes ?**
Les ER+ ont des valeurs élevées pour les deux gènes, les ER- des valeurs basses. Mélanger les groupes crée une partie de la corrélation.

**Qu'est-ce qu'un z-score ?**
(valeur - moyenne) / écart-type : l'expression par rapport à la moyenne de la cohorte.

**Pourquoi SummarizedExperiment plutôt qu'un data frame ?**
Il garde synchronisées l'expression, les gènes et les patientes : un filtre agit sur tout à la fois.

**Pourquoi pas ESR1 ?**
Il est absent de ce fichier. GATA3 est un bon marqueur des tumeurs luminales.

## Code à savoir expliquer
- `|>` transmet le résultat de gauche comme premier argument de la fonction de droite.
- `na.strings = c("", "NA")` : les cellules vides deviennent NA.
- `cut()` découpe une variable numérique en classes.
- `group_by() |> summarise()` calcule un résumé par groupe.
- `pivot_longer()` passe du format large au format long.
- `t()` transpose une matrice : gènes en lignes, patientes en colonnes.
- `lapply()` applique une fonction à chaque élément et renvoie une liste.

## Pour s'entraîner
1. Changer `tous_genes` et observer la carte de chaleur.
2. Appeler `calculer_npi(35, 3, 5)` et vérifier à la main : 0,7 + 3 + 3 = 6,7.
3. Refaire la comparaison 1 avec `her2` au lieu de `er`.
