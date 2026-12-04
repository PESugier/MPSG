# Journal des décisions

| N° | Date | Décision | Appliquée à l'étape |
|----|------|----------|---------------------|
| 1 | 2026-11-26 | Tag `v1.1` = état du dépôt au moment de la publication | 1 (fait) |
| 2 | 2026-11-26 | Auteurs, ORCID et mainteneur : bloc D2 ci-dessous | 3 (création de `DESCRIPTION`) |
| 3 | 2026-11-26 | Documentation du jeu de données d'exemple : texte D3 ci-dessous | Étape de création du jeu de données |
| 4 | 2026-11-26 | Les données complètes comptent 3 707 SNPs (le papier indique 3 766, doublons en DL complet inclus). À signaler sobrement dans `paper/README.md` et dans la documentation du jeu de données | 2, puis création du jeu de données |
| 5 | 2026-11-26 | Fonctions héritées : ne conserver que les 3 fonctions appelées par les scripts du papier (`f_cpp_inv_var`, `f_selec_mod_metapsg_gv`, `f_selec_mod_metapsg_gv_parallel`), avec les mêmes arguments et les mêmes sorties, et un message de dépréciation | Étape de la nouvelle interface |
| 6 | 2026-11-26 | Supprimer le code C++ (RcppArmadillo) : inutile une fois l'inversion remplacée par une décomposition spectrale. Les résultats de référence viennent des fichiers du papier, pas d'une ré-exécution du code C++ | Étape d'optimisation |
| 7 | 2026-11-26 | `same_var` : retiré des fonctions de calcul internes. Il reste dans la signature des 3 fonctions héritées, pour la compatibilité avec les scripts du papier : ignoré avec un avertissement s'il vaut TRUE dans `f_selec_mod_metapsg_gv*` ; comportement d'origine conservé dans `f_cpp_inv_var`. `f_grid_log10` (erronée, jamais appelée) supprimée | 4 |
| 8 | 2026-11-26 | Publier un erratum du papier sur GitHub (`paper/ERRATA.md`), après relecture par les co-auteurs. Points identifiés : facteur 1/n_s manquant dans le MIC (section « Hyper-parameters tuning » et annexe A) ; λ1 et λ2 inversés dans l'algorithme 1 ; signe du terme (ρ/2)‖U‖² du lagrangien augmenté ; nombre de SNPs | Étape dédiée, contenu à valider |
| 9 | 2026-11-26 | Étape 3 = empaquetage sans aucun changement d'algorithme. Le C++ est conservé jusqu'à l'étape d'optimisation (Rtools est présent). Dépendances inutilisées ou redondantes retirées (doSNOW, tictoc, abind, Matrix). Version de développement 1.1.9000. Seules les 3 fonctions héritées sont exportées | 3 |
| 10 | 2026-11-27 | Étape 4 : (a) corriger les deux erreurs d'une ligne des scripts archivés de `paper/` et le signaler dans `paper/README.md` ; (b) `find_lambda_max` utilise les réglages ADMM fournis par l'utilisateur ; (c) bornes de λ infinies ignorées et nombre de divisions par 2 plafonné, avec erreur explicite. Journaux `*.log` non versionnés ; `.gitattributes` traité plus tard dans un commit séparé | 4 |
| 11 | 2026-12-03 | Ordre des étapes : 5 = optimisation du moteur (décomposition spectrale, suppression du C++, résultats identiques) ; 6 = nouvelles options du solveur ; 7 = expériences E1 (application complète) et E2 (simulations), puis choix des valeurs par défaut de la 2.0.0 | 5 à 7 |
| 12 | 2026-12-03 | Critère d'arrêt : options ajoutées à l'étape 6, désactivées par défaut jusqu'aux expériences : forme du seuil dual (‖U‖ comme dans le code, ou ρ‖U‖ comme Boyd et al. 2011) ; garde-fous sur ρ (pas d'ajustement quand le résidu dual vaut exactement 0, encadrement de ρ, bornes fixées après E1) | 6, valeurs par défaut en 7 |
| 13 | 2026-12-03 | Démarrage à chaud le long de la grille de λ (comme glmnet), un chemin par α, en parallèle sur les α. Réglage `warm_start`, activé par défaut, désactivable | 6 |
| 14 | 2026-12-03 | Procédure en deux temps (`strategy = "two_step"`, défaut) : exploration de toute la grille à tolérance relâchée, puis raffinement à tolérance stricte, en partant de la solution d'exploration, des `n_candidates` meilleurs modèles (MIC) de chaque α ; répartition dynamique des candidats sur `ncores` cœurs. `n_candidates = min(nombre de λ par α, 3)`. Garde-fou : si le meilleur modèle raffiné d'un α est le dernier de ses candidats, raffiner le suivant, et ainsi de suite. Autres stratégies : `"single"` (une passe à tolérance stricte) | 6 |
| 15 | 2026-12-03 | Paramétrage : l'utilisateur fixe la tolérance stricte (`tol_abs`, `tol_rel`) ; tolérance d'exploration = tolérance stricte × `screen_factor`. `mpsg()` ne garde que les arguments d'analyse (données, `alpha`, `nlambda`, `weights`, `ncores`) ; les réglages de l'algorithme passent par `mpsg_control()`. Valeurs par défaut de `tol_abs`, `tol_rel`, `screen_factor` et des garde-fous fixées après E1 | 6, valeurs en 7 |
| 16 | 2026-12-03 | Réglage `mpsg_control(preset = "paper")` : une seule passe, `warm_start = FALSE`, tolérances 1e-3 / 1e-2, critère dual d'origine, aucun garde-fou sur ρ. Doit reproduire exactement le tableau 6 (test de non-régression). À documenter dans `?mpsg_control` (section « Reproducing Sugier et al. (2025) »), la vignette (pourquoi les défauts sont plus stricts que dans le papier, chiffres de E1), le NEWS de la 2.0.0, `paper/README.md` et l'erratum. Documenter aussi `n_candidates`, le garde-fou et l'usage de `ncores` aux deux étapes | 6 et documentation |
| 17 | 2026-12-03 | Expérience E2 : simulations du papier, 50 réplicats, IGS = 30 %, corrélation 0,25, β = 0,1, N = 2 000 et 3 000, situations ND et D ; critères MCC, TPR, TNR au niveau gène et SNP | 7 |
| 18 | 2026-12-03 | Étape 6 : moteur de calcul interne (`R/engine.R`, non exporté) portant les options des décisions 12 à 16, plus la décomposition spectrale faite une fois par analyse. Réglage `preset = "paper"` testé contre la référence du code d'origine. Le code hérité (`R/metapsg_*.r`) reste inchangé | 6 |
| 19 | 2026-12-03 | R : pas de version figée pour le package (`Depends: R (>= 4.1.0)`, justifié par `\|>` et `\(x)`) ; vérification multi-versions par GitHub Actions à l'étape intégration continue. Même version de R (4.6.2, roxygen2 8.1.1) sur les deux postes de développement | — |
| 20 | 2026-12-03 | λ_max : calcul exact par les conditions d'optimalité (`lambda_max = "kkt"`) par défaut ; règle du papier (`"search"`) dans le réglage « paper » | 6 (fait), défaut |
| 21 | 2026-12-03 | Pas d'élagage des candidats (incompatible avec le parallélisme). Les candidats à raffiner sont distribués aux cœurs **du plus coûteux au moins coûteux** (coût estimé par les itérations de l'exploration) | 7 |
| 22 | 2026-12-03 | Expérience E1 : référence à 1e-7 / 1e-6 avec démarrage à chaud, contrôlée à 1e-9 sur le modèle retenu et ses voisins ; réglages comparés sur la même grille (λ_max exact) : « paper », une passe à 1e-4 et 1e-5, deux temps à 1e-4 et 1e-5 avec `screen_factor` 10, 100, 1000 ; « paper » aussi sur sa propre grille. Critère : le réglage le plus rapide qui retrouve les gènes de la référence et des SNPs identiques ou presque ; objectif d'être plus rapide que « paper » | 7 |
| 23 | 2026-12-03 | foreach et doParallel (licence GPL-2 seule pour doParallel) seront retirés quand les fonctions héritées seront réécrites sur le nouveau moteur (qui n'utilise que `parallel`) ; condition : le réglage « paper » doit toujours reproduire le tableau 6 | Étape de la nouvelle interface |
| 24 | 2026-12-03 | Organisation : Claude Code fait le concret (implémentation, calculs, vérifications, investigations) ; Claude (claude.ai) explique, propose, prépare les décisions et rédige les prompts. Dépendances et méthodes empruntées : signalées et consignées dans `dev/CREDITS.md` | — |

## D2 — Auteurs (champ `Authors@R` de `DESCRIPTION`)

```r
Authors@R: c(
    person("Pierre-Emmanuel", "Sugier", , "pierre-emmanuel.sugier@u-pariscite.fr",
           role = c("aut", "cre"), comment = c(ORCID = "0000-0002-5846-1104")),
    person("Yazdan", "Asgari", role = "aut", comment = c(ORCID = "0000-0001-6993-6956")),
    person("Mohammed", "Sedki", role = "aut", comment = c(ORCID = "0000-0001-5489-9611")),
    person("Thérèse", "Truong", role = "aut", comment = c(ORCID = "0000-0002-2943-6786")),
    person("Benoit", "Liquet", role = "aut", comment = c(ORCID = "0000-0002-8136-2294"))
  )
```

## D3 — Documentation du jeu de données d'exemple (15 gènes)

```
Gene-level summary statistics for 255 SNPs in 15 genes, a subset of the data
analysed in Sugier et al. (2025). Individual-level data come from the CECILE
study, a French population-based case-control study on breast cancer (1,125
cases and 1,172 controls), and from the French case-control studies of the
EPITHYR consortium on thyroid cancer (CATHY, Young-thyr and E3N; 1,129 female
cases and 1,174 female controls). Only women of European ancestry were kept.
SNPs come from genes of 10 non-overlapping candidate pathways; within each gene,
one SNP of each pair in very high linkage disequilibrium (r2 > 0.98) was removed.
For each study and each gene, SNP effects (log odds ratios) and their covariance
matrix were estimated jointly with a Bayesian hierarchical logistic regression
with Gaussian priors (BhGLM package). Only summary statistics are distributed.

The full data contain 3,707 SNPs in 331 genes (the 3,766 SNPs reported in the
paper include duplicated SNPs in complete linkage disequilibrium, removed before
the analysis). They are available in the GitHub repository (folder paper/application).

We thank Pascal Guénel (PI of CECILE and CATHY) and Florent de Vathaire (PI of
Young-thyr) for providing the data.
```

## Bugs connus
Corrigés à l'étape 4 :
- Boucle infinie quand un β̂ vaut exactement 0 (bornes de λ infinies dans `find_lambda_max`).
- `find_lambda_max` appelait le solveur avec ses paramètres par défaut, et non ceux de l'utilisateur.
- `f_metapsg_gv_parallel_grid` échouait avec une seule valeur de α (`for (i in 2:n_alpha)`).
- `same_var` ignoré par les fonctions de grille (décision 7).
- `f_grid_log10` erronée et jamais appelée (décision 7).
- `paper/application/script_metapsg_BC_TC.r` : ligne 99 non commentée (erreur de syntaxe).
- `paper/application/README.md` : variable `pleio_genes` inexistante.

## Décisions en attente (à trancher au moment de l'étape concernée)
- Fins de ligne : ajout d'un `.gitattributes` (commit séparé)
- Valeurs par défaut des tolérances, de `screen_factor` et des bornes de ρ (après E1, décisions 12 à 15)
- Filtre ad hoc chi2 du papier : retrouver le script utilisé avant toute implémentation
- Grille de lambda par défaut (proposition : alpha = 0.1 à 0.9 par 0.1, eps = 1e-3, 30 valeurs)
