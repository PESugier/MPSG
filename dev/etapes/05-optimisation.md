# Étape 5 — Optimisation du moteur : décomposition spectrale, suppression du C++

## Objectif
Remplacer l'inversion de (2 V⁻¹ + ρI) par une décomposition spectrale de V⁻¹
calculée une seule fois par gène et par étude, puis supprimer tout le code C++
(décisions 6 et 11). C'est un changement **purement numérique** : les résultats
doivent rester identiques à ceux de l'étape 4, aux arrondis près.

Principe : avec V⁻¹ = Q diag(d) Qᵀ, on a (2 V⁻¹ + ρI)⁻¹ = Q diag(1/(2d + ρ)) Qᵀ.
Changer ρ ne demande donc plus aucune inversion. Le vecteur 2 V⁻¹ β̂, qui ne
change jamais, est aussi calculé une seule fois.

Fichiers fournis : `CLAUDE.md` (mis à jour), `dev/DECISIONS.md` (décisions 11 à
17), `dev/etapes/05-optimisation.md`, `dev/etapes/05-reference.diff`,
`tests/testthat/test-quad-step.R`. **Ne pas modifier le test fourni.**

`dev/etapes/05-reference.diff` contient les modifications attendues de
`R/metapsg_gv_solver.r`, `R/metapsg_sub.r`, `DESCRIPTION` et `R/MPSG-package.R`.
Il a été produit et testé par Claude sur votre commit `7fd3187`. Le reproduire à
l'identique (à la main ou par remplacements littéraux, en conservant le CRLF des
fichiers de `R/`).

## 0. Pré-vérifications et environnement (s'arrêter si l'une échoue)
Cette étape peut tourner sur un autre ordinateur que les précédentes. Relever
d'abord, sans rien installer : version de R (`Rscript --version`), chemin de
`Rcmd.exe` (voir `CLAUDE.md`), nombre de cœurs
(`Rscript -e "cat(parallel::detectCores())"`), `git config user.name`,
`git config user.email`, et la présence de testthat, roxygen2, foreach,
doParallel. S'il en manque, les installer depuis CRAN (uniquement ceux-là) et le
reporter. Rtools, Rcpp et RcppArmadillo ne sont plus nécessaires.

1. Branche `dev`, HEAD = `7fd3187` (« Fix known bugs… ») = `origin/dev`.
2. `git status` : `CLAUDE.md` et `dev/DECISIONS.md` modifiés ; nouveaux :
   `dev/etapes/05-optimisation.md`, `dev/etapes/05-reference.diff`,
   `tests/testthat/test-quad-step.R`. Rien d'autre.

## 1. Modifications du code (voir le diff de référence)
1. `R/metapsg_sub.r` :
   - ajouter `f_prep_quad_group` et remplacer `meta_regul_solver_g` par sa
     nouvelle version, avec le bloc de commentaires qui les précède ;
   - supprimer `f_mrho_inv` et `f_cpp_mrho_inv` (et leur commentaire d'en-tête).
2. `R/metapsg_gv_solver.r`, fonction `metapsg_gv` :
   - remplacer le calcul de `mrho_inv` par celui de `prep` ;
   - remplacer l'appel à `meta_regul_solver_g` ;
   - supprimer les deux recalculs de `mrho_inv` dans le bloc d'ajustement de ρ ;
   - supprimer la ligne commentée `#b <- mapply(FUN=meta_regul_solver_g, ...)`.
3. Ne rien modifier d'autre dans `R/`, en particulier ni le critère d'arrêt, ni
   la règle d'ajustement de ρ, ni l'historique `cc_info`.

## 2. Suppression du code compilé
1. `git rm -r src` et `git rm R/RcppExports.R`.
2. `DESCRIPTION` : retirer `Rcpp` de `Imports` et supprimer le champ `LinkingTo`.
3. `R/MPSG-package.R` : retirer les lignes `@useDynLib` et `@importFrom Rcpp`.
4. `Rscript -e "roxygen2::roxygenise()"`. Attendu dans `NAMESPACE` : plus de
   `useDynLib` ni d'import de Rcpp ; les 3 `export` et les imports de foreach,
   doParallel et parallel inchangés.
5. Vérifier qu'il ne reste aucune mention de `arma_inv`, `mrho_inv`, `Rcpp` ou
   `useDynLib` dans `R/`, `NAMESPACE` et `DESCRIPTION` (`git grep`). Les lignes
   `src/*` de `.gitignore` restent (sans effet).

## 3. Construction et vérification
1. Supprimer d'éventuels restes compilés non suivis dans `src/` (le dossier doit
   disparaître). Puis `Rcmd build .` et, avec `NOT_CRAN=true`,
   `Rcmd check --no-manual MPSG_1.1.9000.tar.gz`.
2. Attendu : Status OK, et 62 assertions réussies (48 + 5 + 9 du nouveau test).
   Le journal du check ne doit plus contenir aucun message
   `inv_sympd(): given matrix is not symmetric`.

## 4. Reproduction complète du tableau 6
1. `Rcmd INSTALL .`, puis en arrière-plan :
   `Rscript dev/verification/reproduce_table6.R > dev/verification/reproduce_table6.log 2>&1`
2. `git diff dev/verification/reproduce_table6_results.txt`. Changements admis :
   - les lignes de durée ;
   - les lignes `max |beta - beta_ref|`, à condition que la valeur reste
     inférieure à 1e-6.
   Toute autre différence (gènes, nombres de SNPs, α, λ ou MIC du meilleur
   modèle) : ne rien corriger, s'arrêter et le signaler.
3. Reporter les durées et le nombre de cœurs. Les durées de l'étape 4 (20,4 min
   sur 11 cœurs) ont été mesurées sur un autre ordinateur : ne les comparer que
   si cette étape tourne sur la même machine.

## 5. Indexation
`git add` des fichiers modifiés, créés et supprimés. Pas de commit.

## 6. Rapport
`dev/rapports/05-optimisation.md`, au format défini dans `CLAUDE.md`, et le
message de commit dans `dev/rapports/05-commit-message.txt` :
```
Replace the C++ matrix inversion by an eigen-decomposition (no change to results)

- the update of B uses V^-1 = Q diag(d) Q', computed once per group and study:
  (2 V^-1 + rho I)^-1 = Q diag(1 / (2 d + rho)) Q', so changing rho no longer
  requires any matrix inversion
- 2 V^-1 beta_hat is computed once instead of at every iteration
- all compiled code removed (src/, Rcpp, RcppArmadillo): Rtools is no longer
  needed to install the package
- results of Table 6 of the paper reproduced (same genes and SNPs)
```
