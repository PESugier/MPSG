# Étape 6 — Moteur de calcul avec les nouvelles options

## Objectif
Ajouter un moteur de calcul interne, `R/engine.R` (décisions 12 à 16 et 18),
écrit et testé par Claude. Il porte :
- la décomposition spectrale de V⁻¹ faite **une seule fois par analyse** ;
- le démarrage à chaud le long de la grille de λ (`warm_start`) ;
- la procédure en deux temps (`strategy = "two_step"`, `screen_factor`,
  `n_candidates` et son garde-fou), avec répartition dynamique sur `ncores` ;
- les garde-fous sur ρ (`rho_freeze_s0`, `rho_min`, `rho_max`) et la forme du
  seuil dual (`dual_scale`) ;
- le calcul exact de λ_max par les conditions d'optimalité (`lambda_max = "kkt"`) ;
- `mpsg_control(preset = "paper")`, qui reproduit la procédure du papier.

Rien n'est exporté : l'interface utilisateur viendra plus tard. Le code hérité
(`R/metapsg_*.r`) **n'est pas modifié**. Les valeurs par défaut de
`mpsg_control()` sont **provisoires** (fixées après l'expérience E1).

Fichiers fournis (à leur emplacement définitif, **à ne pas modifier**) :
`R/engine.R`, `tests/testthat/test-engine.R`, `dev/verification/engine_table6.R`,
ainsi que `CLAUDE.md`, `dev/DECISIONS.md` (mis à jour) et ce fichier.

## 0. Nettoyage préalable (hors dépôt, demande du mainteneur)
1. Vérifier qu'aucune installation de R 4.2 ne subsiste : lister les dossiers
   de `C:\Program Files\R\`. S'il reste un `R-4.2.x`, s'arrêter et le signaler.
2. Afficher la taille de `C:\Users\pierr\AppData\Local\R\win-library\4.2`,
   **demander confirmation** au mainteneur, puis le supprimer. Ne toucher à
   aucun autre dossier de `win-library`.
3. Vérifier que `Rscript --version` répond R 4.6.2 (le mainteneur a dû ajouter
   R 4.6.2 au PATH). Sinon, utiliser le chemin complet et le signaler.

## 1. Pré-vérifications (s'arrêter si l'une échoue)
1. Branche `dev`, HEAD = `838b0bc` (« Replace the C++ matrix inversion… ») = `origin/dev`.
2. `git status` : `CLAUDE.md` et `dev/DECISIONS.md` modifiés ; nouveaux :
   `R/engine.R`, `tests/testthat/test-engine.R`, `dev/verification/engine_table6.R`,
   `dev/etapes/06-moteur.md`. Rien d'autre.
3. `git config user.email` renvoie `pierre-emmanuel.sugier@u-pariscite.fr`.

## 2. `.Rbuildignore`
Ajouter à la fin les deux lignes :
```
^MPSG_.*\.tar\.gz$
^MPSG\.Rcheck$
```

## 3. Documentation
`Rscript -e "roxygen2::roxygenise()"`. Aucun fichier de `man/` ni le `NAMESPACE`
ne doivent changer (le moteur n'est pas exporté). Si l'un change, le signaler.

## 4. Construction et vérification
1. Supprimer `MPSG_*.tar.gz` et `MPSG.Rcheck/` s'ils existent, puis
   `Rcmd build .` et, avec `NOT_CRAN=true`, `Rcmd check --no-manual MPSG_1.1.9000.tar.gz`.
2. Attendu : Status OK, et **152 assertions** réussies (62 précédentes + 90 de
   `test-engine.R`). Le test « parallel runs » utilise 2 cœurs ; sous Windows il
   passe par un cluster de sockets. Reporter mot pour mot toute WARNING ou NOTE.

## 5. Vérifications sur les données complètes
1. `Rcmd INSTALL .`
2. En arrière-plan :
   - `Rscript dev/verification/reproduce_table6.R > dev/verification/reproduce_table6.log 2>&1`
     (code hérité, inchangé) : `git diff dev/verification/reproduce_table6_results.txt`
     ne doit montrer que les lignes de durée ;
   - puis `Rscript dev/verification/engine_table6.R > dev/verification/engine_table6.log 2>&1`.
3. Dans `dev/verification/engine_table6_results.txt`, les deux blocs
   **« settings 'paper' »** doivent indiquer `same genes as Table 6: TRUE` et
   `same number of selected SNPs per gene: TRUE`, avec un écart sur les β
   inférieur à 1e-6. Si ce n'est pas le cas, ne rien corriger : s'arrêter et le
   signaler.
4. Les blocs **« settings 'default' »** sont informatifs (valeurs provisoires) :
   reporter tel quel leur contenu, sans l'interpréter ni rien modifier.

## 6. Indexation
`git add` des fichiers modifiés et créés, y compris
`dev/verification/engine_table6_results.txt`. Pas de commit.

## 7. Rapport
`dev/rapports/06-moteur.md`, au format défini dans `CLAUDE.md`, avec le contenu
complet de `engine_table6_results.txt`. Message de commit dans
`dev/rapports/06-commit-message.txt` :
```
Add a computation engine with warm starts and a two-step procedure

- R/engine.R (internal, not exported yet): eigen-decomposition computed once
  per analysis, warm starts along the lambda path, two-step procedure
  (exploration with a relaxed tolerance, refinement of the best candidates of
  each alpha with a strict tolerance, with a safeguard), dynamic scheduling of
  the computations on ncores, optional safeguards on rho, exact lambda_max from
  the optimality conditions
- mpsg_control(preset = "paper") reproduces the procedure of the paper
  (Table 6 reproduced); default values are provisional
- legacy functions unchanged
```
