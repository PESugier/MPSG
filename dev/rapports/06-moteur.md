# Rapport — Étape 6 : moteur de calcul avec les nouvelles options

## 1. Résumé
Le moteur interne fourni (`R/engine.R`, non exporté) et ses tests ont été intégrés
sans modification ; `.Rbuildignore` exclut désormais `MPSG_*.tar.gz` et `MPSG.Rcheck/`.
`roxygenise()` ne change ni `man/` ni `NAMESPACE`. `Rcmd check` : Status OK, sans
WARNING ni NOTE (150 assertions réussies, 1 test ignoré sous Windows, voir §4).
Sur les données complètes, le réglage `preset = "paper"` reproduit exactement le
tableau 6 avec les deux jeux de poids (écart max sur les β : 2,14e-12 et 7,99e-13),
et le code hérité donne toujours les mêmes résultats.

## 2. Fichiers créés, modifiés ou déplacés

`git status` (après indexation) :
```
On branch dev
Your branch is up to date with 'origin/dev'.

Changes to be committed:
  (use "git restore --staged <file>..." to unstage)
	modified:   .Rbuildignore
	modified:   CLAUDE.md
	new file:   R/engine.R
	modified:   dev/DECISIONS.md
	new file:   dev/etapes/06-moteur.md
	new file:   dev/rapports/06-commit-message.txt
	new file:   dev/rapports/06-moteur.md
	new file:   dev/verification/engine_table6.R
	new file:   dev/verification/engine_table6_results.txt
	modified:   dev/verification/reproduce_table6_results.txt
	new file:   tests/testthat/test-engine.R
```

`git diff --cached --stat -M` :
```
 .Rbuildignore                                 |   2 +
 CLAUDE.md                                     |   1 +
 R/engine.R                                    | 395 ++++++++++++++++++++++++++
 dev/DECISIONS.md                              |   3 +
 dev/etapes/06-moteur.md                       |  92 ++++++
 dev/rapports/06-commit-message.txt            |  11 +
 dev/rapports/06-moteur.md                     | (ce rapport)
 dev/verification/engine_table6.R              |  79 ++++++
 dev/verification/engine_table6_results.txt    |  98 +++++++
 dev/verification/reproduce_table6_results.txt |   6 +-
 tests/testthat/test-engine.R                  | 112 ++++++++
```

Non versionnés (ignorés) : `dev/verification/reproduce_table6.log`,
`dev/verification/engine_table6.log`, `MPSG_1.1.9000.tar.gz`, `MPSG.Rcheck/`.

## 3. Vérifications effectuées

### §0 Nettoyage préalable (hors dépôt)
- `C:\Program Files\R\` contient `R-4.1.2` et `R-4.6.2` : aucun `R-4.2.x`.
- `C:\Users\pierr\AppData\Local\R\win-library\4.2` : 787,6 Mo, 394 packages.
  Supprimé après confirmation du mainteneur ; `win-library` ne contient plus que `4.6`.
- `Rscript --version` : `Rscript (R) version 4.6.2 (2026-10-29)`
  (`C:\Program Files\R\R-4.6.2\bin\Rscript`).

### §1 Pré-vérifications
- Branche `dev`, HEAD = `origin/dev` = `838b0bc` (« Replace the C++ matrix inversion… »).
- `git status` : `CLAUDE.md` et `dev/DECISIONS.md` modifiés ; non suivis :
  `R/engine.R`, `dev/etapes/06-moteur.md`, `dev/verification/engine_table6.R`,
  `tests/testthat/test-engine.R`. Rien d'autre.
- `git config user.email` : `pierre-emmanuel.sugier@u-pariscite.fr`.

### §2 `.Rbuildignore`
Deux lignes ajoutées à la fin, en CRLF comme le reste du fichier.

### §3 Documentation
`roxygen2::roxygenise()` : aucun changement dans `man/` ni dans `NAMESPACE`.

### §4 Construction et vérification
- `Rcmd build .` puis `NOT_CRAN=true Rcmd check --no-manual MPSG_1.1.9000.tar.gz`.
- **Status: OK**, aucune WARNING, aucune NOTE.
- testthat : `[ FAIL 0 | WARN 0 | SKIP 1 | PASS 150 ]`, test ignoré :
  `On Windows (1): 'test-engine.R:108:3'` (voir §4 ci-dessous).

### §5 Données complètes
- `Rcmd INSTALL .` : OK.
- `reproduce_table6.R` (code hérité) : fin normale ; `git diff` de
  `reproduce_table6_results.txt` ne montre que les 3 lignes de durée
  (adaptive 4.3 → 9.0 min, standard 1.5 → 1.4 min, total 5.7 → 10.4 min).
  Gènes, SNPs et MIC identiques.
- `engine_table6.R` : fin normale (331 gènes, 3 707 SNPs, 15 cœurs).
- Blocs « settings 'paper' » : `same genes as Table 6: TRUE`,
  `same number of selected SNPs per gene: TRUE`, écart max sur les β
  2,14e-12 (adaptive) et 7,99e-13 (standard), tous deux < 1e-6. **Conforme.**
- Blocs « settings 'default' » : reportés tels quels ci-dessous, sans interprétation.

Contenu complet de `dev/verification/engine_table6_results.txt` :
```
331 genes, 3707 SNPs, 15 cores

== adaptive weights, settings 'paper' ==
time (min): total 3.2 | lambda_max 0.2 | exploration 2.9 | refinement 0.0
iterations: exploration 68436 | refinement 0 | models refined 0
best model: alpha = 0.2, lambda = 163.15108, MIC = 7.2905048
genes selected: 15 (Table 6: 15)
same genes as Table 6: TRUE
same number of selected SNPs per gene: TRUE
max |beta - beta_Table6| over common genes: 2.14e-12
genes (selected SNPs / Table 6):
  NEGR1      33 /   33
  TGFBR3     19 /   19
  NPAS2      13 /   13
  IL18RAP     3 /    3
  UGT1A8      8 /    8
  GLB1        6 /    6
  RPA3        2 /    2
  EGFR       28 /   28
  EBF2       11 /   11
  LRRN6C    101 /  101
  RORB        5 /    5
  BCAT1      13 /   13
  CASC1       3 /    3
  RORA      188 /  188
  FTO        43 /   43


== adaptive weights, settings 'default' ==
time (min): total 3.7 | lambda_max 0.1 | exploration 2.4 | refinement 1.2
iterations: exploration 47832 | refinement 26935 | models refined 27
best model: alpha = 0.4, lambda = 114.15309, MIC = 7.4185797
genes selected: 16 (Table 6: 15)
same genes as Table 6: FALSE
same number of selected SNPs per gene: FALSE
max |beta - beta_Table6| over common genes: 0.105
genes (selected SNPs / Table 6):
  NEGR1      27 /   33
  TGFBR3     13 /   19
  NPAS2      12 /   13
  IL18RAP     3 /    3
  UGT1A8      5 /    8
  GLB1        2 /    6
  RPA3        1 /    2
  EGFR       21 /   28
  CUL1        3 /    -
  EBF2       10 /   11
  LRRN6C     95 /  101
  RORB        3 /    5
  BCAT1      10 /   13
  CASC1       3 /    3
  RORA      184 /  188
  FTO        32 /   43


== standard weights, settings 'paper' ==
time (min): total 1.3 | lambda_max 0.2 | exploration 1.1 | refinement 0.0
iterations: exploration 23935 | refinement 0 | models refined 0
best model: alpha = 0.9, lambda = 84.810061, MIC = 7.7760855
genes selected: 10 (Table 6: 10)
same genes as Table 6: TRUE
same number of selected SNPs per gene: TRUE
max |beta - beta_Table6| over common genes: 7.99e-13
genes (selected SNPs / Table 6):
  NEGR1      31 /   31
  TGFBR3     14 /   14
  NPAS2      14 /   14
  EGFR       36 /   36
  EBF2       17 /   17
  LRRN6C    120 /  120
  BCAT1      11 /   11
  PARP2       1 /    1
  RORA      225 /  225
  FTO        52 /   52


== standard weights, settings 'default' ==
time (min): total 2.0 | lambda_max 0.1 | exploration 1.0 | refinement 0.9
iterations: exploration 17182 | refinement 19111 | models refined 27
best model: alpha = 0.9, lambda = 86.808518, MIC = 7.9713541
genes selected: 12 (Table 6: 10)
same genes as Table 6: FALSE
same number of selected SNPs per gene: FALSE
max |beta - beta_Table6| over common genes: 0.024
genes (selected SNPs / Table 6):
  NEGR1      34 /   31
  TGFBR3     22 /   14
  NPAS2      16 /   14
  GLB1        3 /    -
  EGFR       36 /   36
  EBF2       22 /   17
  LRRN6C    120 /  120
  BCAT1      14 /   11
  PARP2       1 /    1
  RORA      226 /  225
  FTO        55 /   52
  PLA2G6      1 /    -
```

### §6 Indexation
`git add` des fichiers listés au §2. Aucun commit.

## 4. Écarts, anomalies, questions ouvertes
1. **Nombre d'assertions : 150 au lieu de 152.** Le fichier fourni
   `tests/testthat/test-engine.R` contient, ligne 108, `skip_on_os("windows")`
   avant les 2 dernières assertions du test « parallel runs » (variante
   `.parallel_type = "psock"`, déjà couverte sous Windows par `ncores = 2`).
   C'est donc le comportement prévu par le test ; seul le chiffre 152 de la
   consigne ne le prend pas en compte (152 attendues hors Windows). Signalé au
   mainteneur en cours d'étape, qui a demandé de poursuivre. Fichier non modifié.
2. **Ordre du §4.1 non respecté au premier essai.** Un `MPSG_1.1.9000.tar.gz` et
   un `MPSG.Rcheck/` d'une étape précédente existaient ; je les ai listés mais un
   premier `Rcmd build .` a été lancé avant leur suppression. Je les ai ensuite
   supprimés tous les deux et j'ai relancé `Rcmd build` puis `Rcmd check` ; les
   résultats du §3 viennent de cette seconde construction propre.
3. **Dossier `.claude/` vide** à la racine du dépôt (créé par l'outil, non suivi
   par Git) : `Rcmd build` l'écarte (« Removed empty directory 'MPSG/.claude' »).
   Sans effet sur le check ; à ajouter éventuellement à `.Rbuildignore`
   (`^\.claude$`), décision du mainteneur.
4. **R 4.1.2** est encore installé dans `C:\Program Files\R\R-4.1.2`. La consigne
   ne visait que R 4.2 ; rien n'a été touché.
5. **`reproduce_table6_results.txt`** : indexé (seules les lignes de durée
   changent, comme à l'étape 5). La durée de la partie « adaptive » est passée de
   4,3 à 9,0 min, sans changement de résultats ; cause non recherchée (charge de
   la machine probable).
6. **Fins de ligne** : les fichiers fournis (`R/engine.R`,
   `tests/testthat/test-engine.R`, `dev/verification/engine_table6.R`,
   `dev/etapes/06-moteur.md`) et les versions modifiées de `CLAUDE.md` et
   `dev/DECISIONS.md` sont en LF dans la copie de travail ; `git add` avertit
   « LF will be replaced by CRLF the next time Git touches it ». Non modifiés
   (consigne). Relève de la décision en attente sur `.gitattributes`.
   `dev/verification/engine_table6_results.txt` est produit en CRLF.

## 5. Message de commit proposé
(également dans `dev/rapports/06-commit-message.txt`)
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
