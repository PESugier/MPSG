# Étape 7, partie A — Ordre de distribution des candidats

## 1. Résumé
A1 à A3 sont faits ; **A4 (indexation) est suspendu**. En A3.3,
`engine_table6_results.txt` présente des différences en dehors des lignes
`time (min)` : nombre de cœurs (15 → 11) et `max |beta - beta_Table6|` au
1e-15 près, dans les deux cas « paper ». Comme le demande l'étape, je m'arrête
et je les signale (section 4). Le check est OK (150 tests réussis, 1 ignoré
sous Windows). Gènes, nombres de SNPs, MIC, α, λ et itérations sont identiques
dans les quatre analyses. Le message de commit est écrit.

## 2. Fichiers
`git status --porcelain` (rien n'est indexé) :
```
 M .Rbuildignore
 M CLAUDE.md
 M R/engine.R
 M dev/DECISIONS.md
 M dev/verification/engine_table6_results.txt
?? dev/CREDITS.md
?? dev/etapes/07-ordre-candidats-et-E1.md
?? dev/investigations/
?? dev/rapports/07-commit-message.txt
?? dev/rapports/07a-ordre-candidats.md
```
`git diff --stat -M` (`git diff --cached --stat -M` est vide, car rien n'est
indexé) :
```
 .Rbuildignore                              |  1 +
 CLAUDE.md                                  | 14 ++++++++++++++
 R/engine.R                                 |  4 ++++
 dev/DECISIONS.md                           |  6 +++++-
 dev/verification/engine_table6_results.txt | 14 +++++++-------
```
- `R/engine.R` : insertion des 4 lignes prescrites (commentaire + `todo <- todo[order(...)]`),
  rien d'autre. Fins de ligne CRLF préservées.
- `.Rbuildignore` : ajout de `^\.claude$` (CRLF préservé).
- `dev/rapports/07-commit-message.txt` : texte de l'étape, à l'identique (CRLF).

## 3. Vérifications
| Vérification | Résultat |
|---|---|
| 0.1 Branche `dev`, HEAD = `d245743` = `origin/dev` | OK |
| 0.2 `git status` conforme | OK |
| 0.3 Version de R | R 4.4.2, accepté par le mainteneur pour cette étape (au lieu de 4.6.2) |
| Packages nécessaires | Tous présents : testthat 3.3.2, foreach 1.5.2, doParallel 1.0.17, roxygen2 8.1.1. Rien n'a été installé |
| Ordre des résultats après réordonnancement | `.par_run` renvoie les résultats dans l'ordre des tâches (`clusterApplyLB`, `mclapply` avec `mc.preschedule = FALSE`). `refined[todo] <- ...` reste donc correct |
| `Rcmd build .` | OK |
| `NOT_CRAN=true Rcmd check --no-manual` | Status: OK ; `[ FAIL 0 | WARN 0 | SKIP 1 | PASS 150 ]` (test ignoré : `test-engine.R:108`, « On Windows ») |
| `Rcmd INSTALL .` | OK |
| `engine_table6.R` | Fini sans erreur ; différences ci-dessous |

Différences dans `engine_table6_results.txt`, en dehors des lignes `time (min)` :
```
-331 genes, 3707 SNPs, 15 cores
+331 genes, 3707 SNPs, 11 cores
 (adaptive, 'paper')
-max |beta - beta_Table6| over common genes: 2.14e-12
+max |beta - beta_Table6| over common genes: 2.15e-12
 (standard, 'paper')
-max |beta - beta_Table6| over common genes: 7.99e-13
+max |beta - beta_Table6| over common genes: 8e-13
```
Les itérations, les modèles retenus (α, λ, MIC), les gènes et les nombres de
SNPs par gène sont identiques dans les quatre analyses. Pour les réglages
« default », les lignes `max |beta ...|` n'ont pas changé.

Durées (min), commit `d245743` (autre poste, R 4.6.2, 15 cœurs) → ce poste
(R 4.4.2, 11 cœurs) :
adaptive/paper 3.2 → 13.2 ; adaptive/default 3.7 → 14.5 ; standard/paper 1.3 → 3.3 ;
standard/default 2.0 → 5.0.

## 4. Écarts, anomalies, questions
1. **Différences hors `time (min)` (A3.3), pourquoi j'ai arrêté.**
   - Nombre de cœurs : le script prend `detectCores() - 1`. Ce poste en a 12,
     l'autre 16. Cela vient de la machine, pas du code.
   - `max |beta - beta_Table6|` : l'écart avec le tableau 6 change au 1e-15
     près, **uniquement avec le réglage « paper »**. Ce réglage utilise
     `strategy = "single"` : `two_step` vaut FALSE (`R/engine.R:283`), et le
     bloc modifié en A1 n'est donc jamais exécuté. Ces écarts ne peuvent pas
     venir de la modification. Ils s'expliquent par l'environnement (R 4.4.2
     au lieu de 4.6.2, BLAS, processeur).
   - Les réglages « default » passent par le bloc modifié. Leurs résultats
     (itérations comprises) sont identiques.

   **Question : que faire de `engine_table6_results.txt` ?**
   - (a) Ne pas l'indexer et garder la version du commit `d245743`, obtenue
     sur le poste de référence (R 4.6.2, 15 cœurs). Le mainteneur restaure le
     fichier (`git restore` ne fait pas partie des commandes qui me sont
     autorisées).
   - (b) L'indexer tel quel. Le dépôt contiendrait alors des durées et un
     environnement qui ne sont pas ceux de référence.

   **Je recommande (a).** Le fichier de vérification reste lié à
   l'environnement de référence (décision 19), et le commit ne contient que
   les vrais changements de l'étape. Les durées de ce poste ne sont pas
   comparables à celles de l'étape 6 (ce poste est 2,5 à 4 fois plus lent).
   Dès votre réponse, je fais A4 : `git add` de `R/engine.R`, `.Rbuildignore`,
   `CLAUDE.md`, `dev/DECISIONS.md`, `dev/CREDITS.md`,
   `dev/etapes/07-ordre-candidats-et-E1.md`, des deux fichiers de
   `dev/rapports/` (07-commit-message.txt, 07a-ordre-candidats.md), plus le
   fichier de résultats en cas de (b). Pas de `dev/investigations/`.
2. **Résidus de compilation sur ce poste** (hors Git, ignorés par
   `.gitignore`) : `src/` contient encore `MPSG.dll`, `RcppExports.o` et
   `arma_inv.o`, d'avant l'étape 5. `Rcmd build` les retire de l'archive
   (« Removed empty directory 'MPSG/src' »), donc le check n'est pas concerné.
   En revanche, `Rcmd INSTALL .` a copié `MPSG.dll` dans
   `.../win-library/4.4/MPSG/libs/x64/`. La DLL n'est jamais chargée
   (`NAMESPACE` n'a pas de `useDynLib`), et les résultats ne changent pas.
   Je recommande de supprimer `src/` sur ce poste. Je ne l'ai pas fait sans
   votre accord.
3. **Pour la partie B (E1) :** ce poste (12 cœurs) est nettement plus lent
   que celui de l'étape 6. Les durées d'E1 dépendent de la machine. Il faudra
   choisir sur quel poste la lancer, et sous quelle version de R.
4. `CLAUDE.md` et `dev/DECISIONS.md` (fichiers fournis) sont en LF dans la
   copie de travail. Git annonce leur conversion en CRLF. Je n'y ai pas touché.

## 5. Message de commit proposé
(`dev/rapports/07-commit-message.txt`)
```
Dispatch the most expensive candidates first; register of credits

- refinement: candidates are sent to the cores from the most to the least
  expensive (iterations of the exploration), so that the cores finish
  together; results unchanged
- dev/CREDITS.md: register of dependencies, licenses and borrowed methods
- CLAUDE.md: questions come with a recommendation; investigations; credits
```

## 6. Suite (après réponse du mainteneur)
- Option (a) retenue : le mainteneur a restauré `engine_table6_results.txt`, qui n'est pas indexé.
- `src/` supprimé (résidus non suivis), puis `Rcmd INSTALL .` : le package installé
  ne contient plus de dossier `libs/` (DESCRIPTION, INDEX, Meta, NAMESPACE, R, help, html).
- A4 fait : 8 fichiers indexés, `dev/investigations/` non indexé.
