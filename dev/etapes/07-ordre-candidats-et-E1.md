# Étape 7 — Ordre de distribution des candidats, puis investigation E1

Deux parties, dans l'ordre. La partie A modifie le package (un commit) ; la
partie B est une investigation, qui calcule et rapporte sans modifier le package.

Fichiers fournis : `CLAUDE.md` (nouvelles règles : questions avec
recommandation, investigations, dépendances et crédits), `dev/DECISIONS.md`
(décisions 20 à 24), `dev/CREDITS.md` (nouveau registre), ce fichier, et
`dev/investigations/E1/e1.R`.

## 0. Pré-vérifications (s'arrêter si l'une échoue)
1. Branche `dev`, HEAD = commit de l'étape 6 (« Add a computation engine… ») = `origin/dev`.
2. `git status` : `CLAUDE.md` et `dev/DECISIONS.md` modifiés ; nouveaux :
   `dev/CREDITS.md`, `dev/etapes/07-ordre-candidats-et-E1.md`,
   `dev/investigations/E1/e1.R`. Rien d'autre.
3. `Rscript --version` répond R 4.6.2.

---

## Partie A — Ordre de distribution des candidats (décision 21)

### A1. Modification de `R/engine.R`
Dans `.mpsg_engine`, bloc « 3. refinement of the candidates », la boucle
commence par :
```r
    while (length(todo)) {
      rtasks <- lapply(todo, function(i) list(alpha = grid$alpha[i], lambda = grid$lambda[i],
```
Insérer, entre `while (length(todo)) {` et `rtasks <- ...`, exactement :
```r
      # most expensive candidates first (cost estimated by the number of
      # iterations of the exploration), so that the cores finish together;
      # the order of dispatch does not change the results
      todo <- todo[order(path$iterations[todo], decreasing = TRUE)]
```
Rien d'autre ne change dans le moteur. (Les résultats sont rangés par indice de
modèle : l'ordre de distribution n'a pas d'effet sur eux.)

### A2. `.Rbuildignore`
Ajouter la ligne `^\.claude$` (dossier créé par Claude Code, signalé à l'étape 6).

### A3. Vérification
1. Supprimer `MPSG_*.tar.gz` et `MPSG.Rcheck/`, puis `Rcmd build .` et, avec
   `NOT_CRAN=true`, `Rcmd check --no-manual MPSG_1.1.9000.tar.gz`.
2. Attendu : Status OK ; sous Windows `[ FAIL 0 | WARN 0 | SKIP 1 | PASS 150 ]`
   (le test « parallel runs » vérifie déjà que les calculs sur 2 cœurs
   donnent exactement le résultat séquentiel, raffinement compris).
3. `Rcmd INSTALL .`, puis `Rscript dev/verification/engine_table6.R`.
   `git diff dev/verification/engine_table6_results.txt` : seules les lignes
   `time (min)` peuvent changer. Toute autre différence : s'arrêter et signaler.

### A4. Indexation et message de commit
`git add` des fichiers de la partie A et des fichiers fournis (`CLAUDE.md`,
`dev/DECISIONS.md`, `dev/CREDITS.md`, ce fichier), **mais pas** de
`dev/investigations/` (commité avec les résultats de la partie B).
Écrire dans `dev/rapports/07-commit-message.txt` :
```
Dispatch the most expensive candidates first; register of credits

- refinement: candidates are sent to the cores from the most to the least
  expensive (iterations of the exploration), so that the cores finish
  together; results unchanged
- dev/CREDITS.md: register of dependencies, licenses and borrowed methods
- CLAUDE.md: questions come with a recommendation; investigations; credits
```
**S'arrêter ici** et afficher un court rapport de la partie A
(`dev/rapports/07a-ordre-candidats.md`) : le mainteneur commite avant la partie B.
Reprendre la partie B quand il le demande.

---

## Partie B — Investigation E1 (décision 22)

### Objectif
Mesurer, sur l'application complète (331 gènes) et pour chaque type de poids,
le temps de calcul et la précision de différents réglages, par rapport à une
solution quasi exacte. Ne rien modifier dans `R/`, `tests/`, `man/`.

### B1. Lancement
1. Vérifier que la machine n'exécute pas d'autre calcul lourd (les durées
   mesurées en dépendent) ; le signaler si c'est le cas.
2. En arrière-plan, depuis la racine du dépôt :
   `Rscript dev/investigations/E1/e1.R > dev/investigations/E1/e1.log 2>&1`
3. Le journal indique l'avancement (horodaté). Durée estimée : plusieurs
   heures, dont une grande partie pour les deux références. Surveiller sans
   interrompre. Si le script échoue, on peut corriger **une erreur de
   programmation du script** (pas du package) et le relancer : décrire la
   correction dans le rapport.

### B2. Fichiers produits (dans `dev/investigations/E1/`)
- `e1_results.csv` : une ligne par réglage et par type de poids ;
- `e1_reference_check.csv` : contrôle de la référence à 1e-9 ;
- `reference_model_adaptive.csv`, `reference_model_standard.csv` : gènes et
  nombre de SNPs du modèle de référence ;
- `reference_adaptive.rds`, `reference_standard.rds` : **ne pas les versionner**
  (volumineux) : ajouter `dev/investigations/*/*.rds` à `.gitignore`.

### B3. Rapport `dev/investigations/E1/rapport-E1.md`
En français, avec les chiffres bruts :
1. Conditions : nombre de cœurs, version de R, durée totale, machine libre ou non.
2. **Contrôle de la référence** : le tableau complet de `e1_reference_check.csv`.
   La référence est validée si `SNPs_different` vaut 0 et si les MIC coïncident
   (écart relatif < 1e-6) ; sinon le dire clairement.
3. **Un tableau par type de poids**, une ligne par réglage, avec : durée
   totale (min), durée exploration / raffinement, itérations, modèles raffinés,
   α et λ retenus, `same_model_as_reference`, nombre de gènes et de SNPs,
   gènes manquants / en plus par rapport à la référence,
   `SNPs_different_best`, `max_abs_dbeta_best`, `SNPs_misclassified_grid_pass1`.
4. Les gènes et nombres de SNPs du modèle de référence, pour chaque type de
   poids, comparés au tableau 6 du papier (fichiers
   `paper/application/results_mpsg/*.RData`).
5. Observations factuelles, puis **une recommandation argumentée** du réglage
   par défaut selon le critère de la décision 22 (le plus rapide qui retrouve
   les gènes de la référence et des SNPs identiques ou presque), en indiquant
   s'il est plus rapide que « paper (own grid) ». Ne modifier aucune valeur
   par défaut : la décision revient au mainteneur.

### B4. Indexation
`git add dev/investigations/E1/` (sans les `.rds` ni le `.log`) et `.gitignore`.
Message de commit dans `dev/rapports/07b-commit-message.txt` :
```
Investigation E1: precision and computation time of the engine settings
```
