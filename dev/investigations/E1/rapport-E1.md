# Investigation E1 — précision et temps de calcul des réglages du moteur

Script : `dev/investigations/E1/e1.R` (non modifié). Décisions 15, 20 à 22.
Package installé : 1.1.9000, commit `6e3ce7b` (partie A de l'étape 7 incluse).

## 1. Conditions

| | |
|---|---|
| Machine | Windows 11 Pro, 16 cœurs logiques, 64 Go de RAM |
| Cœurs utilisés | 15 (`detectCores() - 1`, cluster socket) |
| R | 4.6.2 (2026-10-29 ucrt) |
| Données | 331 gènes, 3 707 SNPs |
| Lancement / fin | 05/12/2026 02:29:35 → 05:14:48, soit **2 h 45 min** |
| Machine libre | Oui : aucun autre calcul. Charge CPU de 7 à 20 % avant le lancement (applications de bureau ouvertes : navigateur, messagerie, Spotify) |

**Exécution interrompue précédente.** Un premier lancement (04/12/2026, 20:00)
s'est arrêté à 21:29 pendant le réglage « two_step 1e-4 sf10 », avec une
erreur de connexion d'un worker (`unserialize(socklist[[n]])`). Le journal
système Windows montre que la cause est un **redémarrage automatique par
Windows Update** (événement 1074, `MoUsoCoreWorker.exe`, « Service pack
(Planifié) », 21:29:09). Ce n'est donc ni une erreur du script ni une erreur
du package. Le script a été relancé sans modification. Les trois réglages
terminés lors du premier lancement donnent les mêmes MIC à toutes les
décimales lors du second : 7,29939630068255 ; 7,40584127061021 ;
7,41119777889884. Les durées sont proches : 2,80 / 8,10 / 11,61 min, contre
2,77 / 8,66 / 11,62 min. La référence adaptative a pris 61,9 min la première
fois et 66,7 min la seconde.

Durées détaillées (journal) : référence adaptative 66,7 min, référence
standard 22,9 min. Les 20 autres réglages totalisent environ 76 min.

## 2. Contrôle de la référence (`e1_reference_check.csv`)

Le modèle retenu par la référence (tolérance 1e-7 / 1e-6, démarrage à chaud)
et ses deux voisins sur la grille de λ sont recalculés depuis zéro à 1e-9 / 1e-8.

| weights | model | alpha | lambda | selected_by_reference | MIC_ref | MIC_1e9 | écart relatif | converged_1e9 | SNPs_different | max_abs_dbeta |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| adaptive | 13 | 0.1 | 238.3986 | FALSE | 7.61844473 | 7.61844670 | 2.59e-07 | TRUE | 0 | 9.31e-06 |
| adaptive | 14 | 0.1 | 302.5185 | TRUE | 7.42076368 | 7.42076505 | 1.86e-07 | TRUE | 0 | 1.03e-05 |
| adaptive | 15 | 0.1 | 383.8842 | FALSE | 7.61317108 | 7.61317205 | 1.28e-07 | TRUE | 0 | 7.11e-06 |
| standard | 256 | 0.9 | 68.4091 | FALSE | 8.30504760 | 8.30504773 | 1.57e-08 | TRUE | 0 | 8.30e-06 |
| standard | 257 | 0.9 | 86.8085 | TRUE | 7.97816920 | 7.97816997 | 9.66e-08 | TRUE | 0 | 1.03e-05 |
| standard | 258 | 0.9 | 110.1566 | FALSE | 8.06480712 | 8.06480879 | 2.07e-07 | TRUE | 0 | 8.93e-06 |

**La référence est validée pour les deux types de poids** : `SNPs_different = 0`
partout, écarts relatifs de MIC compris entre 1,6e-8 et 2,6e-7 (< 1e-6). Aucun
des 270 modèles de chaque référence n'a manqué de converger.

Limite du contrôle : il ne porte que sur les voisins de même α. Pour les poids
adaptatifs, le concurrent principal se trouve sur un autre α (§ 3.1, modèle 103,
α = 0,4) : il n'a pas été recalculé à 1e-9. Son écart de MIC avec le modèle
retenu (4,8e-3) est cependant environ 10 000 fois plus grand que la précision
mesurée de la référence (~1e-6).

## 3. Résultats par type de poids (`e1_results.csv`)

Tous les réglages sauf « paper (own grid) » utilisent la grille de la référence
(λ_max exact, α = 0,1 à 0,9, 30 λ, ratio 1e-3, soit 270 modèles).
`SNPs_different_best` et `max_abs_dbeta_best` comparent le modèle retenu par le
réglage à celui de la référence. `SNPs_misclassified_grid_pass1` compte, sur
les 270 modèles de la première passe (exploration), les SNPs dont le statut
nul ou non nul diffère de la référence.

### 3.1 Poids adaptatifs

| Réglage | Durée (min) | Explor. (min) | Raffin. (min) | Itér. explor. | Itér. raffin. | Modèles raffinés | α | λ | MIC | Même modèle que réf. | Gènes | SNPs | Gènes manquants | Gènes en plus | SNPs_different_best | max_abs_dbeta_best | SNPs_misclassified_grid_pass1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| paper (same grid) | 2.77 | 2.77 | 0.00 | 64981 | 0 | 0 | 0.2 | 164.08 | 7.29940 | FALSE | 15 | 476 | — | RPA3 RORB CASC1 | 57 | 7.60e-02 | 10616 |
| single 1e-4 warm | 8.66 | 8.65 | 0.00 | 165405 | 0 | 0 | 0.4 | 114.15 | 7.40584 | FALSE | 16 | 423 | — | RPA3 CUL1 RORB CASC1 | 108 | 1.06e-01 | 663 |
| single 1e-5 warm | 11.62 | 11.61 | 0.00 | 226065 | 0 | 0 | 0.4 | 114.15 | 7.41120 | FALSE | 16 | 423 | — | RPA3 CUL1 RORB CASC1 | 108 | 1.06e-01 | 135 |
| two_step 1e-4 sf10 | 3.32 | 2.58 | 0.73 | 47832 | 15545 | 27 | 0.4 | 114.15 | 7.40336 | FALSE | 16 | 422 | — | RPA3 CUL1 RORB CASC1 | 109 | 1.06e-01 | 4890 |
| two_step 1e-4 sf100 | 1.68 | 0.44 | 1.24 | 7739 | 24224 | 29 | 0.4 | 114.15 | 7.40334 | FALSE | 16 | 422 | — | RPA3 CUL1 RORB CASC1 | 109 | 1.06e-01 | 24382 |
| two_step 1e-4 sf1000 | 1.79 | 0.06 | 1.72 | 270 | 30274 | 51 | 0.1 | 302.52 | 7.40984 | TRUE | 12 | 509 | — | — | 6 | 6.30e-03 | 153077 |
| two_step 1e-5 sf10 | 9.49 | 8.70 | 0.78 | 165405 | 16884 | 27 | 0.1 | 302.52 | 7.42047 | TRUE | 12 | 511 | — | — | 0 | 5.84e-04 | 663 |
| two_step 1e-5 sf100 | 3.79 | 2.58 | 1.20 | 47832 | 26935 | 27 | 0.4 | 114.15 | 7.41858 | FALSE | 16 | 424 | — | RPA3 CUL1 RORB CASC1 | 107 | 1.06e-01 | 4890 |
| two_step 1e-5 sf1000 | 1.92 | 0.43 | 1.48 | 7739 | 29000 | 29 | 0.4 | 114.15 | 7.40418 | FALSE | 16 | 422 | — | RPA3 CUL1 RORB CASC1 | 109 | 1.06e-01 | 24382 |
| paper (own grid) | 3.14 | 2.91 | 0.00 | 68436 | 0 | 0 | 0.2 | 163.15 | 7.29050 | NA | 15 | 476 | — | RPA3 RORB CASC1 | NA | NA | NA |
| REFERENCE (1e-7) | 66.65 | 66.61 | 0.00 | 1200576 | 0 | 0 | 0.1 | 302.52 | 7.42076 | TRUE | 12 | 511 | — | — | 0 | 0.00e+00 | 0 |

### 3.2 Poids standard

| Réglage | Durée (min) | Explor. (min) | Raffin. (min) | Itér. explor. | Itér. raffin. | Modèles raffinés | α | λ | MIC | Même modèle que réf. | Gènes | SNPs | Gènes manquants | Gènes en plus | SNPs_different_best | max_abs_dbeta_best | SNPs_misclassified_grid_pass1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| paper (same grid) | 1.04 | 1.03 | 0.00 | 24408 | 0 | 0 | 0.9 | 86.81 | 7.77652 | TRUE | 10 | 515 | GLB1 PLA2G6 | — | 38 | 2.67e-02 | 30917 |
| single 1e-4 warm | 3.69 | 3.69 | 0.00 | 63356 | 0 | 0 | 0.9 | 86.81 | 7.94936 | TRUE | 12 | 547 | — | — | 4 | 5.77e-03 | 958 |
| single 1e-5 warm | 7.04 | 7.03 | 0.00 | 129117 | 0 | 0 | 0.9 | 86.81 | 7.97126 | TRUE | 12 | 550 | — | — | 1 | 5.27e-04 | 112 |
| two_step 1e-4 sf10 | 1.47 | 1.06 | 0.41 | 17182 | 8300 | 27 | 0.9 | 86.81 | 7.95817 | TRUE | 12 | 548 | — | — | 3 | 6.94e-03 | 7346 |
| two_step 1e-4 sf100 | 1.07 | 0.19 | 0.87 | 2642 | 15849 | 32 | 0.9 | 86.81 | 7.95844 | TRUE | 12 | 548 | — | — | 3 | 8.03e-03 | 31102 |
| two_step 1e-4 sf1000 | 1.67 | 0.06 | 1.60 | 270 | 21121 | 85 | 0.9 | 86.81 | 7.95991 | TRUE | 12 | 548 | — | — | 3 | 7.34e-03 | 364183 |
| two_step 1e-5 sf10 | 4.18 | 3.71 | 0.46 | 63356 | 10021 | 27 | 0.9 | 86.81 | 7.97132 | TRUE | 12 | 550 | — | — | 1 | 6.26e-04 | 958 |
| two_step 1e-5 sf100 | 1.88 | 1.06 | 0.81 | 17182 | 19111 | 27 | 0.9 | 86.81 | 7.97135 | TRUE | 12 | 550 | — | — | 1 | 6.63e-04 | 7346 |
| two_step 1e-5 sf1000 | 1.70 | 0.20 | 1.48 | 2642 | 27767 | 32 | 0.9 | 86.81 | 7.97135 | TRUE | 12 | 550 | — | — | 1 | 1.15e-03 | 31102 |
| paper (own grid) | 1.25 | 1.02 | 0.00 | 23935 | 0 | 0 | 0.9 | 84.81 | 7.77609 | NA | 10 | 521 | GLB1 PLA2G6 | — | NA | NA | NA |
| REFERENCE (1e-7) | 22.91 | 22.88 | 0.00 | 387820 | 0 | 0 | 0.9 | 86.81 | 7.97817 | TRUE | 12 | 551 | — | — | 0 | 0.00e+00 | 0 |

### 3.3 Complément : erreur de MIC de chaque réglage

Calcul hors script, à partir de `reference_*.rds`. On compare le MIC du modèle
retenu par le réglage au MIC de la référence **pour le même modèle** (même α, même λ).

| Poids | Réglage | Modèle retenu (indice) | MIC réglage | MIC réf. même modèle | Écart |
| --- | --- | --- | --- | --- | --- |
| adaptive | paper (same grid) | 43 | 7.29940 | 7.46139 | −0.16199 |
| adaptive | single 1e-4 warm | 103 | 7.40584 | 7.42558 | −0.01974 |
| adaptive | single 1e-5 warm | 103 | 7.41120 | 7.42558 | −0.01438 |
| adaptive | two_step 1e-4 sf10 | 103 | 7.40336 | 7.42558 | −0.02222 |
| adaptive | two_step 1e-4 sf100 | 103 | 7.40334 | 7.42558 | −0.02224 |
| adaptive | two_step 1e-4 sf1000 | 14 | 7.40984 | 7.42076 | −0.01093 |
| adaptive | two_step 1e-5 sf10 | 14 | 7.42047 | 7.42076 | −0.00029 |
| adaptive | two_step 1e-5 sf100 | 103 | 7.41858 | 7.42558 | −0.00700 |
| adaptive | two_step 1e-5 sf1000 | 103 | 7.40418 | 7.42558 | −0.02140 |
| standard | paper (same grid) | 257 | 7.77652 | 7.97817 | −0.20165 |
| standard | single 1e-4 warm | 257 | 7.94936 | 7.97817 | −0.02881 |
| standard | single 1e-5 warm | 257 | 7.97126 | 7.97817 | −0.00691 |
| standard | two_step 1e-4 sf10 | 257 | 7.95817 | 7.97817 | −0.02000 |
| standard | two_step 1e-4 sf100 | 257 | 7.95844 | 7.97817 | −0.01973 |
| standard | two_step 1e-4 sf1000 | 257 | 7.95991 | 7.97817 | −0.01826 |
| standard | two_step 1e-5 sf10 | 257 | 7.97132 | 7.97817 | −0.00685 |
| standard | two_step 1e-5 sf100 | 257 | 7.97135 | 7.97817 | −0.00682 |
| standard | two_step 1e-5 sf1000 | 257 | 7.97135 | 7.97817 | −0.00682 |

Meilleur modèle de chaque α dans la référence :

| α | Adaptatifs : λ | MIC | gènes | SNPs | Standard : λ | MIC | gènes | SNPs |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0.1 | 302.52 | **7.420764** | 12 | 511 | 114.29 | 11.175828 | 7 | 881 |
| 0.2 | 164.08 | 7.461391 | 17 | 512 | 116.59 | 11.034823 | 7 | 857 |
| 0.3 | 133.44 | 7.451648 | 16 | 465 | 119.45 | 10.802183 | 7 | 818 |
| 0.4 | 114.15 | 7.425580 | 16 | 425 | 123.05 | 10.514520 | 7 | 769 |
| 0.5 | 101.33 | 7.463488 | 16 | 398 | 79.25 | 10.096734 | 10 | 870 |
| 0.6 | 72.30 | 7.499254 | 29 | 456 | 65.35 | 9.666500 | 17 | 854 |
| 0.7 | 66.04 | 7.509933 | 30 | 439 | 87.93 | 9.048873 | 10 | 696 |
| 0.8 | 60.79 | 7.520219 | 31 | 425 | 75.38 | 8.521731 | 15 | 661 |
| 0.9 | 56.31 | 7.529037 | 32 | 413 | 86.81 | **7.978169** | 12 | 551 |

Écart entre le meilleur et le deuxième modèle de la grille : 4,82e-3 pour les
poids adaptatifs (modèle 14, α = 0,1, contre modèle 103, α = 0,4 ; écart
relatif 6,5e-4), et 8,66e-2 pour les poids standard (modèle 257 contre 258).

## 4. Modèle de référence et tableau 6 du papier

Nombre de SNPs non nuls par gène. « Papier » : fichiers
`paper/application/results_mpsg/RESULTS_MetaPSG_Best_Model*.RData`.

**Poids adaptatifs**

| Gène | Papier | Référence |
| --- | --- | --- |
| NEGR1 | 33 | 36 |
| TGFBR3 | 19 | 25 |
| NPAS2 | 13 | 18 |
| IL18RAP | 3 | 3 |
| UGT1A8 | 8 | 9 |
| GLB1 | 6 | 7 |
| RPA3 | 2 | — |
| EGFR | 28 | 30 |
| EBF2 | 11 | 18 |
| LRRN6C | 101 | 109 |
| RORB | 5 | — |
| BCAT1 | 13 | 16 |
| CASC1 | 3 | — |
| RORA | 188 | 196 |
| FTO | 43 | 44 |
| **Total** | **15 gènes, 476 SNPs** | **12 gènes, 511 SNPs** |

**Poids standard**

| Gène | Papier | Référence |
| --- | --- | --- |
| NEGR1 | 31 | 35 |
| TGFBR3 | 14 | 22 |
| NPAS2 | 14 | 16 |
| GLB1 | — | 3 |
| EGFR | 36 | 36 |
| EBF2 | 17 | 22 |
| LRRN6C | 120 | 120 |
| BCAT1 | 11 | 14 |
| PARP2 | 1 | 1 |
| RORA | 225 | 226 |
| FTO | 52 | 55 |
| PLA2G6 | — | 1 |
| **Total** | **10 gènes, 521 SNPs** | **12 gènes, 551 SNPs** |

« paper (own grid) » retrouve exactement les nombres de gènes et de SNPs du
papier : 15 gènes et 476 SNPs (adaptatifs), 10 gènes et 521 SNPs (standard).
Ses gènes en plus ou en moins par rapport à la référence sont exactement ceux
des listes publiées. Les nombres de SNPs gène par gène de « paper (own grid) »
n'ont pas été enregistrés par le script : seuls les totaux et les listes de
gènes ont été comparés.

## 5. Observations et recommandation

### Observations

1. **Les réglages imprécis sous-estiment le MIC, toujours dans le même sens.**
   Les 18 écarts du § 3.3 sont tous négatifs. Ils valent environ −0,16 à −0,20
   pour « paper », −0,011 à −0,029 pour une tolérance stricte de 1e-4, et
   −0,0003 à −0,021 pour 1e-5. À 1e-5, l'erreur reste de −0,007 pour les poids
   standard, quel que soit le réglage.
2. **Poids standard** : tous les réglages sauf « paper » retiennent le modèle
   de la référence, avec les 12 mêmes gènes et 1 à 4 SNPs différents (1 SNP à
   1e-5, 3 à 4 à 1e-4). « paper » (les deux grilles) perd GLB1 et PLA2G6, et
   diffère de 38 SNPs sur la grille commune. L'écart entre les deux meilleurs
   modèles (0,087) est plus grand que toutes les erreurs de MIC observées,
   sauf celles de « paper ».
3. **Poids adaptatifs** : il y a un quasi-ex æquo entre le modèle 14
   (α = 0,1 ; 12 gènes, 511 SNPs) et le modèle 103 (α = 0,4 ; 16 gènes,
   425 SNPs). Leurs MIC exacts ne diffèrent que de 0,0048, moins que l'erreur
   de MIC de presque tous les réglages. Sur les neuf réglages de la grille
   commune, six retiennent le modèle 103 : 4 gènes en plus (RPA3, CUL1, RORB,
   CASC1) et 107 à 109 SNPs différents. « paper » retient le modèle 43
   (α = 0,2). Seuls deux réglages retrouvent la référence :
   - « two_step 1e-5 sf10 » : erreur de MIC de −0,0003, plus petite que
     l'écart de 0,0048. 0 SNP différent ; 9,49 min.
   - « two_step 1e-4 sf1000 » : erreur de −0,011, plus grande que l'écart.
     Sa précision ne garantit pas ce résultat : « two_step 1e-5 sf100 » et
     « sf1000 », dont la tolérance stricte est plus fine, échouent. 6 SNPs
     différents ; 1,79 min.
4. **Une tolérance stricte de 1e-5 ne suffit pas à rendre le choix stable** :
   avec la même tolérance stricte, sf10 retient le modèle 14 et sf100 ou
   sf1000 le modèle 103. Le point de départ du raffinement change la solution
   à laquelle l'algorithme s'arrête, et donc le MIC, de plus de 0,0048.
5. **Avec `screen_factor = 1000` et une tolérance stricte de 1e-4, il n'y a en
   pratique pas d'exploration** : 270 itérations pour 270 modèles, soit une
   itération par modèle (tolérance d'exploration 1e-1). Le classement des
   candidats est alors peu informatif. Le garde-fou fait raffiner 51 modèles
   (adaptatifs) et 85 modèles (standard), contre 27 à 32 ailleurs.
6. **Durées** : le raffinement prend 0,4 à 1,7 min pour 27 à 85 modèles.
   L'exploration domine dès que `screen_factor` vaut 10. Les réglages
   « single » sont les plus lents (3,7 à 11,6 min). Référence pour la
   comparaison : « paper (own grid) » prend 3,14 min (adaptatifs) et 1,25 min
   (standard).
7. La partie A (candidats les plus coûteux d'abord) n'est pas évaluée
   séparément ici : E1 ne compare pas les deux ordres de distribution.

### Réglages satisfaisant le critère de la décision 22

Critère : retrouver les gènes de la référence et des SNPs identiques ou
presque, pour les deux types de poids.

| Réglage | Adaptatifs | Standard | Plus rapide que « paper (own grid) » ? |
| --- | --- | --- | --- |
| two_step 1e-4 sf1000 | 1,79 min, 6 SNPs diff. | 1,67 min, 3 SNPs diff. | oui pour les adaptatifs (1,79 < 3,14), **non** pour les standard (1,67 > 1,25) |
| two_step 1e-5 sf10 | 9,49 min, 0 SNP diff. | 4,18 min, 1 SNP diff. | **non** (×3,0 et ×3,3) |

Aucun autre réglage ne satisfait le critère pour les poids adaptatifs.

### Recommandation

Appliqué à la lettre, le critère désigne « two_step 1e-4 sf1000 ». **Je
recommande de ne pas le retenir comme valeur par défaut.** Sa réussite sur les
poids adaptatifs n'est pas expliquée par sa précision : erreur de MIC de 0,011,
deux fois l'écart à départager. Et son exploration est quasi inexistante
(observation 5). Sur d'autres données, il peut aussi bien retenir le mauvais
modèle.

**Option recommandée : une expérience complémentaire courte (E1-bis) avant de
fixer les défauts.** Il s'agirait de tester des tolérances strictes plus
fines : « two_step » à 1e-6 / 1e-5 (et éventuellement 1e-7 / 1e-6) avec
`screen_factor` 10, 100 et 1000, sur la même grille. On réutiliserait les
références enregistrées dans `reference_*.rds`, ce qui évite de les recalculer
(environ 90 min). Ce serait un nouveau script, que je n'ai pas écrit. Motif :
l'exploration est déjà rapide avec sf100 (0,2 à 0,4 min) et le raffinement ne
porte que sur une trentaine de modèles. Une tolérance stricte plus fine
pourrait donc réduire l'erreur de MIC sous 0,0048 pour un surcoût de quelques
minutes, et donner un réglage à la fois correct pour une bonne raison et
proche du temps de « paper ». Les résultats ci-dessus ne permettent pas
d'affirmer que ce sera le cas : c'est ce que l'expérience mesurerait.

Autres options :
- **Décider dès maintenant « two_step 1e-5 sf10 »** : seul réglage correct pour
  les deux poids avec une erreur de MIC inférieure à l'écart à départager. Mais
  il est environ 3 fois plus lent que « paper », ce qui manque l'objectif de
  la décision 22. Et l'observation 4 montre qu'une tolérance de 1e-5 n'est pas
  stable selon le point de départ.
- **Revoir la façon de départager les candidats** (par exemple, raffiner les
  meilleurs candidats de tous les α à une tolérance plus fine avant la
  comparaison finale). C'est une question de conception, hors des décisions
  actuelles : je la signale sans la proposer comme défaut.

Aucune valeur par défaut n'a été modifiée.
