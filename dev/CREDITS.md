# Dependencies, borrowed methods and credits

Register kept up to date at every step (see `CLAUDE.md`). It will be used to
write the "References" sections of the documentation and of the vignette.

## R packages used by MPSG

| Package | Use | Field in `DESCRIPTION` | License | Notes |
|---|---|---|---|---|
| stats, utils, parallel | computations, parallelism of the engines and of the legacy functions | Imports | part of R (GPL-2 \| GPL-3) | no constraint |
| testthat | tests | Suggests | MIT | no constraint |
| ggplot2 | plots (`plot.mpsg_fit`); checked with `requireNamespace()`, with a clear error message if missing | Suggests | MIT | no constraint; Wickham H (2016). *ggplot2: Elegant Graphics for Data Analysis*. Springer-Verlag New York. |

foreach (Apache License 2.0) and doParallel (GPL-2), used by the legacy
functions up to version 1.1.9000, are no longer dependencies: the legacy
functions now use the package parallel.

Development tools (not dependencies): roxygen2 (documentation), Rcpp and
RcppArmadillo (only `dev/verification/make_reference_15genes.R`, which
recompiles the code of tag `v1.1`).

No code is copied from other packages.

## Methods borrowed from publications (ideas, not code)

| Method | Where in MPSG | Reference |
|---|---|---|
| ADMM, stopping criterion, residual balancing of rho | solvers (`.admm`, `metapsg_gv`, group-wise `.v2_admm_group`) | Boyd S, Parikh N, Chu E, Peleato B, Eckstein J (2011). Distributed optimization and statistical learning via the alternating direction method of multipliers. *Foundations and Trends in Machine Learning*, 3(1), 1-122. |
| Proximal operator of the sparse group penalty (row-wise, then group-wise shrinkage) | `prox_L21`, `prox_G21` | Jenatton R, Mairal J, Obozinski G, Bach F (2011). Proximal methods for hierarchical sparse coding. *JMLR*, 12, 2297-2334. |
| Warm starts along the lambda path; smallest lambda giving an empty model from the optimality conditions | `.mpsg_engine`, `.lambda_max_kkt`, `.v2_fit` | Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for generalized linear models via coordinate descent. *Journal of Statistical Software*, 33(1), 1-22. Simon N, Friedman J, Hastie T, Tibshirani R (2013). A sparse-group lasso. *Journal of Computational and Graphical Statistics*, 22(2), 231-245. |
| Exact threshold of nullity of a group (a group is zero if and only if lambda >= lambda_max,g(alpha)), used by the group-wise engine to skip null groups and to set the top of the grid | `.v2_prep_group`, `.v2_fit` | Simon N, Friedman J, Hastie T, Tibshirani R (2013). A sparse-group lasso. *Journal of Computational and Graphical Statistics*, 22(2), 231-245. |
| Least squares approximation and information criterion | MIC | Wang H, Leng C (2007). Unified lasso estimation by least squares approximation. *JASA*, 102(479), 1039-1048. He Q, Zhang HH, Avery CL, Lin DY (2016). Sparse meta-analysis with high-dimensional data. *Biostatistics*, 17(2), 205-220. |
| Adaptive weights | `f_weight_*_per_group` | Zou H (2006). The adaptive lasso and its oracle properties. *JASA*, 101(476), 1418-1429. |
| Artificial blocks cut the precision, chosen on the scaled precision (for joint estimates, the LD matrix: V^-1 is proportional to X'X); blocks of LD with the LD between blocks neglected | `mpsg_data()` (`block_threshold`, `blocks = "auto"`), `set_blocks()`, `.pair_pcor`, `.apply_partition`, `prec_from` of the group-wise engine; documented in the section "Artificial blocks" of `mpsg_data()` | Yang J, Ferreira T, Morris AP, Medland SE, et al. (2012). Conditional and joint multiple-SNP analysis of GWAS summary statistics identifies additional variants influencing complex traits. *Nature Genetics*, 44(4), 369-375. doi:10.1038/ng.2213 (X'X rebuilt from the LD). Berisa T, Pickrell JK (2016). Approximately independent linkage disequilibrium blocks in human populations. *Bioinformatics*, 32(2), 283-285. doi:10.1093/bioinformatics/btv546 (LD blocks). Zhu X, Stephens M (2017). Bayesian large-scale multiple regression with summary statistics from genome-wide association studies. *The Annals of Applied Statistics*, 11(3), 1561-1592. doi:10.1214/17-AOAS1046 (marginal estimates: V close to S R S). Methods and results only; no code used. |
| Textbook results used for the artificial blocks | same as above | Covariance of least-squares estimates; asymptotic covariance of maximum likelihood estimates in generalized linear models (McCullagh P, Nelder JA (1989). *Generalized Linear Models*, 2nd ed., Chapman and Hall); inverse covariance and partial correlations, block inverse and Schur complement (Lauritzen SL (1996). *Graphical Models*, Oxford University Press; Horn RA, Johnson CR (2013). *Matrix Analysis*, 2nd ed., Cambridge University Press). |

Colours of the plots: two colours of the colour-blind safe palette of Okabe M,
Ito K (2008), *Color Universal Design (CUD): how to make figures and
presentations that are friendly to colorblind people*
(https://jfly.uni-koeln.de/color/), the viridis scale of ggplot2 (Garnier S
et al., viridis, MIT) and the ColorBrewer palette "Dark2" of ggplot2 (Brewer CA,
https://colorbrewer2.org, Apache License 2.0). The placement of the labels of the Manhattan plot
(greedy placement on rows, without overlap) is written for MPSG (no ggrepel).

The eigen-decomposition used for the update of B is standard linear algebra
(no citation needed). So are the detection of exact blocks of a covariance
matrix (connected components of its non-zero entries, `.components`) and the
reconstruction of covariances from correlations and standard errors
(`mpsg_data`). The ad hoc post-selection filter (`mpsg_data`, `mpsg_fit`) is
the one of Sugier et al. (2025).

## Data

Example and application data: summary statistics derived from the CECILE study
and from the French studies of the EPITHYR consortium (CATHY, Young-thyr, E3N).
Acknowledgments to be included in the documentation of the dataset: we thank
Pascal Guénel, principal investigator of the CECILE and CATHY studies, and
Florent de Vathaire, principal investigator of the Young-thyr study.
