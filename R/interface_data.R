# Preparation of the data: mpsg_data(), set_blocks()
#
# The object of class "mpsg_data" keeps the small information only: names,
# sizes, estimates and standard errors, mode of every (group, study) pair,
# blocks, statistics of the ad hoc filter. The correlation (or covariance)
# matrices are not copied: for every (group, study) pair in mode ND, the object
# keeps a reference to the matrix given by the user (in memory) or the path of
# its file, with the positions of the variables of the group in this matrix
# and the transformations to apply (correlations to covariances, regularization).
# The matrix is read again, by the process that needs it, when it is needed
# (see .lazy_cov).

#' Prepare the data for MPSG
#'
#' Checks, aligns and prepares the summary statistics of several studies for
#' [mpsg_fit()]: estimated effects (`beta`) and their standard errors (`se`)
#' for variables grouped in groups, and, optionally, the correlations between
#' the estimates of the variables of each group in each study. No computation
#' of the method is done here.
#'
#' @section Input formats:
#' `sumstats` is either
#' * a data frame in **long format**, one row per variable and study, with
#'   the columns `variable`, `group`, `study`, `beta`, `se` and, optionally,
#'   `chr` (chromosome) and `pos` (position in base pairs); or
#' * a list in **wide format** with the elements `beta` and `se` (numeric
#'   matrices, one row per variable and one column per study, the columns
#'   named by the studies and the rows by the variables), `group` (vector
#'   giving the group of each row) and, optionally, `chr` and `pos` (vectors,
#'   one value per row).
#'
#' The format is recognised automatically. A variable is identified by its
#' group and its name. Studies without names (wide format without column
#' names) are called `study_1`, `study_2`, ...
#'
#' @section Chromosome and position:
#' `chr` and `pos` are optional, but must be given together and for all the
#' variables. `pos` must contain positive whole numbers; `chr` may be given as
#' numbers or as text (`"1"`, `"chr1"` and `1` are the same chromosome; `"X"`,
#' `"Y"`, `"MT"` are accepted). A variable must have the same chromosome and
#' position in all the studies. When they are given, the variables of a group
#' are ordered by position, the chromosome of the group and its first and last
#' positions are deduced from its variables (with a warning if a group has
#' variables on several chromosomes), and the Manhattan plot of
#' [plot.mpsg_fit()] uses a genomic axis. Otherwise the variables of a group
#' are kept in the order in which they first appear.
#'
#' @section Vocabulary:
#' * **Covariance** V: the covariance matrix of the estimates of a group in a
#'   study (of the summary statistics), as supplied with `cov`.
#' * **Precision**: its inverse, V^-1, as supplied with `prec`.
#' * For joint estimates, the precision scaled to unit diagonal is the
#'   correlation matrix of the variables in the data (the linkage
#'   disequilibrium, or LD, matrix for SNPs): the precision mirrors the
#'   covariance of the data, and the covariance of the estimates mirrors its
#'   inverse.
#'
#' @section Correlations between the estimates:
#' The estimates are assumed to be **joint** estimates: all the variables of a
#' group are in the same regression model, and their estimates are
#' correlated. These correlations are given, for every study and every group,
#' as covariances (`cov`), as correlations (`cor`) or as precisions (`prec`,
#' the inverse of the covariance matrix), only one of the three. With `cor`,
#' the covariance of the estimates of variables `i` and `j` is
#' `se_i * se_j * cor(i, j)`. `cor` holds the correlations between the
#' estimates themselves, not a reference panel of correlations between the
#' variables.
#'
#' MPSG uses the covariance V only through its inverse, the precision V^-1.
#' Give `prec` when the precision is what is available, or when the groups
#' are large and cut into artificial blocks (see the section *Artificial
#' blocks*): the precision is then used as given, without any inversion
#' (except for the comparison with `se^2`, see the section *Checks*), and the
#' artificial blocks are chosen on it and take its diagonal blocks directly.
#' Exact blocks are then the sets of variables with exactly zero precision
#' between them.
#'
#' `cov` (or `cor`, `prec`) is a list with one element per study, named by
#' the studies (or, without names, in the order of the studies); each element
#' is a list with one element per group, named by the groups, giving either a
#' matrix or the path of an `.rds` file containing the matrix. Each matrix
#' must have its rows and columns named by the variables; it may contain other
#' variables, which are ignored. Files are read when needed, one at a time:
#' the object keeps their paths, not the matrices.
#'
#' @section Mode of each group in each study:
#' * **ND** (non-diagonal): the matrix of the group is given and complete.
#' * **D** (diagonal): no matrix is given for the group in this study, or the
#'   matrix is incomplete (variables or values missing; a warning is given),
#'   or `mode = "diag"`. The estimates are then treated as uncorrelated, with
#'   variances `se^2`.
#'
#' The mode is chosen for every study separately: a group can be in mode ND in
#' one study and in mode D in another one.
#'
#' @section Checks:
#' * Variables must be present in all the studies; the other ones are removed,
#'   with a warning listing them (see `removed` in the object).
#' * When covariances are given, `se^2` is compared with their diagonal; a
#'   warning is given if the relative difference exceeds `1e-3` (the
#'   covariances are used).
#' * When a covariance matrix cannot be inverted (it is not of full rank), 1%
#'   of its diagonal is added to its diagonal, with a warning listing the
#'   groups concerned. A frequent cause is an empirical covariance of
#'   simulated draws (for example from `arm::sim()`): with k draws its rank is
#'   at most k - 1, and even when it can be inverted its inverse is biased
#'   upwards, which inflates the statistics of the ad hoc filter. Supply the
#'   covariance of the fitted model (for example `vcov(fit)`) instead; a
#'   vignette on the preparation of the data is planned.
#' * When precisions are given (`prec`), each matrix must be symmetric (a
#'   matrix that is not is used symmetrized, with a warning) and positive
#'   definite: otherwise `mpsg_data()` stops with an error, as a precision is
#'   never regularized. For groups of at most 1,000 variables, `se^2` is
#'   compared with the diagonal of the inverse of the precision (warning as
#'   for covariances; the precision is used); for larger groups this
#'   comparison, which needs an inversion, is not made.
#'
#' @section Exact blocks:
#' If, in a study, the variables of a group split into sets with exactly zero
#' correlations between them, the covariance matrix is block-diagonal. These
#' blocks (connected components of the non-zero correlations) are always
#' detected, study by study, and the computation is done block by block: the
#' result is the same as with the whole matrix, with less computation and
#' memory. Only exact zeros count; no correlation is set to zero unless
#' requested (see the section *Artificial blocks*). Exact blocks need not be
#' contiguous and may differ between studies.
#'
#' @section Artificial blocks (approximation):
#' To make the computation of large groups faster and lighter, the variables
#' of a group can be split into blocks. Unlike exact blocks, this is an
#' **approximation**. Nothing is done by default (`blocks = "none"`,
#' `block_threshold = NULL`).
#'
#' *What is cut.* MPSG uses the covariance matrix V of the estimates of a
#' group only through its inverse, the precision V^-1 (in the loss and in the
#' MIC: (B - beta_hat)' V^-1 (B - beta_hat)). Artificial blocks therefore
#' approximate the **precision**: within each block, the precision is kept
#' exactly (the diagonal block of V^-1); the terms of V^-1 that link two
#' different blocks are set to zero. The blocks are chosen, and the
#' approximation measured, on the *scaled precision* P (V^-1 scaled to unit
#' diagonal). The ad hoc filter is computed on the data as given and does not
#' depend on the blocks.
#'
#' *Why the precision.* For joint estimates (all the variables of a group in
#' the same regression model), the scaled precision is the matrix of
#' correlations between the variables themselves, i.e. the linkage
#' disequilibrium (LD) matrix for SNPs. In a linear model y = X beta + e (X:
#' matrix of the centred variables) with independent errors of variance
#' sigma^2, V = sigma^2 (X'X)^-1, so
#' V^-1 = X'X / sigma^2, and scaling X'X to unit diagonal gives the
#' correlation matrix of the columns of X (the same identity underlies the
#' joint analysis of Yang et al., 2012). Artificial blocks are thus LD
#' blocks, and the approximation neglects the LD between blocks, as in Berisa
#' and Pickrell (2016). The correlations of V itself are those of the inverse
#' of the LD matrix (minus the partial correlations between variables): they
#' can be tiny even when the LD is strong (about -1/m with a uniform LD over m
#' variables), which is why blocks are not chosen on V. Cutting V and
#' inverting each block would also change the precision within the blocks
#' (by the block inverse formula, the inverse of a block of V is the block of
#' V^-1 minus a Schur complement term); when the LD is truly block-diagonal,
#' both approaches agree.
#'
#' *Assumptions and limits.* With covariates, P is the LD after adjustment
#' for them (usually very close to the raw LD). For logistic regression, V is
#' approximately (X'WX)^-1 with W the diagonal matrix of p_i (1 - p_i); when
#' the effects are small, W is nearly constant and P is close to the LD (an
#' approximation). For Bayesian or penalized estimates (for example with a
#' Gaussian prior), the precision is X'WX plus the prior precision, i.e. the
#' LD plus a diagonal term. The identity holds for the LD of the sample used
#' to estimate the effects, not for a reference panel. For marginal estimates
#' (one variable at a time), it is V itself that is close to S R S, with S the
#' diagonal matrix of standard errors and R the LD (Zhu and Stephens, 2017);
#' MPSG assumes joint estimates.
#'
#' *Rules.* Artificial blocks are always the same in all the studies; they
#' are made on the variables of the group in their order (by position if
#' `chr` and `pos` are given, otherwise in the order of the data), by the
#' following rules, in this order:
#' 1. **Threshold** (`block_threshold = tau`): two variables are linked if
#'    the absolute value of P exceeds `tau` in at least one study; the blocks
#'    are the connected components of this graph (they need not be
#'    contiguous). The largest neglected value of P is at most `tau`; within
#'    a block nothing is changed. A threshold that separates nothing leaves
#'    the group unchanged.
#' 2. **Automatic split** (`blocks = "auto"`): every block (or group) larger
#'    than `max_group_size` variables is cut into contiguous blocks (in the
#'    order of its variables) of at most `max_block_size` variables. Among
#'    such partitions, MPSG chooses the one whose largest neglected value of
#'    |P| (maximum over the studies) is the smallest; ties are broken by the
#'    smallest number of blocks, then by the smallest sum of the squared
#'    neglected values of P, then by the most balanced blocks (for two
#'    blocks, the cut closest to the middle). The number of blocks is not
#'    fixed in advance: a few more blocks are used when this avoids cutting
#'    within strongly linked variables. A group of exactly `max_group_size`
#'    variables is not cut.
#' 3. **Blocks set with [set_blocks()]** for a group replace the blocks given
#'    by these rules for this group.
#'
#' In each study, the blocks used in the computation are the intersections of
#' the artificial blocks with the exact blocks. P is computed from the
#' covariance as used in the computation (after the regularization, if any),
#' or directly from the precision when it is given (`prec`); studies in mode
#' D are ignored. With covariances (or correlations), computing P needs the
#' inverse of the whole covariance of the group (exact block by exact block),
#' once, in `mpsg_data()`: for the groups cut, the diagonal blocks of the
#' precision are then kept in the object (for each study, a memory of the sum
#' of the squared sizes of the blocks) and used directly by [mpsg_fit()],
#' even when the covariances are read from files. With precisions given, the
#' diagonal blocks are read from them when needed. Diagonal blocks of a
#' positive definite matrix are positive definite: no new regularization is
#' needed.
#'
#' *Measures and warning.* For every group cut, the number and sizes of the
#' blocks, the share of correlation lost (sum, over the studies in mode ND,
#' of the squared values of P set to zero, divided by the sum of all the
#' squared values of P between different variables) and the largest
#' neglected correlation (largest absolute value of P set to zero, maximum
#' over the studies) are recorded: see [group_info()] and
#' [summary()][summary.mpsg_data]. Both measures are computed on the scaled
#' precision P. A warning is given when, in a group, the largest neglected
#' correlation is at least `warn_neglected` (0.5 by default) **or** the share
#' of correlation lost is at least `warn_lost` (0.2 by default); the warning
#' gives, for each group, the criteria reached. Both criteria are needed: a
#' group can lose most of its correlation without neglecting any large
#' correlation (many moderate correlations between the blocks, as with a
#' uniform LD), and conversely. Both thresholds are provisional and will be
#' recalibrated by simulations.
#'
#' @section Ad hoc filter:
#' The statistics of the ad hoc post-selection filter of Sugier et al. (2025)
#' are computed here, on the data as given, before any change of the
#' correlations (for instance by [set_blocks()]). For each group `g` with
#' `m_g` variables and each study `s`, `Q_s(g) = beta_s' V_s^-1 beta_s`, where
#' `V_s` is the covariance of the estimates (diagonal in mode D, regularized
#' if it had to be; with `prec`, `V_s^-1` is the precision given, used
#' directly). Under the null hypothesis of no association of the group
#' with the study, `Q_s(g)` follows a chi-squared distribution with `m_g`
#' degrees of freedom; the threshold is its quantile 0.95. [mpsg_fit()]
#' applies the filter to the groups selected by MPSG. The matrix used for
#' `Q_s(g)` (column `basis`) is the one given (`"as_given"`), its regularized
#' version (`"regularized"`) or the diagonal of the variances (`"diagonal"`).
#'
#' @param sumstats Summary statistics, in long or wide format (see the section
#'   *Input formats*).
#' @param n Numeric vector: number of individuals of each study, named by the
#'   studies or in the order of the studies.
#' @param cov,cor,prec Covariances, correlations or precisions (inverses of
#'   the covariance matrices) of the estimates of the variables of each group,
#'   in each study (see the section *Correlations between the estimates*).
#'   Give at most one of them. If all are `NULL`, all groups are in mode D.
#' @param mode `"auto"` (default): mode chosen for each group and study;
#'   `"diag"`: mode D everywhere (the correlations are ignored).
#' @param estimates `"joint"` (default) or `"marginal"`. The method is designed
#'   for joint estimates; with marginal estimates (each variable in its own
#'   model), a warning is given, as the method then estimates another target.
#' @param ld Optional correlations between the variables from a reference
#'   panel. Accepted and stored, but not used in this version (a warning is
#'   given).
#' @param blocks `"none"` (default): no automatic split; `"auto"`: groups (or
#'   blocks) larger than `max_group_size` variables are split into blocks of
#'   at most `max_block_size` variables (an approximation, see the section
#'   *Artificial blocks*).
#' @param block_threshold `NULL` (default) or a number `tau` in `[0, 1)`: the
#'   variables of each group are split into the connected components of the
#'   graph "absolute value of the scaled precision (for joint estimates, the
#'   correlation between the variables) above `tau` in at least one study",
#'   the terms of the precision between components being set to zero (an
#'   approximation, see the section *Artificial blocks*).
#' @param max_group_size,max_block_size With `blocks = "auto"`: size (number
#'   of variables) above which a group or block is split, and maximum size of
#'   the blocks of the split. Defaults 300 and 200.
#' @param warn_neglected A number in `[0, 1]` (default 0.5): a warning is
#'   given when the artificial blocks of a group (by `block_threshold`,
#'   `blocks = "auto"` or [set_blocks()]) neglect a correlation at least
#'   equal to this value in absolute value (value of the scaled precision,
#'   maximum over the studies; see the section *Artificial blocks*). Cutting
#'   strongly correlated variables can change the whole selection, not only
#'   that of the groups cut. The default value is provisional and will be
#'   recalibrated by simulations.
#' @param warn_lost A number in `[0, 1]` (default 0.2): a warning is also
#'   given when the artificial blocks of a group lose a share of correlation
#'   (computed on the scaled precision, see the section *Artificial blocks*)
#'   at least equal to this value. The default value is provisional and will
#'   be recalibrated by simulations.
#'
#' @return An object of class `"mpsg_data"`. Use `print()`, `summary()`,
#'   [study_info()] and [group_info()] to inspect it, [set_blocks()] to set
#'   blocks of a group yourself, and [mpsg_fit()] to fit the model.
#'
#' @references Sugier, P.-E., Asgari, Y., Sedki, M., Truong, T. and Liquet, B.
#'   (2025). Biostatistics, 26(1), kxaf037. \doi{10.1093/biostatistics/kxaf037}
#'
#' Berisa, T. and Pickrell, J. K. (2016). Approximately independent linkage
#'   disequilibrium blocks in human populations. Bioinformatics, 32(2),
#'   283-285. \doi{10.1093/bioinformatics/btv546}
#'
#' Yang, J., Ferreira, T., Morris, A. P., Medland, S. E. et al. (2012).
#'   Conditional and joint multiple-SNP analysis of GWAS summary statistics
#'   identifies additional variants influencing complex traits. Nature
#'   Genetics, 44(4), 369-375. \doi{10.1038/ng.2213}
#'
#' Zhu, X. and Stephens, M. (2017). Bayesian large-scale multiple regression
#'   with summary statistics from genome-wide association studies. The Annals
#'   of Applied Statistics, 11(3), 1561-1592. \doi{10.1214/17-AOAS1046}
#'
#' @seealso [mpsg_fit()], [set_blocks()], [study_info()], [group_info()]; [simulate_mpsg()] to
#'   simulate summary statistics with a known truth.
#'
#' @examples
#' # Two studies, two groups of three variables, long format
#' set.seed(1)
#' sumstats <- data.frame(
#'   variable = rep(paste0("v", 1:6), 2),
#'   group = rep(rep(c("A", "B"), each = 3), 2),
#'   study = rep(c("S1", "S2"), each = 6),
#'   beta = c(0.30, 0.25, 0.01, 0.02, -0.01, 0.00, 0.28, 0.22, -0.02, 0.01, 0.03, -0.01),
#'   se = 0.05
#' )
#' # correlations between the estimates of group A in study S1
#' R <- matrix(0.3, 3, 3, dimnames = list(paste0("v", 1:3), paste0("v", 1:3)))
#' diag(R) <- 1
#' dat <- mpsg_data(sumstats, n = c(S1 = 1000, S2 = 1200), cor = list(S1 = list(A = R)))
#' dat
#' summary(dat)
#' group_info(dat, "A")
#' @export
mpsg_data <- function(sumstats, n, cov = NULL, cor = NULL, prec = NULL, mode = c("auto", "diag"),
                      estimates = c("joint", "marginal"), ld = NULL, blocks = c("none", "auto"),
                      block_threshold = NULL, max_group_size = 300, max_block_size = 200, warn_neglected = 0.5,
                      warn_lost = 0.2) {
  mode <- match.arg(mode)
  estimates <- match.arg(estimates)
  blocks <- match.arg(blocks)
  .check_block_options(block_threshold, max_group_size, max_block_size)
  .check_warn_threshold(warn_neglected, "warn_neglected")
  .check_warn_threshold(warn_lost, "warn_lost")
  if (sum(!is.null(cov), !is.null(cor), !is.null(prec)) > 1) {
    stop("Give only one of 'cov' (covariances), 'cor' (correlations) and 'prec' (precisions) of the estimates.",
         call. = FALSE)
  }
  w <- .warn_log()
  if (estimates == "marginal") {
    w$add(NA, NA, "estimates", paste(
      "The estimates are declared marginal. This version of MPSG is designed for joint estimates",
      "(all the variables of a group in the same model); with marginal estimates, the method estimates",
      "another target and its results must be interpreted with caution."))
  }
  if (!is.null(ld)) {
    w$add(NA, NA, "ld", "'ld' is stored but not used in this version.")
  }

  # 1. summary statistics in long format, aligned
  long <- .as_long(sumstats)
  studies <- unique(long$study)
  S <- length(studies)
  w$set_studies(S)
  n <- .check_n(n, studies)
  al <- .align(long, studies)
  if (nrow(al$removed)) {
    shown <- utils::head(paste0(al$removed$variable, " (", al$removed$group, ")"), 10)
    w$add(al$removed$group, NA, "removed", paste0(
      nrow(al$removed), " variable(s) not present in all the studies removed: ", paste(shown, collapse = ", "),
      if (nrow(al$removed) > 10) ", ..." else "", " (see the element 'removed' of the object)."), aggregate = FALSE)
  }
  groups <- names(al$variables)
  G <- length(groups)
  loc <- .group_location(al$chr, al$pos, groups)
  multi <- groups[!is.na(loc$n_chr) & loc$n_chr > 1]
  if (length(multi)) {
    w$add(NA, NA, "chromosomes", paste0("Groups with variables on several chromosomes: ", .list_names(multi, 10), "."),
          aggregate = FALSE)
  }

  # 2. correlations
  type <- if (!is.null(cov)) "cov" else if (!is.null(cor)) "cor" else if (!is.null(prec)) "prec" else "none"
  mats <- switch(type, cov = cov, cor = cor, prec = prec, none = NULL)
  if (mode == "diag") mats <- NULL
  src <- .match_matrices(mats, type, studies, groups, w)

  # 3. mode, checks, exact blocks and statistics of the ad hoc filter, pair by pair
  pairs <- vector("list", G)
  names(pairs) <- groups
  adhoc <- vector("list", G)
  for (g in seq_len(G)) {
    vars <- al$variables[[g]]
    m <- length(vars)
    pg <- vector("list", S)
    names(pg) <- studies
    q <- numeric(S)
    basis <- character(S)
    for (s in seq_len(S)) {
      b <- al$beta[[g]][, s]
      se <- al$se[[g]][, s]
      x <- src[[s]][[groups[g]]]
      rec <- if (is.null(x)) NULL else .prepare_pair(x, type, vars, se, b, groups[g], studies[s], w)
      if (is.null(rec)) {
        pg[[s]] <- list(mode = "D")
        q[s] <- sum(b^2 / se^2)
        basis[s] <- "diagonal"
      } else {
        pg[[s]] <- rec$pair
        q[s] <- rec$Q
        basis[s] <- if (rec$pair$lazy$ridge) "regularized" else "as_given"
      }
    }
    pairs[[g]] <- pg
    adhoc[[g]] <- data.frame(group = groups[g], study = studies, m = m, Q = q,
                             threshold = stats::qchisq(0.95, df = m),
                             p_value = stats::pchisq(q, df = m, lower.tail = FALSE),
                             pass = q >= stats::qchisq(0.95, df = m), basis = basis,
                             stringsAsFactors = FALSE)
  }
  adhoc <- do.call(rbind, adhoc)
  rownames(adhoc) <- NULL
  dat <- structure(list(
    studies = studies, n = n, groups = groups, variables = al$variables, m = lengths(al$variables),
    beta = al$beta, se = al$se, chr = al$chr, pos = al$pos, location = loc, pairs = pairs, user_blocks = stats::setNames(vector("list", G), groups),
    rule_blocks = stats::setNames(vector("list", G), groups),
    block_settings = list(blocks = blocks, threshold = block_threshold, max_group_size = max_group_size,
                          max_block_size = max_block_size, warn_neglected = warn_neglected, warn_lost = warn_lost),
    adhoc = adhoc, removed = al$removed, correlations = type,
    storage = .storage_of(src), mode = mode, estimates = estimates, ld = ld,
    warnings = w$table(), n_warnings = w$count()), class = "mpsg_data")

  # 4. artificial blocks (threshold, automatic split), common to the studies
  if (blocks == "auto" || !is.null(block_threshold)) {
    for (g in seq_len(G)) {
      dat <- .set_rule_blocks(dat, g)
    }
  }
  w$emit()
  dat <- .update_neglected(dat)
  neg <- .neglected_table(dat)
  if (nrow(neg)) warning(.neglected_message(neg, warn_neglected, warn_lost), call. = FALSE)
  dat
}

# Partition of group g by the rules of the data (block_settings), applied
.set_rule_blocks <- function(data, g, threshold = data$block_settings$threshold) {
  bs <- data$block_settings
  if (is.null(threshold) && (bs$blocks != "auto" || data$m[[g]] <= bs$max_group_size)) return(data)
  pt <- .rule_partition(data, g, threshold, bs$blocks == "auto", bs$max_group_size, bs$max_block_size)
  if (is.null(pt)) return(data)
  ap <- .apply_partition(data, g, pt$blocks, pt$rule, pt$precs)
  data$pairs[[g]] <- ap$pairs
  data$rule_blocks[g] <- list(ap$record)
  data
}


# Input formats ---------------------------------------------------------------------

# Long format with columns variable, group, study, beta, se, position (NA if absent)
.as_long <- function(x) {
  if (is.data.frame(x)) {
    need <- c("variable", "group", "study", "beta", "se")
    miss <- setdiff(need, names(x))
    if (length(miss)) {
      stop("'sumstats' (long format) must have the columns ", paste(need, collapse = ", "),
           "; missing: ", paste(miss, collapse = ", "), ".", call. = FALSE)
    }
    if (is.null(x$chr) != is.null(x$pos)) stop("Give both 'chr' and 'pos', or neither.", call. = FALSE)
    out <- data.frame(variable = as.character(x$variable), group = as.character(x$group),
                      study = as.character(x$study), beta = as.numeric(x$beta), se = as.numeric(x$se),
                      stringsAsFactors = FALSE)
    out$chr <- if (!is.null(x$chr)) .check_chr(x$chr) else NA_character_
    out$pos <- if (!is.null(x$pos)) .check_pos(x$pos) else NA_real_
  } else if (is.list(x) && !is.null(x$beta) && !is.null(x$se)) {
    beta <- as.matrix(x$beta)
    se <- as.matrix(x$se)
    if (!identical(dim(beta), dim(se))) stop("'beta' and 'se' must have the same dimensions.", call. = FALSE)
    P <- nrow(beta)
    if (is.null(x$group) || length(x$group) != P) {
      stop("'group' must give the group of each row of 'beta' (", P, " values).", call. = FALSE)
    }
    st <- colnames(beta)
    if (is.null(st)) st <- colnames(se)
    if (is.null(st)) st <- paste0("study_", seq_len(ncol(beta)))
    if (!is.null(colnames(se)) && !identical(colnames(se), st)) {
      stop("The columns of 'beta' and 'se' must be the same studies, in the same order.", call. = FALSE)
    }
    v <- rownames(beta)
    if (is.null(v)) v <- paste0("variable", seq_len(P))
    if (is.null(x$chr) != is.null(x$pos)) stop("Give both 'chr' and 'pos', or neither.", call. = FALSE)
    for (k in c("chr", "pos")) {
      if (!is.null(x[[k]]) && length(x[[k]]) != P) stop("'", k, "' must have one value per row of 'beta'.", call. = FALSE)
    }
    S <- ncol(beta)
    out <- data.frame(variable = rep(v, S), group = rep(as.character(x$group), S), study = rep(st, each = P),
                      beta = as.numeric(beta), se = as.numeric(se), stringsAsFactors = FALSE)
    out$chr <- if (!is.null(x$chr)) rep(.check_chr(x$chr), S) else NA_character_
    out$pos <- if (!is.null(x$pos)) rep(.check_pos(x$pos), S) else NA_real_
  } else {
    stop("'sumstats' must be a data frame (long format) or a list with 'beta', 'se' and 'group' (wide format).",
         call. = FALSE)
  }
  if (!nrow(out)) stop("'sumstats' is empty.", call. = FALSE)
  if (anyNA(out$variable) || anyNA(out$group) || anyNA(out$study)) {
    stop("'variable', 'group' and 'study' must not contain missing values.", call. = FALSE)
  }
  bad <- which(is.finite(out$se) & out$se <= 0)
  if (length(bad)) stop("Standard errors must be positive (", length(bad), " value(s) are not).", call. = FALSE)
  key <- paste(out$group, out$variable, out$study, sep = "\r")
  if (anyDuplicated(key)) {
    d <- out[duplicated(key), ][1, ]
    stop("Duplicated row for variable ", d$variable, ", group ", d$group, ", study ", d$study, ".", call. = FALSE)
  }
  out
}

.check_n <- function(n, studies) {
  if (!is.numeric(n) || length(n) != length(studies) || anyNA(n) || any(n <= 0)) {
    stop("'n' must give the (positive) number of individuals of each of the ", length(studies), " studies (",
         paste(studies, collapse = ", "), ").", call. = FALSE)
  }
  if (!is.null(names(n))) {
    if (!setequal(names(n), studies)) {
      stop("The names of 'n' must be the studies: ", paste(studies, collapse = ", "), ".", call. = FALSE)
    }
    n <- n[studies]
  } else {
    names(n) <- studies
  }
  as.numeric(n) |> stats::setNames(studies)
}

# Chromosomes: text without a leading "chr" (any case)
.check_chr <- function(x) {
  if (!(is.character(x) || is.numeric(x) || is.factor(x))) stop("'chr' must be given as text or numbers.", call. = FALSE)
  out <- sub("^chr", "", trimws(as.character(x)), ignore.case = TRUE)
  if (anyNA(out) || any(!nzchar(out))) stop("'chr' must not contain missing values.", call. = FALSE)
  out
}

.check_pos <- function(x) {
  if (!is.numeric(x)) stop("'pos' must be numeric (positions in base pairs).", call. = FALSE)
  if (anyNA(x)) stop("'pos' must not contain missing values.", call. = FALSE)
  if (any(x <= 0 | x != round(x))) stop("'pos' must contain positive whole numbers (positions in base pairs).", call. = FALSE)
  as.numeric(x)
}

# Order of chromosomes: numbers first (in numeric order), then X, Y, MT/M, then the others
.chr_order <- function(chr) {
  u <- unique(chr)
  num <- suppressWarnings(as.numeric(u))
  special <- match(toupper(u), c("X", "Y", "XY", "M", "MT"))
  u[order(is.na(num), num, is.na(special), special, u)]
}

# Chromosome and first and last positions of every group (NA without positions)
.group_location <- function(chr, pos, groups) {
  if (is.null(chr)) {
    return(data.frame(group = groups, chr = NA_character_, start = NA_real_, end = NA_real_, n_chr = NA_integer_,
                      stringsAsFactors = FALSE))
  }
  data.frame(group = groups,
             chr = vapply(chr, function(z) paste(.chr_order(z), collapse = ","), character(1)),
             start = vapply(pos, min, numeric(1)), end = vapply(pos, max, numeric(1)),
             n_chr = vapply(chr, function(z) length(unique(z)), integer(1)), stringsAsFactors = FALSE, row.names = NULL)
}

# Variables present (with finite beta and se) in all the studies, ordered within
# each group by chromosome and position if given, otherwise by order of first appearance
.align <- function(long, studies) {
  S <- length(studies)
  ok <- is.finite(long$beta) & is.finite(long$se)
  key <- paste(long$group, long$variable, sep = "\r")
  ukey <- unique(key)
  first <- match(ukey, key)
  cnt <- tabulate(match(key[ok], ukey), nbins = length(ukey))
  keep <- cnt == S
  removed <- data.frame(group = long$group[first[!keep]], variable = long$variable[first[!keep]],
                        n_studies = cnt[!keep], stringsAsFactors = FALSE)
  if (!any(keep)) stop("No variable is present in all the studies.", call. = FALSE)
  kk <- ukey[keep]
  fk <- first[keep]
  has_loc <- !all(is.na(long$pos))
  if (has_loc) {
    # same chromosome and position in every study
    loc_key <- paste(long$chr, long$pos, sep = "\r")
    n_loc <- tapply(loc_key, factor(key, levels = ukey), function(z) length(unique(z)))
    if (any(n_loc > 1)) {
      bad <- ukey[n_loc > 1][1]
      stop("Variable ", sub(".*\r", "", bad), " (group ", sub("\r.*", "", bad), ") has different 'chr' or 'pos' ",
           "in different studies.", call. = FALSE)
    }
    chr_k <- long$chr[first][keep]
    pos_k <- long$pos[first][keep]
  }
  grp <- long$group[fk]
  groups <- unique(grp)
  rows <- split(seq_along(kk), factor(grp, levels = groups))
  st_idx <- match(long$study, studies)
  kidx <- match(key, kk)
  sel <- ok & !is.na(kidx)
  bm <- matrix(NA_real_, length(kk), S)
  sm <- matrix(NA_real_, length(kk), S)
  bm[cbind(kidx[sel], st_idx[sel])] <- long$beta[sel]
  sm[cbind(kidx[sel], st_idx[sel])] <- long$se[sel]
  variables <- beta <- se <- vector("list", length(groups))
  chr <- pos <- if (has_loc) vector("list", length(groups)) else NULL
  for (g in seq_along(groups)) {
    r <- rows[[g]]
    if (has_loc) {
      r <- r[order(match(chr_k[r], .chr_order(chr_k[r])), pos_k[r], fk[r])]
      chr[[g]] <- chr_k[r]
      pos[[g]] <- pos_k[r]
    } else {
      r <- r[order(fk[r])]
    }
    v <- long$variable[fk[r]]
    variables[[g]] <- v
    beta[[g]] <- matrix(bm[r, ], length(r), S, dimnames = list(v, studies))
    se[[g]] <- matrix(sm[r, ], length(r), S, dimnames = list(v, studies))
  }
  names(variables) <- names(beta) <- names(se) <- groups
  if (has_loc) names(chr) <- names(pos) <- groups
  list(variables = variables, beta = beta, se = se, chr = chr, pos = pos, removed = removed)
}

# Matrices (or paths) of every study and group: list over studies of named lists
.match_matrices <- function(mats, type, studies, groups, w) {
  out <- stats::setNames(rep(list(list()), length(studies)), studies)
  if (is.null(mats)) return(out)
  arg <- paste0("'", type, "'")
  if (is.list(mats) && is.null(names(mats)) && length(mats) == length(studies)) names(mats) <- studies
  if (!is.list(mats) || is.null(names(mats))) {
    stop(arg, " must be a list with one element per study (named by the studies, or in their order), ",
         "each element a list named by the groups.", call. = FALSE)
  }
  unk <- setdiff(names(mats), studies)
  if (length(unk)) w$add(NA, unk, "ignored", paste0(arg, ": unknown studies ignored: ", paste(unk, collapse = ", "), "."),
                         aggregate = FALSE)
  for (s in intersect(names(mats), studies)) {
    x <- mats[[s]]
    if (is.null(x)) next
    if (is.character(x)) x <- as.list(x)
    if (!is.list(x) || is.null(names(x))) {
      stop(arg, ": the element of study ", s, " must be a list named by the groups.", call. = FALSE)
    }
    unk <- setdiff(names(x), groups)
    if (length(unk)) {
      w$add(NA, s, "ignored", paste0(arg, ", study ", s, ": ", length(unk), " unknown group(s) ignored: ",
                                     paste(utils::head(unk, 10), collapse = ", "), if (length(unk) > 10) ", ...", "."),
            aggregate = FALSE)
    }
    x <- x[intersect(names(x), groups)]
    for (g in names(x)) {
      e <- x[[g]]
      if (is.null(e)) next
      if (is.character(e)) {
        if (length(e) != 1 || !file.exists(e)) stop(arg, ", study ", s, ", group ", g, ": file not found: ", e[1], call. = FALSE)
        x[[g]] <- normalizePath(e, winslash = "/")
      } else if (!is.matrix(e) || !is.numeric(e)) {
        stop(arg, ", study ", s, ", group ", g, ": a numeric matrix or the path of an .rds file is expected.", call. = FALSE)
      }
    }
    out[[s]] <- x
  }
  out
}

.storage_of <- function(src) {
  el <- unlist(lapply(src, function(x) vapply(x, is.character, logical(1))))
  if (!length(el)) "none" else if (all(el)) "files" else if (!any(el)) "memory" else "memory and files"
}


# One (group, study) pair ---------------------------------------------------------------

# Returns NULL (mode D) or list(pair, Q). x: matrix or path.
.prepare_pair <- function(x, type, vars, se, b, group, study, w) {
  M <- if (is.character(x)) .read_rds_matrix(x) else x
  where <- paste0("group ", group, ", study ", study)
  rn <- rownames(M)
  if (is.null(rn)) rn <- colnames(M)
  if (is.null(rn) || nrow(M) != ncol(M)) {
    stop("The ", switch(type, cov = "covariance", cor = "correlation", prec = "precision"), " matrix of ", where,
         " must be square, with its rows and columns named by the variables.", call. = FALSE)
  }
  if (!is.null(colnames(M)) && !is.null(rownames(M)) && !identical(colnames(M), rownames(M))) {
    stop("The matrix of ", where, " must have the same variables, in the same order, in its rows and columns.",
         call. = FALSE)
  }
  idx <- match(vars, rn)
  if (anyNA(idx)) {
    w$add(group, study, "incomplete", paste0(
      "Correlations missing for some variables: the pairs (group, study) concerned are in mode D (diagonal)."))
    return(NULL)
  }
  sub <- M[idx, idx, drop = FALSE]
  if (any(!is.finite(sub))) {
    w$add(group, study, "incomplete", paste0(
      "Correlations missing for some variables: the pairs (group, study) concerned are in mode D (diagonal)."))
    return(NULL)
  }
  if (type == "prec") return(.prepare_prec_pair(x, sub, idx, vars, se, b, group, study, w))
  V <- if (type == "cor") sub * outer(se, se) else sub
  dimnames(V) <- NULL
  d <- diag(V)
  if (any(d <= 0)) {
    stop("The covariance matrix of ", where, " has non-positive variances.", call. = FALSE)
  }
  if (!isSymmetric(V)) {
    w$add(group, study, "asymmetric", "Matrices not symmetric (they are used as given; their inverses are symmetrized).")
  }
  if (max(abs(se^2 - d) / d) > 1e-3) {
    w$add(group, study, "se_cov", paste(
      "se^2 and the diagonal of the covariance matrix differ by more than 1e-3 (relative difference);",
      "the covariance matrix is used."))
  }
  ridge <- FALSE
  Q <- tryCatch(sum(b * solve(V, b)), error = function(e) NULL)
  if (is.null(Q)) {
    ridge <- TRUE
    V <- .ridge(V)
    Q <- tryCatch(sum(b * solve(V, b)), error = function(e) NULL)
    if (is.null(Q)) {
      w$add(group, study, "singular", paste(
        "Covariance matrices not invertible, even after adding 1% of their diagonal:",
        "the pairs (group, study) concerned are in mode D (diagonal)."))
      return(NULL)
    }
    w$add(group, study, "regularized", "Covariance matrix not of full rank (not invertible), diagonal increased by 1%")
  }
  blocks <- .components(V)
  lazy <- .lazy_cov(x, idx, vars, if (type == "cor") se else NULL, ridge)
  list(pair = list(mode = "ND", lazy = lazy, exact_blocks = blocks, blocks = blocks), Q = Q)
}

# Largest group for which, with a precision given, se^2 is compared with the
# diagonal of its inverse (this needs an inversion: skipped above)
.se_check_max <- 1000

# One pair with the precision given: no inversion (except for the comparison
# with se^2 in groups of at most .se_check_max variables), no regularization.
# Q_s = beta' V^-1 beta directly; exact blocks: zeros of the precision.
.prepare_prec_pair <- function(x, sub, idx, vars, se, b, group, study, w) {
  where <- paste0("group ", group, ", study ", study)
  Q0 <- sub
  dimnames(Q0) <- NULL
  if (!isSymmetric(Q0)) {
    w$add(group, study, "asymmetric_prec", "Precision matrices not symmetric (they are used symmetrized).")
  }
  Qs <- (Q0 + t(Q0)) / 2
  R <- if (all(diag(Qs) > 0)) tryCatch(chol(Qs), error = function(e) NULL) else NULL
  if (is.null(R)) {
    stop("The precision matrix of ", where, " is not positive definite. A precision given by 'prec' is used as ",
         "given, without regularization: give a positive definite matrix, or give the covariance with 'cov'.",
         call. = FALSE)
  }
  m <- length(b)
  if (m <= .se_check_max) {
    dV <- rowSums(backsolve(R, diag(m))^2)
    if (max(abs(se^2 - dV) / dV) > 1e-3) {
      w$add(group, study, "se_prec", paste(
        "se^2 and the diagonal of the inverse of the precision matrix differ by more than 1e-3 (relative difference);",
        "the precision matrix is used."))
    }
  }
  Q <- sum(b * (Qs %*% b))
  blocks <- .components(Qs)
  lazy <- .lazy_prec(x, idx, vars)
  list(pair = list(mode = "ND", lazy = lazy, exact_blocks = blocks, blocks = blocks), Q = Q)
}

.read_rds_matrix <- function(path) {
  M <- readRDS(path)
  if (!is.matrix(M) || !is.numeric(M)) stop("The file ", path, " must contain a numeric matrix.", call. = FALSE)
  M
}

# 1% of the diagonal added to the diagonal (as in the scripts of the paper)
.ridge <- function(V) {
  i <- cbind(seq_len(nrow(V)), seq_len(nrow(V)))
  v <- V[i]
  V[i] <- v + 0.01 * v
  V
}

# Connected components of the graph of the non-zero off-diagonal entries;
# NULL if there is a single component
.components <- function(V) {
  m <- nrow(V)
  if (m <= 1) return(NULL)
  nz <- V != 0
  diag(nz) <- FALSE
  lab <- integer(m)
  cur <- 0L
  for (i in seq_len(m)) {
    if (lab[i]) next
    cur <- cur + 1L
    lab[i] <- cur
    q <- i
    while (length(q)) {
      nb <- which(colSums(nz[q, , drop = FALSE]) > 0 & lab == 0L)
      lab[nb] <- cur
      q <- nb
    }
  }
  if (cur == 1L) return(NULL)
  unname(split(seq_len(m), lab))
}


# Covariance read on demand ------------------------------------------------------------
#
# An object of class "mpsg_lazy_cov" behaves, for the engine, as the m x m
# covariance matrix of the estimates of a group in a study: dim() gives
# c(m, m) and x[i, j] reads the source (matrix in memory, or .rds file, the
# last file read being kept by the process), takes the rows and columns of the
# variables, converts correlations to covariances and adds the regularization.
# The engine only asks for diagonal blocks.

.lazy_cov <- function(src, idx, vars, se = NULL, ridge = FALSE) {
  structure(list(src = src, idx = as.integer(idx), vars = vars, se = if (is.null(se)) NULL else unname(se), ridge = ridge, m = length(idx)),
            class = "mpsg_lazy_cov")
}

# The same for a precision given by the user (`prec`): x[i, j] gives the
# entries of the precision, as given (the engine uses its diagonal blocks
# directly, without inversion)
.lazy_prec <- function(src, idx, vars) {
  structure(list(src = src, idx = as.integer(idx), vars = vars, se = NULL, ridge = FALSE, m = length(idx)),
            class = c("mpsg_lazy_prec", "mpsg_lazy_cov"))
}

.io_cache <- new.env(parent = emptyenv())

.lazy_source <- function(x) {
  src <- x$src
  if (!is.character(src)) return(src)
  if (!identical(.io_cache$path, src)) {
    .io_cache$M <- NULL
    M <- .read_rds_matrix(src)
    rn <- rownames(M)
    if (is.null(rn)) rn <- colnames(M)
    .io_cache$M <- M
    .io_cache$rn <- rn
    .io_cache$path <- src
  }
  if (!identical(.io_cache$rn[x$idx], x$vars)) {
    stop("The file ", src, " has changed since mpsg_data() was run.", call. = FALSE)
  }
  .io_cache$M
}

.io_clear <- function() {
  rm(list = ls(.io_cache, all.names = TRUE), envir = .io_cache)
  invisible(NULL)
}

#' @export
dim.mpsg_lazy_cov <- function(x) c(x$m, x$m)

#' @export
`[.mpsg_lazy_cov` <- function(x, i, j, ..., drop = TRUE) {
  x <- unclass(x)
  m <- x$m
  if (missing(i)) i <- seq_len(m)
  if (missing(j)) j <- seq_len(m)
  M <- .lazy_source(x)
  out <- M[x$idx[i], x$idx[j], drop = FALSE]
  dimnames(out) <- NULL
  if (!is.null(x$se)) out <- out * outer(x$se[i], x$se[j])
  if (x$ridge) {
    b <- match(i, j)
    a <- which(!is.na(b))
    if (length(a)) {
      k <- cbind(a, b[a])
      v <- out[k]
      out[k] <- v + 0.01 * v
    }
  }
  out
}

#' @export
print.mpsg_lazy_cov <- function(x, ...) {
  what <- if (inherits(x, "mpsg_lazy_prec")) "precision" else "covariance"
  x <- unclass(x)
  cat("<", what, " of ", x$m, " estimates, read on demand from ",
      if (is.character(x$src)) x$src else "a matrix in memory", ">\n", sep = "")
  invisible(x)
}

# Full covariance matrix of a pair (ND), without blocks (the precision when it
# is given)
.pair_cov <- function(pair) {
  pair$lazy[seq_len(pair$lazy$m), seq_len(pair$lazy$m)]
}


# User-defined blocks --------------------------------------------------------------------

#' Set the blocks of a group yourself
#'
#' Splits the variables of a group into blocks, the terms of the precision
#' (inverse covariance) between blocks being set to zero (they are ignored in
#' the computation; see the section *Artificial blocks* of [mpsg_data()]).
#' This makes the computation of a large group faster and lighter, at the
#' price of an approximation. The blocks are the same in all the studies.
#'
#' The blocks are given either explicitly (`blocks`, or `cut_after` for
#' contiguous blocks), or by a threshold on the scaled precision for this group
#' (`threshold`, as `block_threshold` in [mpsg_data()], followed by the
#' automatic split if [mpsg_data()] was called with `blocks = "auto"`). They
#' replace, for this group, the blocks given by the options of
#' [mpsg_data()]; `blocks = NULL` comes back to these. Given blocks must form
#' a partition of the variables of the group (each variable in exactly one
#' block); they need not be contiguous. Within each block, the exact blocks
#' (sets of variables without any correlation between them) are still used.
#' The share of correlation lost and the largest neglected correlation,
#' measured on the scaled precision (see [mpsg_data()]), are recorded and
#' shown by [group_info()]. A warning is given when this correlation is at
#' least `warn_neglected` or this share at least `warn_lost` (see
#' [mpsg_data()]). With covariances (or correlations), the diagonal blocks
#' of the precision of the group are computed and kept in the object.
#'
#' The statistics of the ad hoc filter are not changed: they are computed by
#' [mpsg_data()] on the data as given.
#'
#' @param data An object of class `"mpsg_data"` (see [mpsg_data()]).
#' @param group Name of the group.
#' @param blocks List of blocks, each a vector of positions of variables in the
#'   group (in the order shown by [group_info()]) or of names of variables.
#'   `NULL` cancels the blocks set with `set_blocks()` (the blocks given by
#'   the options of [mpsg_data()], or the exact blocks, are used again).
#' @param cut_after Instead of `blocks`: names (or positions) of the variables
#'   after which the group is cut, in the order of the variables of the
#'   group. The blocks are then contiguous.
#' @param threshold Instead of `blocks`: a number `tau` in `[0, 1)`; the
#'   blocks are the connected components of the graph "absolute correlation
#'   above `tau` in at least one study" (see the section *Artificial blocks*
#'   of [mpsg_data()]).
#'
#' @return The object `data`, modified.
#'
#' @seealso [mpsg_data()], [group_info()].
#'
#' @examples
#' set.seed(1)
#' m <- 6
#' R <- 0.5^abs(outer(1:m, 1:m, "-"))
#' dimnames(R) <- list(paste0("v", 1:m), paste0("v", 1:m))
#' sumstats <- data.frame(variable = rep(paste0("v", 1:m), 2), group = "A",
#'                        study = rep(c("S1", "S2"), each = m),
#'                        beta = rnorm(2 * m, sd = 0.05), se = 0.05)
#' dat <- mpsg_data(sumstats, n = c(1000, 1000), cor = list(S1 = list(A = R), S2 = list(A = R)))
#' dat <- set_blocks(dat, "A", cut_after = "v3")
#' group_info(dat, "A")
#' dat <- set_blocks(dat, "A", blocks = list(1:2, 3:6))
#' dat <- set_blocks(dat, "A", threshold = 0.2)
#' dat <- set_blocks(dat, "A", blocks = NULL)   # back to the blocks of mpsg_data()
#' @export
set_blocks <- function(data, group, blocks, cut_after, threshold) {
  if (!inherits(data, "mpsg_data")) stop("'data' must be an object created by mpsg_data().", call. = FALSE)
  g <- .which_group(data, group)
  vars <- data$variables[[g]]
  m <- length(vars)
  if (missing(blocks) + missing(cut_after) + missing(threshold) != 2) {
    stop("Give either 'blocks', 'cut_after' or 'threshold'.", call. = FALSE)
  }
  if (!missing(blocks) && is.null(blocks)) {
    rb <- data$rule_blocks[[g]]
    data$pairs[[g]] <- .apply_partition(data, g, rb$blocks, rb$rule)$pairs
    data$user_blocks[g] <- list(NULL)
    return(.neglected_warn(data, g))
  }
  if (!missing(threshold)) {
    .check_block_options(threshold, 1, 1)
    if (is.null(threshold)) stop("'threshold' must be a number in [0, 1).", call. = FALSE)
    bs <- data$block_settings
    pt <- .rule_partition(data, g, threshold, identical(bs$blocks, "auto"), bs$max_group_size, bs$max_block_size)
    bl <- if (is.null(pt)) list(seq_len(m)) else pt$blocks
    rule <- if (is.null(pt)) paste0("threshold ", format(threshold)) else pt$rule
    precs <- if (is.null(pt)) NULL else pt$precs
  } else if (!missing(cut_after)) {
    cuts <- .to_positions(cut_after, vars, "cut_after")
    if (any(cuts >= m)) stop("'cut_after': the group cannot be cut after its last variable.", call. = FALSE)
    cuts <- sort(unique(cuts))
    bl <- unname(split(seq_len(m), findInterval(seq_len(m), cuts + 1L)))
    rule <- "set by the user"
  } else {
    if (!is.list(blocks) || !length(blocks)) stop("'blocks' must be a list of vectors (or NULL).", call. = FALSE)
    bl <- lapply(blocks, .to_positions, vars = vars, arg = "blocks")
    all_idx <- unlist(bl)
    dup <- unique(all_idx[duplicated(all_idx)])
    miss <- setdiff(seq_len(m), all_idx)
    if (length(dup) || length(miss)) {
      stop("The blocks must form a partition of the ", m, " variables of group ", group, " (each variable in exactly ",
           "one block).", if (length(dup)) paste0(" In several blocks: ", paste(utils::head(vars[dup], 10), collapse = ", "),
                                                   if (length(dup) > 10) ", ...", "."),
           if (length(miss)) paste0(" In no block: ", paste(utils::head(vars[miss], 10), collapse = ", "),
                                    if (length(miss) > 10) ", ...", "."), call. = FALSE)
    }
    rule <- "set by the user"
  }
  ap <- .apply_partition(data, g, .order_partition(bl), rule, if (missing(threshold)) NULL else precs)
  data$pairs[[g]] <- ap$pairs
  data$user_blocks[g] <- list(ap$record)
  .neglected_warn(data, g)
}

# Updates the alert on large neglected correlations and warns if group g is concerned
.neglected_warn <- function(data, g) {
  data <- .update_neglected(data)
  neg <- .neglected_table(data)
  neg <- neg[neg$group == data$groups[g], , drop = FALSE]
  if (nrow(neg)) warning(.neglected_message(neg, .warn_neglected_of(data), .warn_lost_of(data)), call. = FALSE)
  data
}

.which_group <- function(data, group) {
  if (length(group) != 1) stop("'group' must be the name of one group.", call. = FALSE)
  g <- match(as.character(group), data$groups)
  if (is.na(g)) stop("Unknown group: ", group, ".", call. = FALSE)
  g
}

.to_positions <- function(x, vars, arg) {
  if (is.character(x)) {
    p <- match(x, vars)
    if (anyNA(p)) stop("'", arg, "': unknown variable(s): ", paste(utils::head(x[is.na(p)], 10), collapse = ", "), ".",
                       call. = FALSE)
  } else {
    p <- as.integer(x)
    if (anyNA(p) || any(p < 1 | p > length(vars) | p != x)) {
      stop("'", arg, "': positions must be integers between 1 and ", length(vars), ".", call. = FALSE)
    }
  }
  p
}


# Warnings ---------------------------------------------------------------------------------
#
# Warnings are recorded with their group and study and given once per type at
# the end of mpsg_data(), with the number of pairs (group, study) concerned.

.warn_log <- function(n_studies = NA) {
  e <- new.env(parent = emptyenv())
  e$rows <- list()
  e$msg <- list()
  e$agg <- list()
  add <- function(group, study, type, message, aggregate = TRUE) {
    e$rows[[length(e$rows) + 1L]] <- data.frame(group = as.character(group), study = as.character(study),
                                                type = type, message = message, stringsAsFactors = FALSE)
    if (is.null(e$msg[[type]])) {
      e$msg[[type]] <- message
      e$agg[[type]] <- aggregate
    } else if (!aggregate) {
      e$msg[[type]] <- c(e$msg[[type]], message)
    }
  }
  table <- function() {
    if (!length(e$rows)) {
      return(data.frame(group = character(0), study = character(0), type = character(0), message = character(0),
                        stringsAsFactors = FALSE))
    }
    out <- do.call(rbind, e$rows)
    rownames(out) <- NULL
    out
  }
  emit <- function() {
    tb <- table()
    for (type in names(e$msg)) {
      if (type == "regularized") {
        warning(.regularized_message(tb[tb$type == type, ], n_studies), call. = FALSE)
      } else if (isTRUE(e$agg[[type]]) && !all(is.na(tb$group[tb$type == type]))) {
        x <- tb[tb$type == type, ]
        lab <- unique(paste0(x$group, " (", x$study, ")"))
        warning(e$msg[[type]], " Pairs (group, study) concerned: ", .list_names(lab, 6), ".", call. = FALSE)
      } else {
        for (msg in e$msg[[type]]) warning(msg, call. = FALSE)
      }
    }
    invisible(NULL)
  }
  # number of warnings given by emit()
  count <- function() sum(vapply(names(e$msg), function(type) {
    if (isTRUE(e$agg[[type]])) 1L else length(e$msg[[type]])
  }, integer(1)))
  list(add = add, table = table, emit = emit, count = count, set_studies = function(k) n_studies <<- k)
}

# Warning about regularized covariances, grouped by group, with the likely cause:
# "Covariance matrix not of full rank (not invertible) for 2 groups, diagonal
# increased by 1%: EGFR, RORA (both studies). If these are empirical ..."
.regularized_message <- function(x, n_studies, max = 10) {
  groups <- unique(x$group)
  st <- lapply(groups, function(g) unique(x$study[x$group == g]))
  all_st <- if (is.na(n_studies)) FALSE else vapply(st, length, integer(1)) == n_studies
  lab_all <- if (!is.na(n_studies) && n_studies == 2) "both studies" else "all studies"
  lab <- ifelse(all_st, lab_all, vapply(st, paste, character(1), collapse = ", "))
  shown <- utils::head(seq_along(groups), max)
  more <- if (length(groups) > max) sprintf(", ... (%d groups in all)", length(groups)) else ""
  if (length(unique(lab)) == 1) {
    txt <- paste0(paste(groups[shown], collapse = ", "), more, " (", lab[1], ")")
  } else {
    txt <- paste0(paste0(groups[shown], " (", lab[shown], ")", collapse = ", "), more)
  }
  paste0("Covariance matrix not of full rank (not invertible) for ", length(groups), " group",
         if (length(groups) > 1) "s", ", diagonal increased by 1%: ", txt, ". ", .singular_advice)
}

# Likely cause of covariances not of full rank, and what to do
.singular_advice <- paste(
  "If these are empirical covariances of simulated draws (e.g. from arm::sim()), their inverses are biased",
  "upwards and the statistics of the ad hoc filter are inflated; supply the covariance of the fitted model",
  "(e.g. vcov(fit)) instead.")
