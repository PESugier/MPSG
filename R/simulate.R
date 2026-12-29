# Simulation of summary statistics with a known truth: simulate_mpsg()
#
# The estimates are drawn directly from the exact distribution of joint
# estimates: beta_hat ~ N(beta, V), with precision V^-1 = n D^1/2 R D^1/2 / sigma^2
# (R: correlation of the variables in the data, D: their variances). No
# individual data are simulated. Base R only (Cholesky factor and rnorm()).

#' Simulate summary statistics with a known truth
#'
#' Simulates the summary statistics of several studies (estimated effects of
#' variables grouped in groups, their standard errors and the precision, or
#' covariance, of the estimates of each group), with known active groups and
#' variables. The result can be given directly to [mpsg_data()], then to
#' [mpsg_fit()], to see how the method behaves when the truth is known.
#'
#' @section Vocabulary:
#' * **Covariance** V: the covariance matrix of the estimates of a group in a
#'   study (of the summary statistics), as supplied to [mpsg_data()] with
#'   `cov`.
#' * **Precision**: its inverse, V^-1, as supplied with `prec`.
#' * For joint estimates (all the variables of a group in the same regression
#'   model), the precision scaled to unit diagonal is the correlation matrix
#'   of the variables in the data (the linkage disequilibrium, or LD, matrix
#'   for SNPs): the precision mirrors the covariance of the data, and the
#'   covariance of the estimates mirrors its inverse.
#'
#' @section Distribution of the estimates:
#' In a linear model y = X beta + e with Var(e) = sigma^2, the joint estimates
#' of the m variables of a group computed on n individuals are, given the
#' variables, normal with mean beta and precision
#' `V^-1 = n D^1/2 R D^1/2 / sigma^2`, where R is the correlation matrix of the
#' variables and D the diagonal matrix of their variances (for a SNP of allele
#' frequency p, `2 p (1 - p)`). `simulate_mpsg()` draws the estimates directly
#' from this distribution: with the Cholesky factorisation `V^-1 = L L'` and
#' `z` a vector of independent standard normal values,
#' `beta_hat = beta + L'^-1 z`, and `se = sqrt(diag(V))`. No individual data
#' are simulated, and the precision (or covariance) returned is the exact
#' one, not an estimate.
#'
#' @section Scenario "realistic":
#' Groups of unequal sizes with LD in blocks, as in genetic data. Arguments
#' (given in `...`, all optional):
#' * `n_groups` (100): number of groups; `group_sizes`: sizes of the groups
#'   (number of variables), instead of `n_groups` and of the following three
#'   arguments; `size_median` (20), `size_sdlog` (1), `size_max` (1000): the
#'   sizes are otherwise drawn from a log-normal distribution of median
#'   `size_median` and log standard deviation `size_sdlog`, redrawn above
#'   `size_max`.
#' * `n` (10000): number of individuals of each study (one value, or one per
#'   study, possibly named by the studies); `n_studies` (2, or `length(n)`).
#' * LD (the correlation R of the variables of a group):
#'   `R = w B + (1 - w) A2`, where B is block-diagonal, with contiguous blocks
#'   of sizes drawn uniformly between `ld_block_size[1]` and
#'   `ld_block_size[2]` (`c(30, 100)`) and, within each block, the
#'   correlation `ld_rho_within^d` between two variables `d` positions apart
#'   (0.95), and `A2` has the correlation `ld_rho_between^d` over the whole
#'   group (0.98); `w = ld_weight` (0.95). R is positive definite; the
#'   correlation is strong and decreasing with the distance within a block,
#'   and weak between blocks (at most `(1 - w) ld_rho_between`, here 0.049).
#'   `ld_weight = 1` gives exactly independent blocks.
#' * `freq_range` (`c(0.05, 0.5)`): allele frequencies p drawn uniformly in
#'   this range; D = 2 p (1 - p).
#' * `same_ld` (`TRUE`), `same_freq` (`TRUE`): the same LD blocks and the same
#'   frequencies in all the studies (otherwise drawn again for each study).
#' * Truth: `n_active` (5) groups active in all the studies (pleiotropy, the
#'   same effects in all the studies), and `n_active_single` (0) groups active
#'   in one study only (drawn at random), which the ad hoc filter of
#'   [mpsg_fit()] is expected to remove; in each active group, a share
#'   `active_share` (0.1, at least one variable) of active variables, drawn at
#'   random; effects `effect` (0.1) with a random sign if
#'   `effect_type = "fixed"`, or drawn from N(0, `effect`^2) if
#'   `effect_type = "normal"`; residual variance `sigma2` (1).
#'
#' Groups are placed one after the other on chromosomes 1 to 22, with their
#' variables 1 kb apart (`chr`, `pos`).
#'
#' @section Scenario "paper":
#' The simulation design of Sugier et al. (2025), table 1. Arguments (given in
#' `...`, default values of the paper):
#' * `rho` (0.25): correlation between any two variables of a group
#'   (exchangeable), no correlation between groups;
#' * `beta` (0.1): size of the effects; `snr` (signal-to-noise ratio): 0.3
#'   for `beta = 0.1` and 0.6 for `beta = 0.15` as in the paper (`snr` must be
#'   given for other values of `beta`);
#' * `n` (1500): number of individuals of each study; `n_studies` (2);
#' * `n_groups` (5) groups of `group_size` (50) variables; the first
#'   `n_active` (2) groups are active, with the first `active_share` (0.7) of
#'   their variables active, with effects `beta` and signs drawn at random
#'   (the same signs in all active groups); with `flip = TRUE` (default), the
#'   effects of the second group have the opposite sign in the second study.
#'
#' The variables have unit variance, the residual variance of study s is
#' `beta_s' R beta_s / snr` and the covariance of the estimates is
#' `sigma_s^2 / n R^-1`. The paper's scripts drew the estimates with
#' `mvtnorm::rmvnorm()`; base R is used here, so the draws differ from those
#' of the paper for the same seed, with the same distribution. The paper also
#' fitted MPSG with diagonal inputs (mode D): use `mpsg_data(..., mode =
#' "diag")`.
#'
#' @param scenario `"realistic"` (default) or `"paper"` (see the sections
#'   above).
#' @param ... Arguments of the scenario (see the sections above); unknown
#'   arguments give an error.
#' @param output `"prec"` (default): the precisions of the estimates are
#'   returned (element `prec`); `"cov"`: their covariances (element `cov`).
#' @param output_dir `NULL` (default): the matrices are returned in memory.
#'   Otherwise an existing directory: each matrix is saved there in an `.rds`
#'   file (`<study>_<group>.rds`) and the result gives the paths of the files,
#'   which [mpsg_data()] reads when needed. Use it for large simulations.
#' @param seed `NULL` (default): the current state of the random number
#'   generator is used (and advanced, as by [rnorm()]). Otherwise a number
#'   given to [set.seed()]; the state of the random number generator is then
#'   restored on exit.
#'
#' @return A list with the elements
#' * `sumstats`: data frame in long format (columns `variable`, `group`,
#'   `study`, `beta`, `se`, `chr`, `pos`);
#' * `prec` (or `cov`): list with one element per study, each a list with one
#'   matrix (or file path) per group, rows and columns named by the
#'   variables;
#' * `n`: named vector of the numbers of individuals of the studies;
#' * `truth`: list with `variables` (data frame: `variable`, `group`,
#'   `study`, true effect `beta`, `active`), `groups` (data frame: `group`,
#'   `size`, `type` (`"all"`: active in all the studies, `"single"`: active in
#'   one study, `"none"`), `studies` where it is active, `n_active` active
#'   variables), `active` (names of the groups active in all the studies) and
#'   `single` (names of the groups active in one study only);
#' * `settings`: the scenario, its arguments (default values included) and
#'   the seed.
#'
#' @references Sugier P-E, Asgari Y, Sedki M, Truong T, Liquet B (2025).
#'   Meta-analysis model for pleiotropy selection with group structure.
#'   *Biostatistics*, 26(1), kxaf037. \doi{10.1093/biostatistics/kxaf037}
#'
#' @seealso [mpsg_data()], [mpsg_fit()].
#' @examples
#' sim <- simulate_mpsg(n_groups = 20, n_active = 2, seed = 1)
#' head(sim$sumstats)
#' sim$truth$active
#' dat <- mpsg_data(sim$sumstats, n = sim$n, prec = sim$prec)
#' dat
#'
#' # Scenario of the paper (rho = 0.25, beta = 0.1, n = 1500)
#' sp <- simulate_mpsg("paper", seed = 1)
#' sp$truth$groups
#' @export
simulate_mpsg <- function(scenario = c("realistic", "paper"), ..., output = c("prec", "cov"),
                          output_dir = NULL, seed = NULL) {
  scenario <- match.arg(scenario)
  output <- match.arg(output)
  args <- list(...)
  if (length(args) && (is.null(names(args)) || any(names(args) == ""))) {
    stop("The arguments of the scenario must be named.", call. = FALSE)
  }
  defaults <- switch(scenario, realistic = .sim_realistic_defaults, paper = .sim_paper_defaults)
  unknown <- setdiff(names(args), names(formals(defaults)))
  if (length(unknown)) {
    stop("Unknown argument(s) for the scenario \"", scenario, "\": ", paste(unknown, collapse = ", "), ".",
         call. = FALSE)
  }
  settings <- do.call(defaults, args)
  if (!is.null(output_dir)) {
    if (!is.character(output_dir) || length(output_dir) != 1 || !dir.exists(output_dir)) {
      stop("'output_dir' must be the path of an existing directory.", call. = FALSE)
    }
  }
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1 || !is.finite(seed)) stop("'seed' must be a number.", call. = FALSE)
    restore <- .sim_rng_restorer()
    on.exit(restore(), add = TRUE)
    set.seed(seed)
  }
  sim <- switch(scenario, realistic = .sim_realistic(settings, output, output_dir),
                paper = .sim_paper(settings, output, output_dir))
  out <- list(sumstats = sim$sumstats)
  out[[output]] <- sim$mats
  out$n <- sim$n
  out$truth <- sim$truth
  out$settings <- c(list(scenario = scenario), settings, list(output = output, seed = seed))
  out
}

# Function that restores the current state of the random number generator
# (CRAN policy: a package must not change it), to be called on exit.
.sim_rng_restorer <- function() {
  env <- globalenv()
  had <- exists(".Random.seed", envir = env, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = env, inherits = FALSE) else NULL
  function() {
    if (had) {
      assign(".Random.seed", old, envir = env)
    } else if (exists(".Random.seed", envir = env, inherits = FALSE)) {
      rm(".Random.seed", envir = env)
    }
  }
}


# Arguments of the scenarios (defaults and checks) ------------------------------------------

.sim_realistic_defaults <- function(n_groups = 100, group_sizes = NULL, size_median = 20, size_sdlog = 1,
                                    size_max = 1000, n = 10000, n_studies = NULL,
                                    ld_block_size = c(30, 100), ld_rho_within = 0.95, ld_rho_between = 0.98,
                                    ld_weight = 0.95, freq_range = c(0.05, 0.5), same_ld = TRUE, same_freq = TRUE,
                                    n_active = 5, n_active_single = 0, active_share = 0.1, effect = 0.1,
                                    effect_type = c("fixed", "normal"), sigma2 = 1) {
  effect_type <- match.arg(effect_type)
  if (!is.null(group_sizes)) {
    .sim_check_counts(group_sizes, "group_sizes", len = NA)
    n_groups <- length(group_sizes)
  } else {
    .sim_check_counts(n_groups, "n_groups")
    .sim_check_positive(size_median, "size_median")
    .sim_check_positive(size_sdlog, "size_sdlog", zero = TRUE)
    .sim_check_counts(size_max, "size_max")
    if (size_max < size_median) stop("'size_max' must be at least 'size_median'.", call. = FALSE)
  }
  n <- .sim_check_n(n, n_studies)
  .sim_check_counts(ld_block_size, "ld_block_size", len = 2)
  if (ld_block_size[1] > ld_block_size[2]) stop("'ld_block_size' must be increasing.", call. = FALSE)
  for (a in c("ld_rho_within", "ld_rho_between")) {
    x <- get(a)
    if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || x < 0 || x >= 1) {
      stop("'", a, "' must be a number in [0, 1).", call. = FALSE)
    }
  }
  if (!is.numeric(ld_weight) || length(ld_weight) != 1 || !is.finite(ld_weight) || ld_weight < 0 || ld_weight > 1) {
    stop("'ld_weight' must be a number in [0, 1].", call. = FALSE)
  }
  if (!is.numeric(freq_range) || length(freq_range) != 2 || any(!is.finite(freq_range)) ||
      freq_range[1] <= 0 || freq_range[2] > 0.5 || freq_range[1] > freq_range[2]) {
    stop("'freq_range' must be two increasing numbers in (0, 0.5].", call. = FALSE)
  }
  for (a in c("same_ld", "same_freq")) {
    if (!isTRUE(get(a)) && !isFALSE(get(a))) stop("'", a, "' must be TRUE or FALSE.", call. = FALSE)
  }
  .sim_check_counts(n_active, "n_active", zero = TRUE)
  .sim_check_counts(n_active_single, "n_active_single", zero = TRUE)
  if (n_active + n_active_single > n_groups) {
    stop("'n_active' + 'n_active_single' must not exceed the number of groups.", call. = FALSE)
  }
  if (n_active_single > 0 && length(n) < 2) {
    stop("Groups active in one study only ('n_active_single') need at least two studies.", call. = FALSE)
  }
  if (!is.numeric(active_share) || length(active_share) != 1 || !is.finite(active_share) ||
      active_share <= 0 || active_share > 1) {
    stop("'active_share' must be a number in (0, 1].", call. = FALSE)
  }
  .sim_check_positive(effect, "effect")
  .sim_check_positive(sigma2, "sigma2")
  list(n_groups = as.integer(n_groups), group_sizes = if (is.null(group_sizes)) NULL else as.integer(group_sizes),
       size_median = size_median, size_sdlog = size_sdlog, size_max = size_max, n = n, n_studies = length(n),
       ld_block_size = as.integer(ld_block_size), ld_rho_within = ld_rho_within, ld_rho_between = ld_rho_between,
       ld_weight = ld_weight, freq_range = freq_range, same_ld = same_ld, same_freq = same_freq,
       n_active = as.integer(n_active), n_active_single = as.integer(n_active_single), active_share = active_share,
       effect = effect, effect_type = effect_type, sigma2 = sigma2)
}

.sim_paper_defaults <- function(rho = 0.25, beta = 0.1, snr = NULL, n = 1500, n_studies = NULL, n_groups = 5,
                                group_size = 50, n_active = 2, active_share = 0.7, flip = TRUE) {
  if (!is.numeric(rho) || length(rho) != 1 || !is.finite(rho) || rho < 0 || rho >= 1) {
    stop("'rho' must be a number in [0, 1).", call. = FALSE)
  }
  .sim_check_positive(beta, "beta")
  if (is.null(snr)) {
    snr <- if (isTRUE(all.equal(beta, 0.1))) 0.3 else if (isTRUE(all.equal(beta, 0.15))) 0.6 else
      stop("Give 'snr': the paper used 0.3 with beta = 0.1 and 0.6 with beta = 0.15.", call. = FALSE)
  }
  .sim_check_positive(snr, "snr")
  n <- .sim_check_n(n, n_studies)
  .sim_check_counts(n_groups, "n_groups")
  .sim_check_counts(group_size, "group_size")
  .sim_check_counts(n_active, "n_active")
  if (n_active > n_groups) stop("'n_active' must not exceed 'n_groups'.", call. = FALSE)
  if (!is.numeric(active_share) || length(active_share) != 1 || !is.finite(active_share) ||
      active_share <= 0 || active_share > 1) {
    stop("'active_share' must be a number in (0, 1].", call. = FALSE)
  }
  if (!isTRUE(flip) && !isFALSE(flip)) stop("'flip' must be TRUE or FALSE.", call. = FALSE)
  list(rho = rho, beta = beta, snr = snr, n = n, n_studies = length(n), n_groups = as.integer(n_groups),
       group_size = as.integer(group_size), n_active = as.integer(n_active), active_share = active_share, flip = flip)
}

.sim_check_counts <- function(x, arg, len = 1, zero = FALSE) {
  ok <- is.numeric(x) && (is.na(len) || length(x) == len) && length(x) > 0 && all(is.finite(x)) &&
    all(x == round(x)) && all(if (zero) x >= 0 else x >= 1)
  if (!ok) {
    stop("'", arg, "' must be ", if (is.na(len)) "a vector of " else if (len == 1) "a " else paste(len, ""),
         if (zero) "non-negative" else "positive", " whole number", if (is.na(len) || len > 1) "s", ".", call. = FALSE)
  }
}

.sim_check_positive <- function(x, arg, zero = FALSE) {
  if (!is.numeric(x) || length(x) != 1 || !is.finite(x) || (if (zero) x < 0 else x <= 0)) {
    stop("'", arg, "' must be a ", if (zero) "non-negative" else "positive", " number.", call. = FALSE)
  }
}

# Numbers of individuals, named by the studies (S1, S2, ... unless named)
.sim_check_n <- function(n, n_studies) {
  if (!is.numeric(n) || !length(n) || any(!is.finite(n)) || any(n <= 0)) {
    stop("'n' must contain positive numbers.", call. = FALSE)
  }
  if (is.null(n_studies)) n_studies <- if (length(n) > 1) length(n) else 2
  .sim_check_counts(n_studies, "n_studies")
  if (length(n) == 1) {
    n <- rep(n, n_studies)
  } else if (length(n) != n_studies) {
    stop("'n' must have one value, or one value per study ('n_studies' = ", n_studies, ").", call. = FALSE)
  }
  nm <- names(n)
  if (is.null(nm) || any(nm == "") || anyDuplicated(nm)) nm <- paste0("S", seq_len(n_studies))
  stats::setNames(as.numeric(n), nm)
}


# Common pieces --------------------------------------------------------------------------------

# A matrix of the result: kept in memory, or saved at once in output_dir (only
# the path is kept, so that the matrices are never all in memory)
.sim_store <- function(M, study, group, output_dir) {
  if (is.null(output_dir)) return(M)
  path <- file.path(output_dir, paste0(study, "_", group, ".rds"))
  saveRDS(M, path)
  path
}

# Names of the groups (G01, G02, ...) and of the variables (v1, v2, ... over all the groups)
.sim_names <- function(sizes) {
  G <- length(sizes)
  groups <- paste0("G", formatC(seq_len(G), width = nchar(G), flag = "0"))
  list(groups = groups, variables = paste0("v", seq_len(sum(sizes))),
       group_of = rep(groups, sizes))
}

# Groups placed one after the other on chromosomes 1 to 22 (about the same
# number of groups on each), variables 1 kb apart, 50 kb between groups
.sim_positions <- function(sizes) {
  G <- length(sizes)
  chr_g <- sort(rep_len(1:22, G))
  start <- numeric(G)
  for (k in unique(chr_g)) {
    i <- which(chr_g == k)
    start[i] <- 1e6 + cumsum(c(0, utils::head(sizes[i], -1) * 1e3 + 5e4))
  }
  list(chr = rep(chr_g, sizes),
       pos = unlist(lapply(seq_len(G), function(g) start[g] + 1e3 * (seq_len(sizes[g]) - 1))))
}

.sim_ar1 <- function(m, r) r^abs(outer(seq_len(m), seq_len(m), "-"))

# Contiguous LD blocks of sizes drawn in [lo, hi] covering m variables (a last
# block smaller than lo is merged with the previous one)
.sim_ld_blocks <- function(m, lo, hi) {
  if (m <= hi) return(m)
  s <- integer(0)
  while (sum(s) < m) s <- c(s, if (lo == hi) lo else sample(lo:hi, 1))
  s[length(s)] <- s[length(s)] - (sum(s) - m)
  if (s[length(s)] < lo && length(s) > 1) {
    s[length(s) - 1] <- s[length(s) - 1] + s[length(s)]
    s <- s[-length(s)]
  }
  s
}

# LD of a group: w * blockdiag(AR1(rho_within)) + (1 - w) * AR1(rho_between)
.sim_ld <- function(m, set) {
  sz <- .sim_ld_blocks(m, set$ld_block_size[1], set$ld_block_size[2])
  R <- (1 - set$ld_weight) * .sim_ar1(m, set$ld_rho_between)
  st <- cumsum(c(0, utils::head(sz, -1)))
  for (k in seq_along(sz)) {
    i <- st[k] + seq_len(sz[k])
    R[i, i] <- R[i, i] + set$ld_weight * .sim_ar1(sz[k], set$ld_rho_within)
  }
  R
}

# Estimates of one group in one study, given the Cholesky factor U of the
# precision for one individual and unit residual variance (P1 = U'U) and the
# scale c = n / sigma^2 (precision = c P1): beta_hat = beta + U^-1 z / sqrt(c)
.sim_draw <- function(beta, U, c) beta + backsolve(U, stats::rnorm(length(beta))) / sqrt(c)

.sim_sumstats <- function(nm, studies, beta_hat, se, pos) {
  S <- length(studies)
  data.frame(variable = rep(nm$variables, S), group = rep(nm$group_of, S), study = rep(studies, each = length(nm$variables)),
             beta = unlist(beta_hat, use.names = FALSE), se = unlist(se, use.names = FALSE),
             chr = rep(pos$chr, S), pos = rep(pos$pos, S), stringsAsFactors = FALSE)
}

.sim_truth <- function(nm, sizes, studies, beta_true, type, act_studies) {
  S <- length(studies)
  b <- unlist(beta_true, use.names = FALSE)
  variables <- data.frame(variable = rep(nm$variables, S), group = rep(nm$group_of, S),
                          study = rep(studies, each = length(nm$variables)), beta = b, active = b != 0,
                          stringsAsFactors = FALSE)
  n_act <- vapply(nm$groups, function(g) sum(rowSums(do.call(cbind, beta_true)[nm$group_of == g, , drop = FALSE] != 0) > 0),
                  integer(1))
  groups <- data.frame(group = nm$groups, size = as.integer(sizes), type = type, studies = act_studies,
                       n_active = as.integer(n_act), stringsAsFactors = FALSE)
  rownames(groups) <- NULL
  list(variables = variables, groups = groups, active = nm$groups[type == "all"],
       single = nm$groups[type == "single"])
}


# Scenario "realistic" -------------------------------------------------------------------------

.sim_realistic <- function(set, output, output_dir = NULL) {
  studies <- names(set$n)
  S <- length(studies)
  sizes <- set$group_sizes
  if (is.null(sizes)) {
    sizes <- integer(set$n_groups)
    todo <- seq_len(set$n_groups)
    while (length(todo)) {
      x <- round(stats::rlnorm(length(todo), log(set$size_median), set$size_sdlog))
      x <- pmax(x, 1)
      ok <- x <= set$size_max
      sizes[todo[ok]] <- as.integer(x[ok])
      todo <- todo[!ok]
    }
  }
  G <- length(sizes)
  nm <- .sim_names(sizes)
  pos <- .sim_positions(sizes)

  # Truth: groups active in all the studies, then groups active in one study
  type <- rep("none", G)
  act_studies <- rep("", G)
  g_all <- sample.int(G, set$n_active)
  g_single <- sample(setdiff(seq_len(G), g_all), set$n_active_single)
  type[g_all] <- "all"
  act_studies[g_all] <- paste(studies, collapse = ";")
  single_study <- studies[sample.int(S, length(g_single), replace = TRUE)]
  type[g_single] <- "single"
  act_studies[g_single] <- single_study
  beta_true <- lapply(studies, function(s) lapply(sizes, numeric))
  names(beta_true) <- studies
  for (g in c(g_all, g_single)) {
    m <- sizes[g]
    k <- max(1L, round(set$active_share * m))
    v <- sort(sample.int(m, k))
    b <- numeric(m)
    b[v] <- if (set$effect_type == "fixed") set$effect * sample(c(-1, 1), k, replace = TRUE) else stats::rnorm(k, 0, set$effect)
    for (s in if (type[g] == "all") studies else single_study[match(g, g_single)]) beta_true[[s]][[g]] <- b
  }

  # Estimates, group by group
  shared <- set$same_ld && set$same_freq
  c_s <- set$n / set$sigma2
  beta_hat <- se <- lapply(studies, function(s) vector("list", G))
  names(beta_hat) <- names(se) <- studies
  mats <- lapply(studies, function(s) stats::setNames(vector("list", G), nm$groups))
  names(mats) <- studies
  for (g in seq_len(G)) {
    m <- sizes[g]
    vars <- nm$variables[nm$group_of == nm$groups[g]]
    R <- NULL
    p <- NULL
    for (s in studies) {
      if (is.null(R) || !set$same_ld) R <- .sim_ld(m, set)
      if (is.null(p) || !set$same_freq) p <- stats::runif(m, set$freq_range[1], set$freq_range[2])
      if (s == studies[1] || !shared) {
        d <- sqrt(2 * p * (1 - p))
        P1 <- R * outer(d, d)
        U <- chol(P1)
        V1 <- chol2inv(U)
        dV1 <- diag(V1)
      }
      beta_hat[[s]][[g]] <- .sim_draw(beta_true[[s]][[g]], U, c_s[[s]])
      se[[s]][[g]] <- sqrt(dV1 / c_s[[s]])
      M <- if (output == "prec") c_s[[s]] * P1 else V1 / c_s[[s]]
      dimnames(M) <- list(vars, vars)
      mats[[s]][[g]] <- .sim_store(M, s, nm$groups[g], output_dir)
    }
  }
  list(sumstats = .sim_sumstats(nm, studies, beta_hat, se, pos), mats = mats, n = set$n,
       truth = .sim_truth(nm, sizes, studies, lapply(beta_true, unlist), type, act_studies))
}


# Scenario "paper" (Sugier et al. 2025, table 1) -------------------------------------------------

# Same design and same order of the random draws as the scripts of the paper
# (signs of the effects, then the estimates of each study); the estimates are
# drawn with a Cholesky factor instead of mvtnorm::rmvnorm().
.sim_paper <- function(set, output, output_dir = NULL) {
  studies <- names(set$n)
  S <- length(studies)
  G <- set$n_groups
  mg <- set$group_size
  sizes <- rep(mg, G)
  nm <- .sim_names(sizes)
  pos <- .sim_positions(sizes)
  k <- round(mg * set$active_share)
  sign <- stats::rbinom(mg, 1, 0.5)
  sign[sign == 0] <- -1
  betat <- c(rep(set$beta, k), rep(0, mg - k)) * sign
  b1 <- lapply(seq_len(G), function(g) if (g <= set$n_active) betat else numeric(mg))
  beta_true <- lapply(seq_len(S), function(s) {
    b <- b1
    if (set$flip && s == 2 && set$n_active >= 2) b[[2]] <- -b[[2]]
    b
  })
  names(beta_true) <- studies
  R <- matrix(set$rho, mg, mg) + (1 - set$rho) * diag(mg)
  U <- chol(R)
  Ri <- chol2inv(U)
  # residual variance of each study: beta' CovX beta / snr, CovX = blockdiag(R)
  sigma2 <- vapply(beta_true, function(b) sum(vapply(b, function(x) sum(x * (R %*% x)), numeric(1))) / set$snr,
                   numeric(1))
  c_s <- set$n / sigma2
  beta_hat <- se <- mats <- stats::setNames(vector("list", S), studies)
  for (s in studies) {
    z <- stats::rnorm(G * mg)
    beta_hat[[s]] <- lapply(seq_len(G), function(g) {
      beta_true[[s]][[g]] + backsolve(U, z[(g - 1) * mg + seq_len(mg)]) / sqrt(c_s[[s]])
    })
    se[[s]] <- rep(list(sqrt(diag(Ri) / c_s[[s]])), G)
    mats[[s]] <- stats::setNames(lapply(seq_len(G), function(g) {
      vars <- nm$variables[nm$group_of == nm$groups[g]]
      M <- if (output == "prec") c_s[[s]] * R else Ri / c_s[[s]]
      dimnames(M) <- list(vars, vars)
      .sim_store(M, s, nm$groups[g], output_dir)
    }), nm$groups)
  }
  type <- ifelse(seq_len(G) <= set$n_active, "all", "none")
  act <- ifelse(type == "all", paste(studies, collapse = ";"), "")
  list(sumstats = .sim_sumstats(nm, studies, beta_hat, se, pos), mats = mats, n = set$n,
       truth = .sim_truth(nm, sizes, studies, lapply(beta_true, unlist), type, act))
}
