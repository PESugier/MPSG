# Fit of the model: mpsg_fit()

#' Fit MPSG
#'
#' Fits the penalized multivariate meta-analysis model with group structure
#' of Sugier et al. (2025) on data prepared by [mpsg_data()], selects the
#' model with the modified information criterion (MIC) and applies the ad hoc
#' post-selection filter.
#'
#' @section Model:
#' With `model = "group-variable"`, the variables are nested in groups and
#' their effects are estimated in several studies. The penalty selects, jointly
#' across all studies, groups of variables and variables within the selected
#' groups. It is split into `(1 - alpha) * lambda` for the groups and
#' `alpha * lambda` for the variables; `(alpha, lambda)` is chosen on a grid
#' (see [mpsg_control()]) by the smallest MIC.
#'
#' With `weights = "adaptive"` (default), the weight of a variable is the
#' inverse of the norm of its estimated effects across studies, and the weight
#' of a group the inverse of the norm of its estimates; with `"standard"`, the
#' weight of a variable is `sqrt(S)` and the weight of a group `sqrt(m_g S)`
#' (`S` studies, `m_g` variables in the group).
#'
#' @section Two layers of results:
#' * **Layer 1, MPSG**: groups and variables selected by the model retained.
#' * **Layer 2, ad hoc filter** (if `adhoc = TRUE`): a group selected by MPSG
#'   is kept if, in every study, the statistic `Q_s` of the group (computed by
#'   [mpsg_data()] on the data as given) is at least the quantile 0.95 of the
#'   chi-squared distribution with `m_g` degrees of freedom: the group keeps
#'   its pleiotropic status only if its estimates are jointly significant
#'   in every study (Sugier et al. 2025).
#'
#' @section Stability of the group selection:
#' On real data the truth is unknown; what can be checked is how stable the
#' decision taken for each group is (indicative only). The models whose MIC is
#' within one unit of the best one are called near-equivalent (one unit,
#' `sum_s log(n_s) / n_s`, is the cost of one more non-zero estimate in every
#' study); only the points of the grid computed with the strict tolerances
#' are considered. A group whose status (selected or not) differs between the
#' retained model and one of these models depends on the choice between
#' near-equivalent models.
#'
#' `print()` gives the number of these groups in one line; `summary()` names
#' them; [unstable_groups()] returns them as a table. The differences of MIC
#' are kept in the element `stability` of the object. The ad hoc filter is a
#' separate layer: it may or may not confirm these groups.
#'
#' @section Computation:
#' With the default settings, the model is fitted group by group (see
#' [mpsg_control()]). With `ncores > 1`, the groups are shared between
#' `ncores` worker processes, balanced by their estimated cost; each process
#' only receives (or reads from the files) the data of its own groups. With
#' `ncores = 1` (default), and when the data have at least 2,000 variables
#' and the computer has several cores, a message gives the number of cores
#' and the argument to use.
#'
#' With `control = mpsg_control(preset = "paper")`, the procedure of the paper
#' is used: covariance matrices of all groups as full matrices (inputs in mode
#' D or in blocks are converted into full matrices, with a warning beyond
#' 2,000 variables in a group) and every model of the grid fitted from zero.
#'
#' @param data An object of class `"mpsg_data"` (see [mpsg_data()]).
#' @param model The model: `"group-variable"` (variables nested in groups).
#' @param weights `"adaptive"` (default) or `"standard"` weights of the
#'   penalty.
#' @param adhoc Logical: apply the ad hoc filter (layer 2)? Default `TRUE`.
#' @param ncores Number of worker processes (default 1).
#' @param control Settings of the computation, see [mpsg_control()].
#'
#' @return An object of class `"mpsg_fit"`. Use `print()`, `summary()`,
#'   [selected_groups()], [selected_variables()], [adhoc_details()],
#'   [unstable_groups()], `coef()` and [plot()][plot.mpsg_fit()] to read the
#'   results.
#'
#' @references Sugier, P.-E., Asgari, Y., Sedki, M., Truong, T. and Liquet, B.
#'   (2025). Biostatistics, 26(1), kxaf037. \doi{10.1093/biostatistics/kxaf037}
#'
#' @seealso [mpsg_data()], [mpsg_control()], [selected_groups()], [plot.mpsg_fit()].
#'
#' @examples
#' set.seed(2)
#' m <- 5
#' groups <- paste0("G", 1:6)
#' beta <- matrix(rnorm(30 * 2, sd = 0.03), 30, 2, dimnames = list(paste0("v", 1:30), c("S1", "S2")))
#' beta[1:3, ] <- beta[1:3, ] + 0.25     # group G1 associated with both studies
#' se <- matrix(0.03, 30, 2, dimnames = dimnames(beta))
#' dat <- mpsg_data(list(beta = beta, se = se, group = rep(groups, each = m)),
#'                  n = c(S1 = 2000, S2 = 2000))
#' fit <- mpsg_fit(dat, control = mpsg_control(alpha = c(0.3, 0.7), nlambda = 10))
#' fit
#' selected_groups(fit)
#' selected_variables(fit)
#' @export
mpsg_fit <- function(data, model = "group-variable", weights = c("adaptive", "standard"), adhoc = TRUE,
                     ncores = 1, control = mpsg_control()) {
  t_start <- .v2_now()
  if (!inherits(data, "mpsg_data")) stop("'data' must be an object created by mpsg_data().", call. = FALSE)
  model <- match.arg(model)
  weights <- match.arg(weights)
  if (!is.logical(adhoc) || length(adhoc) != 1 || is.na(adhoc)) stop("'adhoc' must be TRUE or FALSE.", call. = FALSE)
  .check_number(ncores, "ncores", min = 1)
  ncores <- as.integer(ncores)
  if (!inherits(control, "mpsg_control")) stop("'control' must be created by mpsg_control().", call. = FALSE)
  .cores_message(data, ncores)
  on.exit(.io_clear(), add = TRUE)

  if (control$preset == "paper") {
    res <- .fit_paper(data, weights, ncores, control)
  } else {
    res <- .fit_default(data, weights, ncores, control)
  }
  sel <- data$groups[res$selected]
  layer2 <- NULL
  if (adhoc) {
    ok <- tapply(data$adhoc$pass, factor(data$adhoc$group, levels = data$groups), all)
    layer2 <- sel[ok[sel]]
  }
  stab <- res$stability
  for (k in names(stab)) if (!is.null(stab[[k]])) stab[[k]]$group <- data$groups[stab[[k]]$group]
  structure(list(
    model = model, weights = weights, preset = control$preset, adhoc = adhoc,
    studies = data$studies, n = data$n, groups = data$groups, m = data$m,
    alpha = res$alpha, lambda = res$lambda, MIC = res$MIC, unit = sum(log(data$n) / data$n),
    coefficients = res$beta, selected = list(mpsg = sel, adhoc = layer2),
    stability = stab,
    adhoc_table = data$adhoc, path = res$path, refined = res$refined,
    diagnostics = res$diagnostics, ncores = res$n_workers,
    timing = c(res$timing, elapsed = .v2_now() - t_start), control = control,
    estimates = list(beta = data$beta, se = data$se, chr = data$chr, pos = data$pos, location = data$location),
    approximation = .approximation_info(data)),
    class = "mpsg_fit")
}

# Artificial blocks of the data: largest neglected correlation, largest share
# of correlation lost and groups that reach warn_neglected or warn_lost
.approximation_info <- function(data) {
  cu <- .cut_summary(data)
  list(n_groups_cut = nrow(cu), max_neglected = if (nrow(cu)) max(cu$max_neglected) else NA_real_,
       max_lost = if (nrow(cu)) max(cu$lost_share) else NA_real_,
       warn_neglected = .warn_neglected_of(data), warn_lost = .warn_lost_of(data), above = .neglected_table(data))
}

.cores_message <- function(data, ncores) {
  if (ncores > 1 || sum(data$m) < 2000) return(invisible(NULL))
  k <- suppressWarnings(parallel::detectCores())
  if (is.na(k) || k < 2) return(invisible(NULL))
  message(sprintf(paste0("This computer has %d cores and the data have %s variables: the computation can be shared ",
                         "between several processes with mpsg_fit(..., ncores = %d), or ncores = parallel::detectCores() - 1."),
                  k, format(sum(data$m), big.mark = ","), k - 1L))
  invisible(NULL)
}

# Data in the format of the engine: for every group, beta and, for every
# study, the covariance (or the precision given) read on demand (mode ND) or
# the variances (mode D); blocks used in the computation, per study; precision
# of the blocks when it was computed by mpsg_data() (groups cut into
# artificial blocks), the covariance of the study being then not given
.engine_input <- function(data) {
  sumstat <- vector("list", length(data$groups))
  blocks <- vector("list", length(data$groups))
  prec_blocks <- vector("list", length(data$groups))
  for (g in seq_along(data$groups)) {
    p <- data$pairs[[g]]
    covar <- lapply(seq_along(p), function(s) {
      if (p[[s]]$mode == "D") unname(data$se[[g]][, s]^2) else if (is.null(p[[s]]$prec_blocks)) p[[s]]$lazy
    })
    sumstat[[g]] <- list(beta = data$beta[[g]], covar = covar)
    blocks[[g]] <- lapply(p, function(r) if (r$mode == "ND") r$blocks else NULL)
    names(blocks[[g]]) <- NULL
    if (any(vapply(p, function(r) !is.null(r$prec_blocks), logical(1)))) {
      prec_blocks[g] <- list(unname(lapply(p, function(r) r$prec_blocks)))
    }
  }
  names(sumstat) <- data$groups
  list(sumstat = sumstat, blocks = blocks, prec_blocks = prec_blocks)
}

.fit_default <- function(data, weights, ncores, control) {
  inp <- .engine_input(data)
  ed <- .v2_data(inp$sumstat, unname(data$n), blocks = inp$blocks, prec_blocks = inp$prec_blocks)
  rm(inp)
  f <- .v2_fit(ed, weights, alpha = control$alpha, nlambda = control$nlambda,
               lambda_min_ratio = control$lambda_min_ratio, control = control$engine, ncores = ncores)
  d <- f$diagnostics
  list(alpha = f$alpha, lambda = f$lambda, MIC = f$MIC, beta = f$beta, selected = f$selected_groups,
       stability = f$stability, path = f$path, refined = f$refined, n_workers = d$n_workers,
       timing = f$timing,
       diagnostics = list(
         nonconv_explore = d$nonconv_explore, fits_explore = sum(f$path$n_active),
         nonconv_refine = d$nonconv_refine, fits_refine = sum(d$refine_cost$n_fits),
         n_points_refined = d$n_points_refined, n_points_exact = d$n_points_exact, rounds = d$rounds,
         n_empty_guard = d$n_empty_guard, empty_guard_used = d$empty_guard_used, extensions = d$extensions,
         refine_cost = d$refine_cost,
         n_recomputed = d$n_recomputed, states_peak_bytes = d$states_peak_bytes,
         idle = d$idle, best_id = f$best_id, best_index = f$best_index))
}

# Procedure of the paper: full inverse covariance matrices
.fit_paper <- function(data, weights, ncores, control) {
  S <- length(data$studies)
  big <- character(0)
  sumstat <- lapply(seq_along(data$groups), function(g) {
    m <- data$m[[g]]
    p <- data$pairs[[g]]
    covar <- array(0, c(m, m, S))
    converted <- FALSE
    for (s in seq_len(S)) {
      if (p[[s]]$mode == "D") {
        covar[, , s] <- diag(data$se[[g]][, s]^2, m, m)
        converted <- TRUE
      } else {
        if (!is.null(p[[s]]$prec_blocks) || .is_prec_pair(p[[s]])) {
          # artificial blocks (diagonal blocks of the precision) or precision given: inverted to a covariance
          covar[, , s] <- solve(.pair_block_precision(p[[s]]))
          converted <- TRUE
          next
        }
        V <- .pair_cov(p[[s]])
        if (!is.null(p[[s]]$blocks)) {
          lab <- integer(m)
          for (k in seq_along(p[[s]]$blocks)) lab[p[[s]]$blocks[[k]]] <- k
          V[outer(lab, lab, "!=")] <- 0
          converted <- TRUE
        }
        covar[, , s] <- V
      }
    }
    if (converted && m > 2000) big <<- c(big, data$groups[g])
    list(beta = data$beta[[g]], cov_inv = f_cpp_inv_var(covar))
  })
  if (length(big)) {
    warning("Preset \"paper\": inputs in mode D, in blocks or given as precisions converted into full covariance matrices for ", length(big),
            " group(s) of more than 2,000 variables (", .list_names(big, 5), "); this needs much memory and time.",
            call. = FALSE)
  }
  names(sumstat) <- data$groups
  t0 <- .v2_now()
  f <- .mpsg_engine(sumstat, unname(data$n), alpha = control$alpha, nlambda = control$nlambda,
                    lambda_min_ratio = control$lambda_min_ratio, weights = weights, ncores = ncores,
                    control = control$engine, keep_path = TRUE)
  rm(sumstat)
  unit <- sum(log(data$n) / data$n)
  G <- length(data$groups)
  sel_of <- function(b) vapply(b, function(x) any(x != 0), logical(1))
  best_sel <- sel_of(f$beta)
  best <- which(best_sel)
  # near-equivalent models (stability of the group selection)
  near <- setdiff(which(f$path$MIC <= min(f$path$MIC) + unit), f$best_index)
  near_tab <- do.call(rbind, lapply(near, function(j) {
    s <- sel_of(f$path_beta[[j]])
    g <- which(s != best_sel)
    if (!length(g)) return(NULL)
    data.frame(group = g, point = paste0("p", j), selected_retained = best_sel[g], selected_elsewhere = s[g],
               gap_units = (f$path$MIC[j] - min(f$path$MIC)) / unit)
  }))
  if (is.null(near_tab)) {
    near_tab <- data.frame(group = integer(0), point = character(0), selected_retained = logical(0),
                           selected_elsewhere = logical(0), gap_units = numeric(0))
  }
  beta <- f$beta
  for (g in seq_along(beta)) dimnames(beta[[g]]) <- dimnames(data$beta[[g]])
  path <- f$path
  list(alpha = f$alpha, lambda = f$lambda, MIC = as.numeric(f$MIC), beta = beta, selected = best,
       stability = list(near = near_tab), path = path, refined = NULL,
       n_workers = max(1L, min(ncores, nrow(path))),
       timing = c(f$timing, total_engine = .v2_now() - t0),
       diagnostics = list(nonconv = sum(!path$converged), n_points = nrow(path), best_index = f$best_index))
}
