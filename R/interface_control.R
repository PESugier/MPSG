# Settings of the computation: mpsg_control()

#' Settings of the computation
#'
#' Settings used by [mpsg_fit()]: grid of the tuning parameters and settings of
#' the algorithm. The default values are suitable for most analyses; the
#' preset `"paper"` reproduces the procedure of Sugier et al. (2025).
#'
#' @section Grid of the tuning parameters:
#' The penalty is split into `(1 - alpha) * lambda` at the level of the
#' groups and `alpha * lambda` at the level of the variables. For each value of
#' `alpha`, the grid contains `nlambda` values of `lambda`, equally spaced on
#' the log scale between `lambda_min_ratio * lambda_max` and `lambda_max`. With
#' the default settings, `lambda_max` is the smallest value of `lambda` for
#' which the model is empty, computed exactly from the optimality conditions.
#' The model retained is the point of the grid with the smallest modified
#' information criterion (MIC).
#'
#' @section Default settings (`preset = "default"`):
#' The model is fitted group by group (the loss, the penalty and the MIC are
#' sums over the groups).
#' 1. **Exploration**: for every value of `alpha`, the whole path of values of
#'    `lambda` is computed with warm starts and the loose tolerances
#'    `explore_tol`; a group is only computed for the values of `lambda` where
#'    it can be non-zero.
#' 2. **Refinement**: for every value of `alpha`, the point with the best MIC of
#'    the exploration and its neighbours are recomputed with the strict
#'    tolerances `refine_tol`, starting from the solution of the exploration;
#'    the search moves along the path while the best refined MIC is at its
#'    border. If the best point of the exploration is the empty model and
#'    `empty_guard = TRUE`, a second search starts from the best non-empty
#'    point. If the best refined point of an alpha is its smallest `lambda` and
#'    lies within one unit of the best MIC, the grid is extended below (same
#'    step on the log scale, at most `max_ext` steps, while the MIC improves).
#'
#' Only the solutions within `window` positions of the best point of each
#' `alpha` are kept in memory after the exploration; a point outside this
#' window is recomputed if needed (same result, more time).
#'
#' @section Screening of the values of alpha (`alpha_screening = TRUE`):
#' An optional acceleration of the refinement, off by default. The values of
#' `alpha` are refined one at a time, in the order of their best MIC in the
#' exploration (smallest first), each with the complete rule above. Before
#' refining the next value, let `e` be the largest difference, in units of MIC,
#' between the refined and the exploration MIC of all the points refined so
#' far, and `d = max(1, 2 e)` units. If the best exploration MIC of this value
#' of `alpha` exceeds the best refined MIC by at least `d` units, this value and
#' all the following ones are skipped. The model retained is the same as
#' without screening unless a skipped value of `alpha` would have given a
#' better refined MIC than its exploration suggested by more than this margin.
#' The values skipped are reported by `summary()` of the fit.
#'
#' @section Reproducing Sugier et al. (2025) (`preset = "paper"`):
#' Every point of the grid is computed from zero (no warm start), in a single
#' pass, with the tolerances `1e-3` (absolute) and `1e-2` (relative), and the
#' top of the grid is found by the search procedure of the paper. Only
#' `alpha`, `nlambda`, `lambda_min_ratio` and `max_iter` can be changed; the
#' other arguments are ignored (with a warning). The covariance matrices of
#' all groups are used as full matrices: this setting is slower and needs more
#' memory than the default one.
#'
#' @param preset `"default"` (recommended) or `"paper"` (procedure of Sugier et
#'   al. 2025).
#' @param alpha Values of `alpha`, in (0, 1). Default: 0.1 to 0.9 by 0.1.
#' @param nlambda Number of values of `lambda` for each value of `alpha`
#'   (default 30).
#' @param lambda_min_ratio Ratio between the smallest and the largest value of
#'   `lambda` of the grid (default `1e-3`).
#' @param explore_tol Absolute and relative tolerances of the exploration
#'   (default `c(1e-2, 1e-1)`).
#' @param refine_tol Absolute and relative tolerances of the refinement
#'   (default `c(1e-4, 1e-3)`).
#' @param max_iter Maximum number of iterations of the algorithm (ADMM) for one
#'   group (one model with `preset = "paper"`) at one point of the grid
#'   (default 1000).
#' @param window Number of positions on each side of the best point of each
#'   `alpha` whose solutions are kept in memory after the exploration
#'   (default 8; `Inf` keeps all of them).
#' @param empty_guard Logical: second search from the best non-empty point when
#'   the best point of the exploration is the empty model (default `TRUE`).
#' @param max_ext Maximum number of steps of the extension of the grid below
#'   its smallest value of `lambda` (default 10; 0 disables the extension).
#' @param alpha_screening Logical: skip the refinement of the values of `alpha`
#'   that cannot compete (default `FALSE`; see the section *Screening of the
#'   values of alpha*).
#'
#' @return An object of class `"mpsg_control"`, to be passed to [mpsg_fit()].
#'
#' @references Sugier, P.-E., Asgari, Y., Sedki, M., Truong, T. and Liquet, B.
#'   (2025). Biostatistics, 26(1), kxaf037. \doi{10.1093/biostatistics/kxaf037}
#'
#' @seealso [mpsg_fit()].
#'
#' @examples
#' mpsg_control()
#' mpsg_control(nlambda = 20)
#' mpsg_control(preset = "paper")
#' @export
mpsg_control <- function(preset = c("default", "paper"), alpha = seq(0.1, 0.9, by = 0.1), nlambda = 30,
                         lambda_min_ratio = 1e-3, explore_tol = c(1e-2, 1e-1), refine_tol = c(1e-4, 1e-3),
                         max_iter = 1000, window = 8, empty_guard = TRUE, max_ext = 10, alpha_screening = FALSE) {
  preset <- match.arg(preset)
  if (!is.numeric(alpha) || !length(alpha) || anyNA(alpha) || any(alpha <= 0 | alpha >= 1)) {
    stop("'alpha' must contain values strictly between 0 and 1.", call. = FALSE)
  }
  if (anyDuplicated(alpha)) stop("'alpha' must not contain duplicated values.", call. = FALSE)
  .check_number(nlambda, "nlambda", min = 2)
  .check_number(lambda_min_ratio, "lambda_min_ratio", min = 0, open = TRUE)
  if (lambda_min_ratio >= 1) stop("'lambda_min_ratio' must be smaller than 1.", call. = FALSE)
  .check_number(max_iter, "max_iter", min = 1)
  out <- list(preset = preset, alpha = as.numeric(alpha), nlambda = as.integer(nlambda),
              lambda_min_ratio = lambda_min_ratio, max_iter = as.integer(max_iter))
  if (preset == "paper") {
    given <- c(explore_tol = !missing(explore_tol), refine_tol = !missing(refine_tol), window = !missing(window),
               empty_guard = !missing(empty_guard), max_ext = !missing(max_ext),
               alpha_screening = !missing(alpha_screening))
    if (any(given)) {
      warning("Ignored with preset = \"paper\": ", paste(names(given)[given], collapse = ", "), ".", call. = FALSE)
    }
    out$engine <- .engine_control(preset = "paper", max_iter = max_iter)
  } else {
    for (x in list(list(explore_tol, "explore_tol"), list(refine_tol, "refine_tol"))) {
      if (!is.numeric(x[[1]]) || length(x[[1]]) != 2 || anyNA(x[[1]]) || any(x[[1]] <= 0)) {
        stop("'", x[[2]], "' must contain two positive values (absolute and relative tolerances).", call. = FALSE)
      }
    }
    .check_number(window, "window", min = 0)
    .check_number(max_ext, "max_ext", min = 0)
    for (x in list(list(empty_guard, "empty_guard"), list(alpha_screening, "alpha_screening"))) {
      if (!is.logical(x[[1]]) || length(x[[1]]) != 1 || is.na(x[[1]])) {
        stop("'", x[[2]], "' must be TRUE or FALSE.", call. = FALSE)
      }
    }
    out$explore_tol <- explore_tol
    out$refine_tol <- refine_tol
    out$window <- window
    out$empty_guard <- empty_guard
    out$max_ext <- as.integer(max_ext)
    out$alpha_screening <- alpha_screening
    out$engine <- .v2_control(explore = explore_tol, refine = refine_tol, max_iter = max_iter, rule = "loc",
                              empty_guard = empty_guard, window = window, max_ext = max_ext,
                              alpha_screening = alpha_screening)
  }
  structure(out, class = "mpsg_control")
}

#' @export
print.mpsg_control <- function(x, ...) {
  if (x$preset == "paper") {
    cat("MPSG settings: procedure of Sugier et al. (2025) (preset \"paper\")\n")
  } else {
    cat("MPSG settings (preset \"default\")\n")
  }
  cat("  Grid: alpha = ", paste(format(x$alpha), collapse = ", "), "; ", x$nlambda,
      " values of lambda per alpha, ratio ", format(x$lambda_min_ratio), "\n", sep = "")
  if (x$preset == "paper") {
    cat("  Single pass, no warm start, tolerances 1e-3 / 1e-2, max_iter = ", x$max_iter, "\n", sep = "")
  } else {
    cat("  Exploration tolerances: ", paste(format(x$explore_tol), collapse = " / "),
        "; refinement tolerances: ", paste(format(x$refine_tol), collapse = " / "), "\n", sep = "")
    cat("  max_iter = ", x$max_iter, ", window = ", format(x$window), ", empty_guard = ", x$empty_guard,
        ", max_ext = ", x$max_ext, ", alpha_screening = ", x$alpha_screening, "\n", sep = "")
  }
  invisible(x)
}

# Checks of a single number (internal)
.check_number <- function(x, name, min = -Inf, open = FALSE) {
  ok <- is.numeric(x) && length(x) == 1 && !is.na(x) && (if (open) x > min else x >= min)
  if (!ok) stop("'", name, "' must be a single number ", if (open) "greater than " else "at least ", min, ".",
                call. = FALSE)
  invisible(TRUE)
}
