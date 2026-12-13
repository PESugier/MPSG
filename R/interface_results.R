# Results: print(), summary(), coef() and accessor functions
#
# The accessor functions are generic functions, so that they can serve any
# object of results; the methods below are those of the class "mpsg_fit".

#' Groups and variables selected
#'
#' Accessor functions for the results of [mpsg_fit()].
#' * `selected_groups()`: names of the groups selected, after the ad hoc
#'   filter (`layer = "adhoc"`, layer 2, the default when the filter was
#'   applied) or by MPSG alone (`layer = "mpsg"`, layer 1).
#' * `selected_variables()`: variables selected in the selected groups (of
#'   all groups, or of one group), with their penalized estimates in each
#'   study.
#' * `adhoc_details()`: statistics of the ad hoc filter for the groups
#'   selected by MPSG (or all groups), one row per group and study.
#' * `uncertain_groups()`: groups selected by a model whose MIC is within one
#'   unit of the best one, but not by the model retained.
#'
#' @param fit An object of class `"mpsg_fit"`.
#' @param layer `"adhoc"` (layer 2, after the ad hoc filter) or `"mpsg"`
#'   (layer 1, selection of MPSG). By default, layer 2 if the filter was
#'   applied, layer 1 otherwise.
#' @param group `NULL` (all the selected groups) or the name of a group.
#' @param all For `adhoc_details()`: `FALSE` (default) for the groups
#'   selected by MPSG, `TRUE` for all the groups.
#' @param ... Not used.
#'
#' @return `selected_groups()` and `uncertain_groups()`: a character vector of
#'   names of groups. `selected_variables()`: a data frame with the columns
#'   `group`, `variable`, `position` (position of the variable in its group)
#'   and one column per study (penalized estimates). `adhoc_details()`: a data
#'   frame with the columns `group`, `study`, `m` (number of variables), `Q`,
#'   `threshold`, `p_value`, `pass` (`Q >= threshold`), `basis` (`"full"`,
#'   `"regularized"` or `"diagonal"` covariance used for `Q`) and `kept`
#'   (the group passes in every study).
#'
#' @seealso [mpsg_fit()], [coef.mpsg_fit()].
#' @name mpsg-results
#' @examples
#' set.seed(2)
#' beta <- matrix(rnorm(30 * 2, sd = 0.03), 30, 2, dimnames = list(paste0("v", 1:30), c("S1", "S2")))
#' beta[1:3, ] <- beta[1:3, ] + 0.25
#' se <- matrix(0.03, 30, 2, dimnames = dimnames(beta))
#' dat <- mpsg_data(list(beta = beta, se = se, group = rep(paste0("G", 1:6), each = 5)),
#'                  n = c(S1 = 2000, S2 = 2000))
#' fit <- mpsg_fit(dat, control = mpsg_control(alpha = c(0.3, 0.7), nlambda = 10))
#' selected_groups(fit)
#' selected_groups(fit, layer = "mpsg")
#' selected_variables(fit, group = "G1")
#' adhoc_details(fit)
#' uncertain_groups(fit)
NULL

#' @rdname mpsg-results
#' @export
selected_groups <- function(fit, ...) UseMethod("selected_groups")

#' @rdname mpsg-results
#' @export
selected_variables <- function(fit, ...) UseMethod("selected_variables")

#' @rdname mpsg-results
#' @export
adhoc_details <- function(fit, ...) UseMethod("adhoc_details")

#' @rdname mpsg-results
#' @export
uncertain_groups <- function(fit, ...) UseMethod("uncertain_groups")

.layer <- function(fit, layer) {
  if (is.null(layer)) return(if (fit$adhoc) "adhoc" else "mpsg")
  layer <- match.arg(layer, c("adhoc", "mpsg"))
  if (layer == "adhoc" && !fit$adhoc) {
    stop("The ad hoc filter was not applied (adhoc = FALSE): use layer = \"mpsg\".", call. = FALSE)
  }
  layer
}

#' @rdname mpsg-results
#' @export
selected_groups.mpsg_fit <- function(fit, layer = NULL, ...) {
  fit$selected[[.layer(fit, layer)]]
}

#' @rdname mpsg-results
#' @export
selected_variables.mpsg_fit <- function(fit, group = NULL, layer = NULL, ...) {
  sel <- selected_groups(fit, layer = layer)
  if (!is.null(group)) {
    if (length(group) != 1 || !(group %in% fit$groups)) stop("Unknown group: ", group, ".", call. = FALSE)
    sel <- intersect(sel, group)
  }
  rows <- lapply(sel, function(g) {
    b <- fit$coefficients[[g]]
    r <- which(rowSums(b != 0) > 0)
    if (!length(r)) return(NULL)
    out <- data.frame(group = rep(g, length(r)), variable = rownames(b)[r], position = r, stringsAsFactors = FALSE)
    est <- as.data.frame(b[r, , drop = FALSE])
    names(est) <- fit$studies
    cbind(out, est)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(group = character(0), variable = character(0), position = integer(0), stringsAsFactors = FALSE)
    for (s in fit$studies) out[[s]] <- numeric(0)
  }
  rownames(out) <- NULL
  out
}

#' @rdname mpsg-results
#' @export
adhoc_details.mpsg_fit <- function(fit, all = FALSE, ...) {
  a <- fit$adhoc_table
  kept <- tapply(a$pass, factor(a$group, levels = fit$groups), all)
  a$kept <- unname(kept[a$group])
  if (!all) {
    a <- a[a$group %in% fit$selected$mpsg, ]
    a <- a[order(match(a$group, fit$groups)), ]
  }
  rownames(a) <- NULL
  a
}

#' @rdname mpsg-results
#' @export
uncertain_groups.mpsg_fit <- function(fit, ...) fit$uncertain

#' Penalized estimates of a fitted MPSG model
#'
#' @param object An object of class `"mpsg_fit"`.
#' @param ... Not used.
#' @return A list with one matrix per group (variables in rows, studies in
#'   columns) of penalized estimates of the model retained. Groups and
#'   variables not selected have zero estimates.
#' @seealso [selected_variables()].
#' @examples
#' set.seed(2)
#' beta <- matrix(rnorm(20, sd = 0.03), 10, 2, dimnames = list(paste0("v", 1:10), c("S1", "S2")))
#' beta[1:2, ] <- beta[1:2, ] + 0.3
#' se <- matrix(0.03, 10, 2, dimnames = dimnames(beta))
#' dat <- mpsg_data(list(beta = beta, se = se, group = rep(c("A", "B"), each = 5)), n = c(2000, 2000))
#' fit <- mpsg_fit(dat, control = mpsg_control(alpha = 0.5, nlambda = 10))
#' coef(fit)$A
#' @export
coef.mpsg_fit <- function(object, ...) object$coefficients

.fmt_time <- function(sec) if (sec < 60) sprintf("%.1f s", sec) else sprintf("%.1f min", sec / 60)

.fit_lines <- function(x) {
  n_var <- sum(vapply(x$selected$mpsg, function(g) sum(rowSums(x$coefficients[[g]] != 0) > 0), numeric(1)))
  lines <- sprintf("MPSG (%s weights%s): alpha = %s, lambda = %s, MIC = %s", x$weights,
                   if (x$preset == "paper") ", settings of the paper" else "",
                   format(signif(x$alpha, 4)), format(signif(x$lambda, 4)), sprintf("%.4f", x$MIC))
  lines <- c(lines, sprintf("Layer 1 - MPSG selection: %d groups, %d variables", length(x$selected$mpsg), n_var))
  if (x$adhoc) {
    removed <- setdiff(x$selected$mpsg, x$selected$adhoc)
    lines <- c(lines, sprintf("Layer 2 - ad hoc filter: %d groups kept, %s", length(x$selected$adhoc),
                              if (length(removed)) sprintf("%d removed (%s)", length(removed),
                                                           paste(c(utils::head(removed, 4), if (length(removed) > 4) "..."),
                                                                 collapse = ", ")) else "none removed"))
  } else {
    lines <- c(lines, "Layer 2 - ad hoc filter: not applied")
  }
  lines <- c(lines, sprintf("Uncertain groups (within 1 variable of the best MIC): %s",
                            if (length(x$uncertain)) paste(x$uncertain, collapse = ", ") else "none"))
  lines <- c(lines, sprintf("Computed on %d core%s in %s.", x$ncores, if (x$ncores > 1) "s" else "",
                            .fmt_time(x$timing[["elapsed"]])))
  lines
}

#' Print and summarize a fitted MPSG model
#'
#' `print()` gives the model retained and the two layers of results;
#' `summary()` adds the table of the selected groups and the diagnostics of
#' the computation.
#'
#' The diagnostics are: the number of fits of a group at a point of the grid
#' that reached the maximum number of iterations (exploration and
#' refinement), the number of points refined, the uses of the second search
#' from the best non-empty point, the extensions of the grid below its
#' smallest `lambda`, and the combination diagnostic. The latter (indicative
#' only) compares the MIC of the model retained with the MIC of the
#' combination, group by group, of the best versions of each group among the
#' refined points, in units of MIC (one unit is the cost of one more non-zero
#' estimate in every study); it is not a model of the grid.
#'
#' @param x An object of class `"mpsg_fit"` or `"summary.mpsg_fit"`.
#' @param object An object of class `"mpsg_fit"`.
#' @param ... Not used.
#' @return `print()` returns `x` invisibly; `summary()` returns an object of
#'   class `"summary.mpsg_fit"` with the elements `groups` (table of the groups
#'   selected by MPSG) and `diagnostics`.
#' @seealso [mpsg_fit()], [selected_groups()].
#' @name mpsg_fit-summaries
#' @examples
#' set.seed(2)
#' beta <- matrix(rnorm(20, sd = 0.03), 10, 2, dimnames = list(paste0("v", 1:10), c("S1", "S2")))
#' beta[1:2, ] <- beta[1:2, ] + 0.3
#' se <- matrix(0.03, 10, 2, dimnames = dimnames(beta))
#' dat <- mpsg_data(list(beta = beta, se = se, group = rep(c("A", "B"), each = 5)), n = c(2000, 2000))
#' fit <- mpsg_fit(dat, control = mpsg_control(alpha = 0.5, nlambda = 10))
#' fit
#' summary(fit)
NULL

#' @rdname mpsg_fit-summaries
#' @export
print.mpsg_fit <- function(x, ...) {
  cat(.fit_lines(x), sep = "\n")
  invisible(x)
}

#' @rdname mpsg_fit-summaries
#' @export
summary.mpsg_fit <- function(object, ...) {
  sel <- object$selected$mpsg
  a <- object$adhoc_table
  tab <- data.frame(group = sel, m = as.integer(object$m[sel]),
                    selected_variables = vapply(sel, function(g) sum(rowSums(object$coefficients[[g]] != 0) > 0), numeric(1)),
                    stringsAsFactors = FALSE)
  for (s in object$studies) {
    tab[[paste0("Q_", s)]] <- a$Q[match(paste(sel, s), paste(a$group, a$study))]
  }
  tab$threshold <- stats::qchisq(0.95, df = tab$m)
  if (object$adhoc) tab$kept <- sel %in% object$selected$adhoc
  rownames(tab) <- NULL
  structure(list(fit = object, groups = tab, diagnostics = object$diagnostics), class = "summary.mpsg_fit")
}

#' @rdname mpsg_fit-summaries
#' @export
print.summary.mpsg_fit <- function(x, ...) {
  f <- x$fit
  cat(.fit_lines(f), sep = "\n")
  cat(sprintf("\nData: %d studies (%s), %d groups, %d variables\n", length(f$studies), paste(f$studies, collapse = ", "),
              length(f$groups), sum(f$m)))
  cat("\nGroups selected by MPSG:\n")
  tb <- x$groups
  if (nrow(tb)) {
    for (k in grep("^Q_|threshold", names(tb))) tb[[k]] <- signif(tb[[k]], 5)
    print(tb, row.names = FALSE)
  } else {
    cat("  none\n")
  }
  d <- x$diagnostics
  cat("\nDiagnostics:\n")
  if (f$preset == "paper") {
    cat(sprintf("  Settings of the paper: %d models fitted; %d reached the maximum number of iterations\n",
                d$n_points, d$nonconv))
  } else {
    cat(sprintf("  Maximum number of iterations reached: %d (exploration), %d (refinement)\n",
                d$nonconv_explore, d$nonconv_refine))
    cat(sprintf("  Points refined: %d (in %d rounds); points with an empty model (exact MIC): %d\n",
                d$n_points_refined, d$rounds, d$n_points_exact))
    cat(sprintf("  Second search from the best non-empty point: %s%s\n",
                if (d$n_empty_guard) sprintf("%d value(s) of alpha", d$n_empty_guard) else "none",
                if (d$empty_guard_used) " (gave the model retained)" else ""))
    ext <- d$extensions
    cat(sprintf("  Extension of the grid below the smallest lambda: %s\n",
                if (is.null(ext) || !nrow(ext)) "none" else paste(sprintf("alpha = %s (%d step%s)", format(ext$alpha),
                                                                         ext$steps, ifelse(ext$steps > 1, "s", "")),
                                                                 collapse = ", ")))
    cat(sprintf("  Combination diagnostic (indicative): %.2f units of MIC%s\n", d$combination_gap,
                if (length(d$combination_groups_changed)) paste0("; groups concerned: ", .list_names(d$combination_groups_changed, 6)) else ""))
  }
  tm <- f$timing
  cat(sprintf("\nTime: %s on %d core%s", .fmt_time(tm[["elapsed"]]), f$ncores, if (f$ncores > 1) "s" else ""))
  if (f$preset != "paper") {
    cat(sprintf(" (start of the processes %s, preparation %s, exploration %s, refinement %s)",
                .fmt_time(tm[["cluster"]]), .fmt_time(tm[["step0"]]), .fmt_time(tm[["exploration"]]),
                .fmt_time(tm[["refinement"]])))
  }
  cat("\n")
  invisible(x)
}
