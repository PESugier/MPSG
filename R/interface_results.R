# Results: print(), summary(), coef() and accessor functions
#
# The accessor functions are generic functions, so that they can serve any
# object of results; the methods below are those of the class "mpsg_fit".

#' Groups and variables selected
#'
#' Accessor functions for the results of [mpsg_fit()].
#' * `selected_groups()`: names of the groups selected, after the ad hoc
#'   filter (`adhoc = TRUE`, the default when the filter was applied) or by
#'   MPSG alone (`adhoc = FALSE`).
#' * `selected_variables()`: variables selected in the selected groups (of
#'   all of them, or of the groups given), with their penalized estimates in
#'   each study.
#' * `adhoc_details()`: statistics of the ad hoc filter for the groups
#'   selected by MPSG (or all groups), one row per group and study.
#' * `unstable_groups()`: groups whose status (selected or not) would change
#'   with a near-equivalent model or with their best individual fit (see the
#'   section *Stability of the group selection* of [mpsg_fit()]).
#'
#' @param fit An object of class `"mpsg_fit"`.
#' @param adhoc `TRUE` (after the ad hoc filter) or `FALSE` (selection of MPSG
#'   alone, before the filter). The default is `TRUE` when the filter was
#'   applied by [mpsg_fit()], `FALSE` otherwise.
#' @param group `NULL` (all the selected groups) or names of groups.
#' @param all For `adhoc_details()`: `FALSE` (default) for the groups
#'   selected by MPSG, `TRUE` for all the groups.
#' @param x A table returned by `adhoc_details()`.
#' @param ... Not used.
#'
#' @return `selected_groups()`: a character vector of names of groups.
#'   `selected_variables()`: a data frame with the columns `group`, `variable`,
#'   `index_in_group` (rank of the variable in its group), `chr` and `pos` (if
#'   they were given to [mpsg_data()]) and one column `coef_<study>` per study
#'   (penalized estimates). `adhoc_details()`: a data frame with the columns
#'   `group`, `study`, `m` (number of variables), `Q`, `threshold`, `p_value`,
#'   `pass` (`Q >= threshold`), `basis` (covariance used for `Q`: `"as_given"`,
#'   `"regularized"` or `"diagonal"`) and `kept` (the group passes in every
#'   study); p-values below the smallest positive number are 0 and printed as
#'   `"< 1e-300"`. `unstable_groups()`: a data frame with one row per group and
#'   check, with the columns `group`, `status` (in the retained model:
#'   `"selected"` or `"not selected"`), `check` (`"near-equivalent models"` or
#'   `"best individual fit"`), `status_elsewhere` and `passes_adhoc` (the group
#'   passes the ad hoc filter; `NA` if the filter was not applied).
#'
#' @seealso [mpsg_fit()], [coef.mpsg_fit()], [plot.mpsg_fit()].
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
#' selected_groups(fit, adhoc = FALSE)
#' selected_variables(fit)
#' selected_variables(fit, group = "G1")
#' adhoc_details(fit)
#' unstable_groups(fit)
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
unstable_groups <- function(fit, ...) UseMethod("unstable_groups")

# Layer asked: adhoc missing -> setting of the fit
.use_adhoc <- function(fit, adhoc, given) {
  if (!given) return(fit$adhoc)
  if (!is.logical(adhoc) || length(adhoc) != 1 || is.na(adhoc)) stop("'adhoc' must be TRUE or FALSE.", call. = FALSE)
  if (adhoc && !fit$adhoc) {
    stop("The ad hoc filter was not applied (mpsg_fit(..., adhoc = FALSE)): use adhoc = FALSE.", call. = FALSE)
  }
  adhoc
}

#' @rdname mpsg-results
#' @export
selected_groups.mpsg_fit <- function(fit, adhoc = TRUE, ...) {
  fit$selected[[if (.use_adhoc(fit, adhoc, !missing(adhoc))) "adhoc" else "mpsg"]]
}

#' @rdname mpsg-results
#' @export
selected_variables.mpsg_fit <- function(fit, group = NULL, adhoc = TRUE, ...) {
  sel <- fit$selected[[if (.use_adhoc(fit, adhoc, !missing(adhoc))) "adhoc" else "mpsg"]]
  if (!is.null(group)) {
    unk <- setdiff(group, fit$groups)
    if (length(unk)) stop("Unknown group(s): ", paste(unk, collapse = ", "), ".", call. = FALSE)
    sel <- sel[sel %in% group]
  }
  est <- fit$estimates
  rows <- lapply(sel, function(g) {
    b <- fit$coefficients[[g]]
    r <- which(rowSums(b != 0) > 0)
    if (!length(r)) return(NULL)
    out <- data.frame(group = rep(g, length(r)), variable = rownames(b)[r], index_in_group = r,
                      stringsAsFactors = FALSE)
    if (!is.null(est$chr)) {
      out$chr <- est$chr[[g]][r]
      out$pos <- est$pos[[g]][r]
    }
    co <- as.data.frame(b[r, , drop = FALSE])
    names(co) <- paste0("coef_", fit$studies)
    cbind(out, co)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(group = character(0), variable = character(0), index_in_group = integer(0),
                      stringsAsFactors = FALSE)
    if (!is.null(est$chr)) {
      out$chr <- character(0)
      out$pos <- numeric(0)
    }
    for (s in fit$studies) out[[paste0("coef_", s)]] <- numeric(0)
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
  class(a) <- c("mpsg_adhoc_table", "data.frame")
  a
}

#' @rdname mpsg-results
#' @export
print.mpsg_adhoc_table <- function(x, ...) {
  y <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  y$p_value <- .fmt_p(y$p_value)
  print(y, ...)
  invisible(x)
}

# Table of the groups whose status changes, one row per group and check
.unstable_table <- function(fit) {
  st <- fit$stability
  rows <- list()
  lab <- function(x) ifelse(x, "selected", "not selected")
  if (!is.null(st$near) && nrow(st$near)) {
    nr <- st$near[!duplicated(st$near$group), ]
    rows$near <- data.frame(group = nr$group, status = lab(nr$selected_retained), check = "near-equivalent models",
                            status_elsewhere = lab(nr$selected_elsewhere), stringsAsFactors = FALSE)
  }
  if (!is.null(st$individual)) {
    ind <- st$individual[st$individual$selected_retained != st$individual$selected_elsewhere, ]
    if (nrow(ind)) {
      rows$individual <- data.frame(group = ind$group, status = lab(ind$selected_retained), check = "best individual fit",
                                    status_elsewhere = lab(ind$selected_elsewhere), stringsAsFactors = FALSE)
    }
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(group = character(0), status = character(0), check = character(0),
                      status_elsewhere = character(0), stringsAsFactors = FALSE)
  }
  out <- out[order(match(out$group, fit$groups), out$check != "near-equivalent models"), , drop = FALSE]
  if (fit$adhoc) {
    ok <- tapply(fit$adhoc_table$pass, factor(fit$adhoc_table$group, levels = fit$groups), all)
    out$passes_adhoc <- unname(ok[out$group])
  } else {
    out$passes_adhoc <- rep(NA, nrow(out))
  }
  rownames(out) <- NULL
  out
}

#' @rdname mpsg-results
#' @export
unstable_groups.mpsg_fit <- function(fit, ...) .unstable_table(fit)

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

.n_selected_variables <- function(x, groups) {
  sum(vapply(groups, function(g) sum(rowSums(x$coefficients[[g]] != 0) > 0), numeric(1)))
}

# Groups depending on the choice between near-equivalent models
.near_groups <- function(x) {
  if (is.null(x$stability$near)) character(0) else unique(x$stability$near$group)
}

.fit_lines <- function(x) {
  lines <- sprintf("MPSG (%s weights%s): alpha = %s, lambda = %s, MIC = %s", x$weights,
                   if (x$preset == "paper") ", settings of the paper" else "",
                   format(signif(x$alpha, 4)), format(signif(x$lambda, 4)), sprintf("%.4f", x$MIC))
  n1 <- length(x$selected$mpsg)
  v1 <- .n_selected_variables(x, x$selected$mpsg)
  lines <- c(lines, sprintf("Layer 1 - MPSG selection: %d group%s, %d variable%s", n1, if (n1 == 1) "" else "s",
                            v1, if (v1 == 1) "" else "s"))
  if (x$adhoc) {
    removed <- setdiff(x$selected$mpsg, x$selected$adhoc)
    nk <- length(x$selected$adhoc)
    nv <- .n_selected_variables(x, x$selected$adhoc)
    lines <- c(lines, sprintf("Layer 2 - ad hoc filter: %d group%s and %d variable%s kept, %s", nk, if (nk == 1) "" else "s",
                              nv, if (nv == 1) "" else "s",
                              if (length(removed)) sprintf("%d group%s removed (%s)", length(removed),
                                                           if (length(removed) == 1) "" else "s", .list_names(removed, 10))
                              else "no group removed"))
  } else {
    lines <- c(lines, "Layer 2 - ad hoc filter: not applied")
  }
  k <- length(.near_groups(x))
  lines <- c(lines, if (k) sprintf("Group selection: %d group%s depend%s on the choice between near-equivalent models (see summary())",
                                   k, if (k > 1) "s" else "", if (k > 1) "" else "s")
                    else "Group selection: stable (no near-equivalent model changes it)")
  lines <- c(lines, sprintf("Computed on %d core%s in %s.", x$ncores, if (x$ncores > 1) "s" else "",
                            .fmt_time(x$timing[["elapsed"]])))
  lines
}

#' Print and summarize a fitted MPSG model
#'
#' `print()` gives the model retained, the two layers of results and the
#' stability of the selection of the groups in one line; `summary()` adds the
#' table of the groups selected by MPSG, the stability of the group selection
#' and the diagnostics of the computation.
#'
#' The stability of the group selection (indicative, see [mpsg_fit()]) first
#' names the groups whose status (selected or not) would change with a
#' near-equivalent model or with their best individual fit, then gives the
#' number of groups whose selected variables only would change in their best
#' individual fit.
#'
#' The diagnostics are: the number of fits of a group at a point of the grid
#' that reached the maximum number of iterations, out of all the fits
#' (exploration and refinement; see `max_iter` in [mpsg_control()]), the number
#' of points refined, the uses of the second search from the best non-empty
#' point, the extensions of the grid below its smallest `lambda` and, with
#' `alpha_screening = TRUE`, the values of `alpha` skipped.
#'
#' @param x An object of class `"mpsg_fit"` or `"summary.mpsg_fit"`.
#' @param object An object of class `"mpsg_fit"`.
#' @param ... Not used.
#' @return `print()` returns `x` invisibly; `summary()` returns an object of
#'   class `"summary.mpsg_fit"` with the elements `groups` (table of the groups
#'   selected by MPSG), `unstable` (see [unstable_groups()]) and `diagnostics`.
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
  cat(.fit_lines(x), "Details: selected_groups(fit), selected_variables(fit), summary(fit)", sep = "\n")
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
  structure(list(fit = object, groups = tab, unstable = .unstable_table(object), diagnostics = object$diagnostics),
            class = "summary.mpsg_fit")
}

.cat_stability <- function(f, unstable) {
  cat("\nStability of the group selection (indicative):\n")
  if (nrow(unstable)) {
    cat("  Groups whose status would change:\n")
    for (g in unique(unstable$group)) {
      u <- unstable[unstable$group == g, ]
      cat(sprintf("    %s: %s in the retained model, %s with %s\n", g, u$status[1], u$status_elsewhere[1],
                  paste(ifelse(u$check == "near-equivalent models", "a near-equivalent model", "its best individual fit"),
                        collapse = " and ")))
    }
  } else {
    cat("  No group would change status.\n")
  }
  ind <- f$stability$individual
  if (is.null(ind)) {
    cat("  (Best individual fit of each group: not available with the settings of the paper.)\n")
  } else {
    v <- ind$group[ind$selected_retained & ind$selected_elsewhere & ind$variables_differ %in% TRUE]
    cat(sprintf("  Selection unchanged for all other groups; selected variables differ for %d group%s%s.\n",
                length(v), if (length(v) == 1) "" else "s",
                if (length(v)) paste0(" (", .list_names(v, 10), ") in their best individual fit") else ""))
  }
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
    for (k in grep("^Q_|threshold", names(tb))) tb[[k]] <- round(tb[[k]], 1)
    print(tb, row.names = FALSE)
  } else {
    cat("  none\n")
  }
  .cat_stability(f, x$unstable)
  d <- x$diagnostics
  cat("\nDiagnostics:\n")
  if (f$preset == "paper") {
    cat(sprintf("  Settings of the paper: %d of %d model fits reached the maximum number of iterations (see ?mpsg_control)\n",
                d$nonconv, d$n_points))
  } else {
    cat(sprintf(paste0("  Maximum number of iterations reached: %d of %s group fits (exploration), %d of %s group fits ",
                       "(refinement) (see ?mpsg_control)\n"), d$nonconv_explore, format(d$fits_explore, big.mark = ","),
                d$nonconv_refine, format(d$fits_refine, big.mark = ",")))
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
    scr <- d$alpha_screening
    if (!is.null(scr)) {
      skipped <- scr$alpha[!scr$refined]
      cat(sprintf("  Screening of the values of alpha: %s\n",
                  if (length(skipped)) sprintf("%d of %d skipped (%s)", length(skipped), nrow(scr),
                                               paste(format(sort(skipped)), collapse = ", "))
                  else sprintf("none of the %d values skipped", nrow(scr))))
    }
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
