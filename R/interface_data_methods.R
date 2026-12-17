# Summaries of the prepared data: print(), summary(), study_info(), group_info()

# Artificial blocks of group g (set with set_blocks(), otherwise by the
# options of mpsg_data()); NULL if the group is not cut
.cut_record <- function(x, g) {
  r <- x$user_blocks[[g]]
  if (is.null(r)) r <- x$rule_blocks[[g]]
  r
}

# Table with one row per (group, study) pair
.pair_table <- function(x) {
  rows <- lapply(seq_along(x$groups), function(g) {
    p <- x$pairs[[g]]
    cr <- .cut_record(x, g)
    ps <- if (is.null(cr)) NULL else cr$per_study
    per <- function(col) {
      if (is.null(ps)) return(rep(NA_real_, length(x$studies)))
      ps[[col]][match(x$studies, ps$study)]
    }
    nb <- vapply(p, function(r) if (r$mode == "D") NA_integer_ else if (is.null(r$blocks)) 1L else length(r$blocks),
                 integer(1))
    lb <- vapply(p, function(r) if (r$mode == "D") NA_integer_ else if (is.null(r$blocks)) as.integer(x$m[g])
                 else max(lengths(r$blocks)), integer(1))
    data.frame(group = x$groups[g], study = x$studies, m = as.integer(x$m[g]),
               mode = vapply(p, `[[`, character(1), "mode"), n_blocks = nb, largest_block = lb,
               user_blocks = !is.null(x$user_blocks[[g]]),
               cut = if (is.null(cr)) "none" else cr$rule,
               cut_blocks = if (is.null(cr)) NA_integer_ else length(cr$blocks),
               lost_share = per("lost_share"), max_neglected = per("max_neglected"),
               regularized = vapply(p, function(r) r$mode == "ND" && r$lazy$ridge, logical(1)),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (!is.null(x$chr)) {
    i <- match(out$group, x$location$group)
    out <- cbind(out[, 1:3], chr = x$location$chr[i], start = x$location$start[i], end = x$location$end[i],
                 out[, -(1:3)])
  }
  out <- cbind(out, x$adhoc[, c("Q", "threshold", "p_value", "pass")])
  w <- x$warnings[!is.na(x$warnings$group) & !is.na(x$warnings$study), ]
  key <- paste(out$group, out$study, sep = "\r")
  wk <- paste(w$group, w$study, sep = "\r")
  out$warnings <- vapply(key, function(k) paste(unique(w$type[wk == k]), collapse = ", "), character(1), USE.NAMES = FALSE)
  rownames(out) <- NULL
  out
}

.mode_counts <- function(tb) {
  c(ND = sum(tb$mode == "ND" & tb$n_blocks == 1, na.rm = TRUE),
    ND_blocks = sum(tb$mode == "ND" & tb$n_blocks > 1, na.rm = TRUE),
    D = sum(tb$mode == "D"))
}

.fmt_counts <- function(cn) {
  sprintf("%d ND (one block), %d ND (several blocks), %d D (diagonal)", cn[["ND"]], cn[["ND_blocks"]], cn[["D"]])
}

# p-values for display: exact zeros (below the smallest double) shown as "< 1e-300"
.fmt_p <- function(p, digits = 3) {
  ifelse(p == 0, "< 1e-300", format(signif(p, digits), digits = digits))
}

.list_names <- function(x, max = 8) {
  if (!length(x)) return("none")
  paste0(paste(utils::head(x, max), collapse = ", "), if (length(x) > max) sprintf(", ... (%d in all)", length(x)) else "")
}

#' Summaries of the prepared data
#'
#' `print()` gives a general summary of an object created by [mpsg_data()];
#' `summary()` adds a summary by study and counts of groups by type;
#' `as.data.frame(summary(x))` gives the complete table, one row per group
#' and study. [study_info()] and [group_info()] give the details of one study
#' or one group.
#'
#' The columns of the complete table are: `group`, `study`, `m` (number of
#' variables of the group), `chr`, `start` and `end` (chromosome and first and
#' last positions of the group, only if they were given), `mode` (`"ND"` or
#' `"D"`), `n_blocks` and
#' `largest_block` (blocks used in the computation, mode ND only),
#' `user_blocks` (blocks set with [set_blocks()]), `cut` (rule of the
#' artificial blocks of the group: `"none"`, `"threshold 0.05"`,
#' `"automatic split"`, both, or `"set by the user"`; see the section
#' *Artificial blocks* of [mpsg_data()]), `cut_blocks` (number of artificial
#' blocks, common to the studies), `lost_share` and `max_neglected` (share of
#' correlation lost and largest neglected correlation in the study, for the
#' groups cut), `regularized` (1% of the
#' diagonal added to the covariance), `Q`, `threshold`, `p_value` and `pass`
#' (ad hoc filter, see [mpsg_data()]) and `warnings` (types of the warnings
#' concerning the pair).
#'
#' @param x,object An object of class `"mpsg_data"` (or `"summary.mpsg_data"`).
#' @param row.names,optional Not used.
#' @param ... Not used.
#'
#' @return `print()` returns `x` invisibly; `summary()` returns an object of
#'   class `"summary.mpsg_data"`; `as.data.frame()` returns a data frame.
#'
#' @seealso [mpsg_data()], [study_info()], [group_info()].
#' @name mpsg_data-summaries
#' @examples
#' sumstats <- data.frame(variable = rep(c("v1", "v2", "v3"), 2), group = c("A", "A", "B"),
#'                        study = rep(c("S1", "S2"), each = 3),
#'                        beta = c(0.2, 0.1, 0.0, 0.3, 0.1, 0.01), se = 0.05)
#' dat <- mpsg_data(sumstats, n = c(S1 = 500, S2 = 800))
#' dat
#' s <- summary(dat)
#' s
#' head(as.data.frame(s))
NULL

#' @rdname mpsg_data-summaries
#' @export
print.mpsg_data <- function(x, ...) {
  tb <- .pair_table(x)
  cat(sprintf("MPSG data: %d %s (%s), %d %s, %d variables\n", length(x$studies),
              if (length(x$studies) > 1) "studies" else "study", paste(x$studies, collapse = ", "),
              length(x$groups), if (length(x$groups) > 1) "groups" else "group", sum(x$m)))
  cat("Sample sizes: ", paste(sprintf("%s = %s", x$studies, format(x$n, big.mark = ",", trim = TRUE)), collapse = ", "),
      "\n", sep = "")
  corr <- switch(x$correlations, cov = "covariances", cor = "correlations", prec = "precisions", none = "none")
  if (x$mode == "diag") corr <- paste(corr, "(ignored: mode = \"diag\")")
  cat("Correlations between the estimates: ", corr,
      if (x$storage %in% c("memory", "files", "memory and files") && x$mode != "diag") paste0(", ", x$storage) else "",
      "\n", sep = "")
  cat("Pairs (group, study): ", .fmt_counts(.mode_counts(tb)), "\n", sep = "")
  nr <- .n_cut(x)
  if (nr[["rules"]]) {
    cat("Groups cut into artificial blocks (", .rule_label(x), "): ", nr[["rules"]], "\n", sep = "")
  }
  if (nr[["user"]]) cat("Groups with blocks set by the user: ", nr[["user"]], "\n", sep = "")
  if (nrow(x$removed)) cat("Variables removed (not present in all the studies): ", nrow(x$removed), "\n", sep = "")
  cat("Warnings: ", x$n_warnings, if (x$n_warnings) " (see summary())" else "", "\n", sep = "")
  invisible(x)
}

#' @rdname mpsg_data-summaries
#' @export
summary.mpsg_data <- function(object, ...) {
  tb <- .pair_table(object)
  by_study <- do.call(rbind, lapply(object$studies, function(s) {
    t <- tb[tb$study == s, ]
    cn <- .mode_counts(t)
    data.frame(study = s, n = object$n[[s]], variables = sum(t$m), groups = nrow(t), ND = cn[["ND"]],
               ND_blocks = cn[["ND_blocks"]], D = cn[["D"]],
               D_incomplete = sum(grepl("incomplete|singular", t$warnings)),
               regularized = sum(t$regularized), stringsAsFactors = FALSE)
  }))
  modes <- tapply(tb$mode, factor(tb$group, levels = object$groups), function(z) {
    if (all(z == "ND")) "ND in every study" else if (all(z == "D")) "D in every study" else "mixed"
  })
  several <- tapply(tb$n_blocks, factor(tb$group, levels = object$groups), function(z) any(z > 1, na.rm = TRUE))
  groups <- c("ND in every study" = sum(modes == "ND in every study"), "mixed (ND and D)" = sum(modes == "mixed"),
              "D in every study" = sum(modes == "D in every study"),
              "with several blocks in at least one study" = sum(several),
              "cut into artificial blocks" = nrow(.cut_summary(object)),
              "with blocks set by the user" = sum(!vapply(object$user_blocks, is.null, logical(1))))
  sizes <- object$m
  structure(list(data = object, table = tb, by_study = by_study, groups = groups,
                 sizes = c(min = min(sizes), median = stats::median(sizes), max = max(sizes)),
                 cuts = .cut_summary(object)),
            class = "summary.mpsg_data")
}

# Number of groups cut by the options of mpsg_data() (and not by set_blocks())
# and by set_blocks()
.n_cut <- function(x) {
  u <- !vapply(x$user_blocks, is.null, logical(1))
  r <- if (is.null(x$rule_blocks)) rep(FALSE, length(u)) else !vapply(x$rule_blocks, is.null, logical(1))
  c(rules = sum(r & !u), user = sum(u))
}

.rule_label <- function(x) {
  bs <- x$block_settings
  paste(c(if (!is.null(bs$threshold)) paste0("threshold ", format(bs$threshold)),
          if (identical(bs$blocks, "auto")) sprintf("automatic split above %s variables, blocks of at most %s",
                                                    format(bs$max_group_size), format(bs$max_block_size))),
        collapse = ", then ")
}

# Groups cut into artificial blocks: one row per group
.cut_summary <- function(x) {
  rows <- lapply(seq_along(x$groups), function(g) {
    cr <- .cut_record(x, g)
    if (is.null(cr)) return(NULL)
    data.frame(group = x$groups[g], m = as.integer(x$m[[g]]), rule = cr$rule, n_blocks = length(cr$blocks),
               largest_block = max(lengths(cr$blocks)), lost_share = cr$lost_share, max_neglected = cr$max_neglected,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    out <- data.frame(group = character(0), m = integer(0), rule = character(0), n_blocks = integer(0),
                      largest_block = integer(0), lost_share = numeric(0), max_neglected = numeric(0),
                      stringsAsFactors = FALSE)
  }
  out
}

#' @rdname mpsg_data-summaries
#' @export
print.summary.mpsg_data <- function(x, ...) {
  print(x$data)
  cat(sprintf("\nGroup sizes: min %s, median %s, max %s variables\n", x$sizes[["min"]], format(x$sizes[["median"]]),
              x$sizes[["max"]]))
  cat("\nBy study:\n")
  print(x$by_study, row.names = FALSE)
  cat("(ND_blocks: groups computed in several blocks, exact or artificial; D_incomplete: groups in mode D\n",
      " because of missing or unusable correlations)\n", sep = "")
  cat("\nGroups:\n")
  for (k in names(x$groups)) cat(sprintf("  %-42s %d\n", k, x$groups[[k]]))
  cu <- x$cuts
  if (nrow(cu)) {
    k <- which.max(cu$max_neglected)
    cat(sprintf("\nArtificial blocks (approximation): %d group%s cut, into %d blocks in all (largest: %d variables)\n",
                nrow(cu), if (nrow(cu) > 1) "s" else "", sum(cu$n_blocks), max(cu$largest_block)))
    cat(sprintf("  Largest neglected correlation: %.3g (group %s); share of correlation lost: median %.2f%%, max %.2f%%\n",
                cu$max_neglected[k], cu$group[k], 100 * stats::median(cu$lost_share), 100 * max(cu$lost_share)))
  }
  w <- x$data$warnings
  if (nrow(w)) {
    cat("\nWarnings:\n")
    types <- unique(w$type)
    for (ty in types) {
      wt <- w[w$type == ty, ]
      lab <- unique(stats::na.omit(ifelse(is.na(wt$group), NA, paste0(wt$group, ifelse(is.na(wt$study), "", paste0(" (", wt$study, ")"))))))
      if (ty == "regularized") {
        cat("  - ", .regularized_message(wt, length(x$data$studies)), "\n", sep = "")
        next
      }
      if (ty == "neglected") {
        cat("  - ", .neglected_message(.neglected_table(x$data), .warn_neglected_of(x$data), .warn_lost_of(x$data)), "\n",
            sep = "")
        next
      }
      cat("  - ", wt$message[1], if (length(lab) && ty != "removed") paste0(" [", .list_names(lab, 5), "]") else "", "\n",
          sep = "")
      if (ty == "removed" && nrow(wt) > 1) {
        for (msg in unique(wt$message)[-1]) cat("  - ", msg, "\n", sep = "")
      }
    }
  }
  cat("\nComplete table, one row per group and study: as.data.frame(summary(x))\n")
  invisible(x)
}

#' @rdname mpsg_data-summaries
#' @export
as.data.frame.summary.mpsg_data <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$table
}

#' Details of one study or one group of the prepared data
#'
#' `study_info()` gives, for one study, the number of variables and of groups
#' by mode, the groups in mode D because of missing or unusable correlations,
#' the groups whose covariance was regularized and the other warnings.
#' `group_info()` gives, for one group, its variables, its mode in each study,
#' the blocks used in the computation (first and last variable, in the order
#' of the group, and size), the artificial blocks (by a threshold, the
#' automatic split or [set_blocks()], see [mpsg_data()]), with the share of
#' correlation lost and the largest neglected correlation, the statistics of the ad hoc filter and the warnings.
#'
#' @param data An object of class `"mpsg_data"` (see [mpsg_data()]).
#' @param study Name of a study.
#' @param group Name of a group.
#' @param x An object returned by `study_info()` or `group_info()`.
#' @param ... Not used.
#'
#' @return An object of class `"mpsg_study_info"` or `"mpsg_group_info"`
#'   (a list of tables), printed in a readable form.
#'
#' @seealso [mpsg_data()], [set_blocks()].
#' @examples
#' sumstats <- data.frame(variable = rep(c("v1", "v2", "v3"), 2), group = "A",
#'                        study = rep(c("S1", "S2"), each = 3),
#'                        beta = c(0.2, 0.1, 0.0, 0.3, 0.1, 0.01), se = 0.05)
#' R <- diag(3)
#' R[1, 2] <- R[2, 1] <- 0.4
#' dimnames(R) <- list(c("v1", "v2", "v3"), c("v1", "v2", "v3"))
#' dat <- mpsg_data(sumstats, n = c(500, 800), cor = list(S1 = list(A = R)))
#' study_info(dat, "S1")
#' group_info(dat, "A")
#' @export
study_info <- function(data, study) {
  if (!inherits(data, "mpsg_data")) stop("'data' must be an object created by mpsg_data().", call. = FALSE)
  if (length(study) != 1 || !(study %in% data$studies)) {
    stop("Unknown study: ", study, ". Studies: ", paste(data$studies, collapse = ", "), ".", call. = FALSE)
  }
  tb <- .pair_table(data)
  t <- tb[tb$study == study, ]
  w <- data$warnings[!is.na(data$warnings$study) & data$warnings$study == study, ]
  structure(list(study = study, n = data$n[[study]], variables = sum(t$m), groups = nrow(t),
                 counts = .mode_counts(t),
                 d_incomplete = t$group[grepl("incomplete|singular", t$warnings)],
                 regularized = t$group[t$regularized],
                 se_cov = t$group[grepl("se_cov|se_prec", t$warnings)],
                 asymmetric = t$group[grepl("asymmetric", t$warnings)],
                 several_blocks = t$group[!is.na(t$n_blocks) & t$n_blocks > 1],
                 adhoc_pass = sum(t$pass), table = t, warnings = w),
            class = "mpsg_study_info")
}

#' @rdname study_info
#' @export
print.mpsg_study_info <- function(x, ...) {
  cat(sprintf("Study %s: n = %s, %d variables in %d groups\n", x$study, format(x$n, big.mark = ",", trim = TRUE),
              x$variables, x$groups))
  cat("Groups by mode: ", .fmt_counts(x$counts), "\n", sep = "")
  cat("Groups in several blocks: ", .list_names(x$several_blocks), "\n", sep = "")
  cat("Groups in mode D because of missing or unusable correlations: ", .list_names(x$d_incomplete), "\n", sep = "")
  cat("Groups with a regularized covariance (1% of the diagonal added): ", .list_names(x$regularized), "\n", sep = "")
  cat("Groups where se^2 and the diagonal of the covariance (or of the inverse of the precision) differ: ",
      .list_names(x$se_cov), "\n", sep = "")
  if (length(x$asymmetric)) cat("Groups with a non-symmetric matrix: ", .list_names(x$asymmetric), "\n", sep = "")
  cat(sprintf("Ad hoc filter: Q above the threshold for %d of the %d groups\n", x$adhoc_pass, x$groups))
  invisible(x)
}

#' @rdname study_info
#' @export
group_info <- function(data, group) {
  if (!inherits(data, "mpsg_data")) stop("'data' must be an object created by mpsg_data().", call. = FALSE)
  g <- .which_group(data, group)
  vars <- data$variables[[g]]
  p <- data$pairs[[g]]
  blk <- function(b) {
    if (is.null(b)) b <- list(seq_along(vars))
    data.frame(block = seq_along(b), first = vars[vapply(b, min, integer(1))], last = vars[vapply(b, max, integer(1))],
               size = lengths(b), contiguous = vapply(b, function(z) all(diff(sort(z)) == 1L), logical(1)),
               stringsAsFactors = FALSE)
  }
  studies <- lapply(seq_along(p), function(s) {
    r <- p[[s]]
    list(study = data$studies[s], mode = r$mode,
         regularized = r$mode == "ND" && r$lazy$ridge,
         blocks = if (r$mode == "ND") blk(r$blocks) else NULL,
         exact_blocks = if (r$mode == "ND") length(r$exact_blocks) else NA)
  })
  ub <- .cut_record(data, g)
  w <- data$warnings[!is.na(data$warnings$group) & data$warnings$group == data$groups[g] &
                       data$warnings$type != "regularized", ]
  loc <- if (is.null(data$chr)) NULL else data$location[g, c("chr", "start", "end")]
  structure(list(group = data$groups[g], m = length(vars), variables = vars, location = loc, studies = studies,
                 user_blocks = if (is.null(ub)) NULL else c(list(table = blk(ub$blocks)), ub[-1]),
                 adhoc = data$adhoc[data$adhoc$group == data$groups[g], c("study", "Q", "threshold", "p_value", "pass", "basis")],
                 warnings = w),
            class = "mpsg_group_info")
}

#' @rdname study_info
#' @export
print.mpsg_group_info <- function(x, ...) {
  v <- x$variables
  cat(sprintf("Group %s: %d variable%s (%s)\n", x$group, x$m, if (x$m > 1) "s" else "",
              if (x$m <= 4) paste(v, collapse = ", ") else paste(v[1], v[2], "...", v[x$m], sep = ", ")))
  if (!is.null(x$location)) {
    cat(sprintf("Chromosome %s, positions %s to %s\n", x$location$chr,
                format(x$location$start, big.mark = ",", scientific = FALSE),
                format(x$location$end, big.mark = ",", scientific = FALSE)))
  }
  for (s in x$studies) {
    if (s$mode == "D") {
      cat(sprintf("Study %s: mode D (diagonal)\n", s$study))
    } else {
      nb <- nrow(s$blocks)
      cat(sprintf("Study %s: mode ND, %d block%s%s\n", s$study, nb, if (nb > 1) "s" else "",
                  if (s$regularized) ", covariance regularized (1% of the diagonal added)" else ""))
      if (nb > 1) {
        print(utils::head(s$blocks, 20), row.names = FALSE)
        if (nb > 20) cat("  ...", nb - 20, "more blocks\n")
      }
    }
  }
  if (!is.null(x$user_blocks)) {
    ub <- x$user_blocks
    cat(sprintf("Artificial blocks (%s; common to all the studies): %d; share of correlation lost: %.2f%%; ",
                ub$rule, nrow(ub$table), 100 * ub$lost_share),
        sprintf("largest neglected correlation: %.3g\n", ub$max_neglected), sep = "")
    print(utils::head(ub$table, 20), row.names = FALSE)
    if (nrow(ub$table) > 20) cat("  ...", nrow(ub$table) - 20, "more blocks\n")
  }
  cat("Ad hoc filter (data as given):\n")
  a <- x$adhoc
  a$Q <- signif(a$Q, 5)
  a$threshold <- signif(a$threshold, 5)
  a$p_value <- .fmt_p(a$p_value)
  print(a, row.names = FALSE)
  if (nrow(x$warnings)) {
    cat("Warnings:\n")
    for (k in seq_len(nrow(x$warnings))) {
      cat("  - ", if (!is.na(x$warnings$study[k])) paste0("study ", x$warnings$study[k], ": ") else "",
          x$warnings$message[k], "\n", sep = "")
    }
  } else {
    cat("Warnings: none\n")
  }
  invisible(x)
}
