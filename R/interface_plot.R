# Plots of the results: plot.mpsg_fit() (ggplot2, optional dependency)

utils::globalVariables(c("xc", "y", "study", "colour", "xmin", "xmax", "fill", "lab", "ly", "log_lambda", "alpha_f",
                         "units", "kind", "variable", "coef", "group", "ratio", "pass", "status", "size"))

#' Plot the results of MPSG
#'
#' Four plots of a fitted model, made with the package ggplot2 (which must be
#' installed). Each returns a ggplot object, which can be printed, saved with
#' `ggplot2::ggsave()` or modified.
#'
#' * `"manhattan"`: stacked Manhattan plot, one panel per study: `-log10(p)` of
#'   the Wald test of each estimate (`beta / se`) in each study. With the
#'   chromosome and position of the variables (see [mpsg_data()]), the
#'   horizontal axis is genomic (successive chromosomes, in two alternating
#'   greys); otherwise the variables are shown in the order of the data.
#'   Selected groups are drawn on a coloured band, labelled `GROUP (n)` with
#'   `n` the number of variables selected in the group, and the selected
#'   variables in colour. With `adhoc = TRUE`, the groups removed by the ad hoc
#'   filter are on a grey band with a grey label in italics; with
#'   `adhoc = FALSE`, all the groups selected by MPSG are coloured.
#' * `"mic_path"`: MIC along the path of `lambda` (log scale), one curve per
#'   value of `alpha`, as a difference from the best MIC in units (one unit is
#'   the cost of one more non-zero estimate in every study): exploration in
#'   thin lines, refined points as dots, the model retained circled and the
#'   near-equivalent models (within one unit of the best MIC) as triangles.
#'   The axes are limited to the region of the best models.
#' * `"effects"`: penalized estimates of the variables selected in one group
#'   (argument `group`), one colour per study, to compare their signs.
#' * `"adhoc"`: ad hoc filter, `Q_s / threshold` for each group selected by
#'   MPSG and each study (log scale); a group is kept if the ratio is at least
#'   1 in every study.
#'
#' @param x An object of class `"mpsg_fit"`.
#' @param type `"manhattan"` (default), `"mic_path"`, `"effects"` or `"adhoc"`.
#' @param adhoc For `"manhattan"`: `TRUE` (after the ad hoc filter) or `FALSE`
#'   (selection of MPSG alone). Default: `TRUE` if the filter was applied.
#' @param group For `"effects"`: name of a group selected by MPSG.
#' @param threshold For `"manhattan"`: optional p-value at which a horizontal
#'   line is drawn (for instance `5e-8`).
#' @param thin For `"manhattan"`: if `TRUE`, the variables of the groups not
#'   selected by MPSG that have `p > 0.01` in a study are thinned in this
#'   study: one point is drawn per cell of a fine grid (about 1,200 columns and
#'   300 rows per panel, finer than the size of a point) and per shade of
#'   grey, so that the figure looks the same but is faster to draw and lighter.
#'   All the variables of the selected groups and all the variables with
#'   `p <= 0.01` are drawn. Default: `TRUE` above 100,000 variables.
#' @param ... Not used.
#'
#' @return A ggplot object.
#'
#' @seealso [mpsg_fit()], [selected_variables()], [adhoc_details()].
#' @examples
#' set.seed(2)
#' beta <- matrix(rnorm(60 * 2, sd = 0.03), 60, 2, dimnames = list(paste0("v", 1:60), c("S1", "S2")))
#' beta[1:3, ] <- beta[1:3, ] + 0.25
#' beta[31:32, 1] <- beta[31:32, 1] + 0.2
#' se <- matrix(0.03, 60, 2, dimnames = dimnames(beta))
#' dat <- mpsg_data(list(beta = beta, se = se, group = rep(paste0("G", 1:12), each = 5),
#'                       chr = rep(1:2, each = 30), pos = rep(seq(1e6, by = 2e4, length.out = 30), 2)),
#'                  n = c(S1 = 2000, S2 = 2000))
#' fit <- mpsg_fit(dat, control = mpsg_control(alpha = c(0.3, 0.7), nlambda = 10))
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   plot(fit, threshold = 5e-8)
#'   plot(fit, type = "mic_path")
#'   plot(fit, type = "effects", group = "G1")
#'   plot(fit, type = "adhoc")
#' }
#' @export
plot.mpsg_fit <- function(x, type = c("manhattan", "mic_path", "effects", "adhoc"), adhoc = TRUE, group = NULL,
                          threshold = NULL, thin = NULL, ...) {
  .need_ggplot2()
  type <- match.arg(type)
  switch(type,
         manhattan = .plot_manhattan(x, .use_adhoc(x, adhoc, !missing(adhoc)), threshold, thin),
         mic_path = .plot_mic_path(x),
         effects = .plot_effects(x, group),
         adhoc = .plot_adhoc(x))
}

.need_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("The plots of MPSG need the package ggplot2. Install it with install.packages(\"ggplot2\").", call. = FALSE)
  }
  invisible(TRUE)
}

.col_selected <- "#D55E00"
.col_band <- "#E69F00"
.col_greys <- c("#B3B3B3", "#7A7A7A")

# Label of a group for plotmath: name, then the number of selected variables in smaller type
.group_label <- function(name, n, italic = FALSE) {
  q <- function(z) paste0("\"", gsub("([\"\\\\])", "\\\\\\1", z), "\"")
  if (italic) paste0("italic(", q(name), ")~scriptstyle(italic(", q(paste0("(", n, ")")), "))")
  else paste0(q(name), "~scriptstyle(", q(paste0("(", n, ")")), ")")
}

# Rows of labels so that they do not overlap: greedy placement from left to right
.label_rows <- function(center, width) {
  o <- order(center)
  row <- integer(length(center))
  ends <- numeric(0)
  for (i in o) {
    lo <- center[i] - width[i] / 2
    k <- which(ends < lo)[1]
    if (is.na(k)) {
      ends <- c(ends, center[i] + width[i] / 2)
      k <- length(ends)
    } else {
      ends[k] <- center[i] + width[i] / 2
    }
    row[i] <- k
  }
  row
}

.plot_manhattan <- function(x, adhoc, threshold, thin) {
  est <- x$estimates
  G <- length(x$groups)
  m <- as.integer(x$m)
  P <- sum(m)
  gidx <- rep(seq_len(G), m)
  if (!is.null(est$chr)) {
    chr <- unlist(est$chr, use.names = FALSE)
    pos <- unlist(est$pos, use.names = FALSE)
    lev <- .chr_order(chr)
    ci <- match(chr, lev)
    lo <- vapply(seq_along(lev), function(k) min(pos[ci == k]), numeric(1))
    len <- vapply(seq_along(lev), function(k) max(pos[ci == k]), numeric(1)) - lo + 1
    gap <- 0.01 * sum(len)
    off <- c(0, cumsum(len + gap))[seq_along(lev)]
    xc <- off[ci] + pos - lo[ci]
    shade <- ci %% 2L
    breaks <- off + len / 2
    labels <- lev
    xlab <- "Chromosome"
  } else {
    message("No chromosome and position given to mpsg_data(): the variables are shown in the order of the data.")
    xc <- as.numeric(seq_len(P))
    shade <- gidx %% 2L
    breaks <- NULL
    labels <- NULL
    xlab <- "Variables (in the order of the data)"
  }
  sel_g <- x$selected$mpsg
  kept_g <- if (adhoc) x$selected$adhoc else sel_g
  sel_var <- unlist(lapply(seq_len(G), function(g) {
    if (x$groups[g] %in% sel_g) rowSums(x$coefficients[[g]] != 0) > 0 else rep(FALSE, m[g])
  }), use.names = FALSE)
  in_kept <- x$groups[gidx] %in% kept_g
  in_sel <- x$groups[gidx] %in% sel_g
  if (is.null(thin)) thin <- P > 1e5
  rows <- lapply(seq_along(x$studies), function(s) {
    b <- unlist(lapply(est$beta, function(z) z[, s]), use.names = FALSE)
    se <- unlist(lapply(est$se, function(z) z[, s]), use.names = FALSE)
    y <- -(stats::pnorm(-abs(b / se), log.p = TRUE) + log(2)) / log(10)
    colour <- ifelse(sel_var, ifelse(in_kept, .col_selected, "grey25"), .col_greys[shade + 1L])
    keep <- rep(TRUE, P)
    if (thin) keep <- .thin_keep(xc, y, shade, in_sel | y >= 2)
    data.frame(xc = xc[keep], y = y[keep], study = x$studies[s], colour = colour[keep], sel = sel_var[keep],
               stringsAsFactors = FALSE)
  })
  pts <- do.call(rbind, rows)
  pts$study <- factor(pts$study, levels = x$studies)
  rng <- diff(range(xc))
  if (rng == 0) rng <- 1
  p <- ggplot2::ggplot(pts, ggplot2::aes(x = xc, y = y))
  if (length(sel_g)) {
    gi <- match(sel_g, x$groups)
    gx <- lapply(gi, function(g) xc[gidx == g])
    pad <- 0.002 * rng + 0.4
    bands <- data.frame(xmin = vapply(gx, min, numeric(1)) - pad, xmax = vapply(gx, max, numeric(1)) + pad,
                        fill = ifelse(sel_g %in% kept_g, .col_band, "grey60"), stringsAsFactors = FALSE)
    p <- p + ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf, fill = fill),
                                inherit.aes = FALSE, alpha = 0.3) +
      ggplot2::scale_fill_identity()
  }
  p <- p +
    ggplot2::geom_point(data = pts[!pts$sel, ], ggplot2::aes(colour = colour), size = 0.6) +
    ggplot2::geom_point(data = pts[pts$sel, ], ggplot2::aes(colour = colour), size = 1.3) +
    ggplot2::scale_colour_identity()
  if (!is.null(threshold)) {
    p <- p + ggplot2::geom_hline(yintercept = -log10(threshold), linetype = "dashed", colour = "grey30", linewidth = 0.3)
  }
  if (length(sel_g)) {
    nsel <- vapply(gi, function(g) sum(rowSums(x$coefficients[[g]] != 0) > 0), numeric(1))
    removed <- !(sel_g %in% kept_g)
    center <- vapply(gx, function(z) (min(z) + max(z)) / 2, numeric(1))
    width <- (nchar(sel_g) + nchar(nsel) + 3) * rng / 110
    row <- .label_rows(center, width)
    top <- max(pts$y[pts$study == x$studies[1]], if (!is.null(threshold)) -log10(threshold), 1)
    labs <- data.frame(xc = center, ly = top * (1.06 + 0.09 * (row - 1)),
                       lab = mapply(.group_label, sel_g, nsel, removed),
                       colour = ifelse(removed, "grey45", "black"),
                       study = factor(x$studies[1], levels = x$studies), stringsAsFactors = FALSE)
    p <- p + ggplot2::geom_text(data = labs, ggplot2::aes(x = xc, y = ly, label = lab, colour = colour), parse = TRUE,
                                size = 3, vjust = 0, inherit.aes = FALSE) +
      ggplot2::geom_blank(data = data.frame(xc = center[1], y = max(labs$ly) * 1.08,
                                            study = factor(x$studies[1], levels = x$studies)))
  }
  p <- p + ggplot2::facet_grid(study ~ ., scales = "free_y") +
    ggplot2::labs(x = xlab, y = expression(-log[10](p)),
                  subtitle = .manhattan_subtitle(sel_g, kept_g, adhoc)) +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank())
  if (!is.null(breaks)) {
    p <- p + ggplot2::scale_x_continuous(breaks = breaks, labels = labels, expand = ggplot2::expansion(mult = 0.01))
  } else {
    p <- p + ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.01))
  }
  p
}

# Thinning of a Manhattan panel: the points in `always` are kept; of the others,
# one per cell of a grid of nx columns and ny rows over the panel and per shade
.thin_keep <- function(xc, y, shade, always, nx = 1200L, ny = 300L) {
  keep <- always
  rest <- which(!always)
  if (!length(rest)) return(keep)
  xr <- range(xc)
  wx <- if (diff(xr) > 0) diff(xr) / nx else 1
  ymax <- max(y, 1e-12)
  ix <- floor((xc[rest] - xr[1]) / wx)
  iy <- floor(y[rest] / ymax * ny)
  key <- (ix * (ny + 1) + iy) * 2 + shade[rest]
  keep[rest[!duplicated(key)]] <- TRUE
  keep
}

.manhattan_subtitle <- function(sel_g, kept_g, adhoc) {
  if (!length(sel_g)) return("No group selected by MPSG")
  if (!adhoc) return("Coloured bands: groups selected by MPSG (before the ad hoc filter)")
  if (!length(kept_g)) return("No group kept by the ad hoc filter; grey bands: groups selected by MPSG and removed by the filter")
  if (length(kept_g) == length(sel_g)) return("Coloured bands: groups selected after the ad hoc filter (no group removed by the filter)")
  "Coloured bands: groups selected after the ad hoc filter; grey bands: groups removed by the filter"
}

.plot_mic_path <- function(x) {
  best <- x$MIC
  unit <- x$unit
  path <- x$path
  explored <- data.frame(log_lambda = log(path$lambda), alpha_f = factor(path$alpha),
                         units = ((if (x$preset == "paper") path$MIC else path$MIC_explore) - best) / unit)
  if (x$preset == "paper") {
    refined <- data.frame(log_lambda = log(path$lambda), alpha_f = factor(path$alpha), units = (path$MIC - best) / unit)
  } else {
    r <- x$refined
    refined <- data.frame(log_lambda = log(r$lambda), alpha_f = factor(r$alpha, levels = levels(explored$alpha_f)),
                          units = (r$MIC - best) / unit)
  }
  near <- refined[refined$units <= 1 & refined$units > 0, ]
  retained <- data.frame(log_lambda = log(x$lambda), units = 0)
  cap <- max(10, min(100, 1.1 * max(refined$units)))
  low <- min(0, explored$units, na.rm = TRUE)
  # horizontal axis: values of lambda whose points are drawn within the vertical limits
  shown <- c(explored$log_lambda[!is.na(explored$units) & explored$units <= cap], refined$log_lambda, retained$log_lambda)
  xr <- range(shown)
  if (diff(xr) == 0) xr <- xr + c(-0.5, 0.5)
  ggplot2::ggplot(explored, ggplot2::aes(x = log_lambda, y = units, colour = alpha_f)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    ggplot2::geom_line(linewidth = 0.35) +
    ggplot2::geom_point(data = refined, size = 1.6) +
    ggplot2::geom_point(data = near, shape = 2, size = 3, colour = "black") +
    ggplot2::geom_point(data = retained, ggplot2::aes(x = log_lambda, y = units), inherit.aes = FALSE,
                        shape = 1, size = 5, stroke = 1.1, colour = "black") +
    ggplot2::scale_colour_viridis_d(name = "alpha", end = 0.9) +
    ggplot2::coord_cartesian(xlim = xr, ylim = c(low, cap)) +
    ggplot2::labs(x = expression(log(lambda)), y = "MIC - best MIC (units)",
                  subtitle = if (x$preset == "paper") "Settings of the paper: every point fitted once; circle: model retained"
                             else paste("Lines: exploration; dots: refined points; circle: model retained;",
                                        "triangles: within one unit of the best MIC")) +
    ggplot2::theme_bw()
}

.plot_effects <- function(x, group) {
  if (is.null(group) || length(group) != 1) stop("Give the name of one group: plot(fit, type = \"effects\", group = ...).",
                                                 call. = FALSE)
  if (!(group %in% x$groups)) stop("Unknown group: ", group, ".", call. = FALSE)
  if (!(group %in% x$selected$mpsg)) stop("Group ", group, " is not selected by MPSG: no estimate to show.", call. = FALSE)
  b <- x$coefficients[[group]]
  r <- which(rowSums(b != 0) > 0)
  v <- rownames(b)[r]
  d <- data.frame(variable = factor(rep(v, ncol(b)), levels = v), study = factor(rep(x$studies, each = length(r)),
                                                                              levels = x$studies),
                  coef = as.numeric(b[r, , drop = FALSE]))
  same <- sum(apply(sign(b[r, , drop = FALSE]), 1, function(z) length(unique(z[z != 0])) <= 1))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = variable, y = coef, fill = study)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75) +
    ggplot2::scale_fill_brewer(palette = "Dark2") +
    ggplot2::labs(x = NULL, y = "Penalized estimate", title = group,
                  subtitle = sprintf("%d selected variables; same sign in all studies (or zero): %d", length(r), same)) +
    ggplot2::theme_bw()
  if (length(r) > 12) {
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5,
                                                                size = if (length(r) > 60) 5 else 8))
  }
  p
}

.plot_adhoc <- function(x) {
  sel <- x$selected$mpsg
  if (!length(sel)) {
    return(ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = "No group selected by MPSG") +
             ggplot2::theme_void())
  }
  a <- x$adhoc_table[x$adhoc_table$group %in% sel, ]
  ok <- tapply(a$pass, factor(a$group, levels = sel), all)
  a$ratio <- pmax(a$Q / a$threshold, 1e-3)
  a$group <- factor(a$group, levels = rev(sel))
  a$study <- factor(a$study, levels = x$studies)
  a$pass <- factor(ifelse(a$pass, "yes", "no"), levels = c("yes", "no"))
  a$status <- factor(ifelse(ok[as.character(a$group)], "kept by the filter", "removed by the filter"),
                     levels = c("kept by the filter", "removed by the filter"))
  ggplot2::ggplot(a, ggplot2::aes(x = ratio, y = group, colour = study, shape = pass)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey30") +
    ggplot2::geom_point(size = 2.4, stroke = 1) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_shape_manual(values = c(yes = 16, no = 1), name = "Q above the threshold", drop = FALSE) +
    ggplot2::scale_colour_brewer(palette = "Dark2") +
    ggplot2::facet_grid(status ~ ., scales = "free_y", space = "free_y") +
    ggplot2::labs(x = "Q / threshold (log scale)", y = NULL,
                  subtitle = "Groups selected by MPSG; a group is kept if Q is above the threshold in every study") +
    ggplot2::theme_bw()
}
