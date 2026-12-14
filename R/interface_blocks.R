# Artificial blocks: partition of the variables of a group, common to all the
# studies, by a threshold on the correlations and by the automatic split of
# large groups; application of a partition (from these rules or from
# set_blocks()) to the (group, study) pairs.
#
# A partition is a list of blocks, each a sorted vector of positions of
# variables in the group, the blocks ordered by their first variable. The
# correlations between different blocks are set to zero in every study; the
# blocks used in the computation are then, study by study, the exact blocks
# (connected components) of the matrix so modified. The ad hoc filter is not
# affected (it is computed on the data as given).

# Correlation matrix of a pair (ND), from the covariance as given (without the
# regularization, which only changes the diagonal); zero diagonal
.pair_cor <- function(pair) {
  given <- pair
  given$lazy$ridge <- FALSE
  V0 <- .pair_cov(given)
  d <- diag(V0)
  R <- V0 / sqrt(outer(d, d))
  diag(R) <- 0
  R
}

# Maximum over the studies in mode ND of |r| (A) and, if needed, sum over the
# studies of r^2 (B); NULL if no study is in mode ND
.cor_summaries <- function(pairs, squares = TRUE) {
  A <- B <- NULL
  for (p in pairs) {
    if (p$mode != "ND") next
    R <- .pair_cor(p)
    A <- if (is.null(A)) abs(R) else pmax(A, abs(R))
    if (squares) B <- if (is.null(B)) R^2 else B + R^2
  }
  if (is.null(A)) return(NULL)
  list(A = A, B = B)
}

# Connected components of the graph "|r| > threshold" (A: maximum over the
# studies of |r|), as a partition
.threshold_partition <- function(A, threshold) {
  m <- nrow(A)
  adj <- A > threshold
  diag(adj) <- FALSE
  lab <- integer(m)
  cur <- 0L
  for (i in seq_len(m)) {
    if (lab[i]) next
    cur <- cur + 1L
    lab[i] <- cur
    q <- i
    while (length(q)) {
      nb <- which(colSums(adj[q, , drop = FALSE]) > 0 & lab == 0L)
      lab[nb] <- cur
      q <- nb
    }
  }
  unname(split(seq_len(m), lab))
}

# Choice of the cut of a sequence of n variables into K = ceiling(n / max_block)
# blocks: among the cuts (after the c-th variable) that still allow K blocks of
# at most max_block variables, the one with the smallest largest neglected
# correlation (a: maximum over the studies of |r|, between a variable on each
# side), ties broken by the smallest sum over the studies of r^2 across the cut
# (b; sums equal up to rounding, relative difference below 1e-10, are ties),
# then by the cut closest to the middle, then by the first one.
# Returns list(cut, max_cross, sum_cross).
.choose_cut <- function(a, b, max_block) {
  n <- nrow(a)
  K <- ceiling(n / max_block)
  cand <- seq_len(n - 1L)
  cand <- cand[ceiling(cand / max_block) + ceiling((n - cand) / max_block) == K]
  # largest |r| across the cut: S[i, j] = max over j' >= j of a[i, j'];
  # C[i, j] = max over i' <= i of S[i', j]; max_cross(c) = C[c, c + 1]
  S <- t(apply(a, 1, function(r) rev(cummax(rev(r)))))
  C <- apply(S, 2, cummax)
  mx <- C[cbind(cand, cand + 1L)]
  # sum of r^2 across the cut, from the two-dimensional cumulative sums of b
  P <- t(apply(apply(b, 2, cumsum), 1, cumsum))
  sq <- P[cbind(cand, n)] - P[cbind(cand, cand)]
  k <- which(mx == min(mx))
  k <- k[sq[k] <= min(sq[k]) + 1e-10 * max(sq[k])]
  k <- k[order(abs(cand[k] - n / 2), cand[k])][1]
  list(cut = cand[k], max_cross = mx[k], sum_cross = sq[k])
}

# Recursive split of a block (positions idx, in the order of the group) into
# blocks of at most max_block variables
.split_block <- function(idx, A, B, max_block) {
  n <- length(idx)
  if (n <= max_block) return(list(idx))
  ch <- .choose_cut(A[idx, idx, drop = FALSE], B[idx, idx, drop = FALSE], max_block)
  c(.split_block(idx[seq_len(ch$cut)], A, B, max_block),
    .split_block(idx[(ch$cut + 1L):n], A, B, max_block))
}

# Partition of group g from the rules of the data (threshold, then automatic
# split of the blocks larger than max_group_size); NULL if nothing is cut.
# threshold: NULL or a number; auto: logical.
.rule_partition <- function(data, g, threshold, auto, max_group_size, max_block_size) {
  m <- data$m[[g]]
  pairs <- data$pairs[[g]]
  if (m <= 1 || !any(vapply(pairs, `[[`, character(1), "mode") == "ND")) return(NULL)
  bl <- list(seq_len(m))
  rule <- character(0)
  if (!is.null(threshold)) {
    cs <- .cor_summaries(pairs, squares = auto && m > max_group_size)
    bl <- .threshold_partition(cs$A, threshold)
    if (length(bl) > 1) rule <- paste0("threshold ", format(threshold))
  }
  if (auto && any(lengths(bl) > max_group_size)) {
    if (is.null(threshold) || is.null(cs$B)) cs <- .cor_summaries(pairs, squares = TRUE)
    nb <- length(bl)
    bl <- unlist(lapply(bl, function(z) {
      if (length(z) > max_group_size) .split_block(z, cs$A, cs$B, max_block_size) else list(z)
    }), recursive = FALSE)
    if (length(bl) > nb) rule <- c(rule, "automatic split")
  }
  if (length(bl) <= 1) return(NULL)
  list(blocks = .order_partition(bl), rule = paste(rule, collapse = ", "))
}

.order_partition <- function(bl) {
  bl <- lapply(bl, function(z) sort(as.integer(z)))
  bl[order(vapply(bl, `[`, integer(1), 1))]
}

# Blocks used in the computation for every pair of group g: exact blocks of
# the matrices with zeros between the blocks of the partition bl (NULL: no
# partition, exact blocks only). Returns list(pairs, record), record giving
# the partition and the measures of the approximation (NULL without
# partition).
.apply_partition <- function(data, g, bl, rule) {
  pairs <- data$pairs[[g]]
  if (is.null(bl)) {
    for (s in seq_along(pairs)) if (pairs[[s]]$mode == "ND") pairs[[s]]["blocks"] <- list(pairs[[s]]$exact_blocks)
    return(list(pairs = pairs, record = NULL))
  }
  m <- data$m[[g]]
  lab <- integer(m)
  for (k in seq_along(bl)) lab[bl[[k]]] <- k
  between <- outer(lab, lab, "!=")
  lost <- total <- numeric(0)
  max_neg <- 0
  per_study <- data.frame(study = character(0), lost_share = numeric(0), max_neglected = numeric(0),
                          stringsAsFactors = FALSE)
  for (s in seq_along(pairs)) {
    if (pairs[[s]]$mode != "ND") next
    R <- .pair_cor(pairs[[s]])
    tot <- sum(R^2)
    lo <- sum(R[between]^2)
    mx <- if (any(between)) max(abs(R[between])) else 0
    per_study <- rbind(per_study, data.frame(study = data$studies[s], lost_share = if (tot > 0) lo / tot else 0,
                                             max_neglected = mx, stringsAsFactors = FALSE))
    lost <- c(lost, lo)
    total <- c(total, tot)
    max_neg <- max(max_neg, mx)
    # exact blocks of the modified matrix: components within each block
    comp <- unlist(lapply(bl, function(z) {
      cz <- .components(R[z, z, drop = FALSE])
      if (is.null(cz)) list(z) else lapply(cz, function(k) z[k])
    }), recursive = FALSE)
    pairs[[s]]["blocks"] <- list(if (length(comp) > 1) .order_partition(comp) else NULL)
  }
  list(pairs = pairs,
       record = list(blocks = bl, rule = rule, lost_share = if (sum(total) > 0) sum(lost) / sum(total) else 0,
                     max_neglected = max_neg, per_study = per_study))
}

# Alert on large neglected correlations ---------------------------------------------------

.warn_neglected_of <- function(data) {
  v <- data$block_settings$warn_neglected
  if (is.null(v)) 0.5 else v
}

# Groups whose artificial blocks neglect a correlation above warn_neglected
# (maximum over the studies), by decreasing largest neglected correlation
# (equal up to rounding: in the order of the groups)
.neglected_table <- function(data) {
  thr <- .warn_neglected_of(data)
  rows <- lapply(seq_along(data$groups), function(g) {
    cr <- .cut_record(data, g)
    if (is.null(cr) || !(cr$max_neglected > thr)) return(NULL)
    data.frame(group = data$groups[g], max_neglected = cr$max_neglected, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) return(data.frame(group = character(0), max_neglected = numeric(0), stringsAsFactors = FALSE))
  out <- out[order(-signif(out$max_neglected, 10), match(out$group, data$groups)), , drop = FALSE]
  rownames(out) <- NULL
  out
}

.neglected_message <- function(tab, thr) {
  sprintf(paste0("Artificial blocks neglect correlations above %s (warn_neglected) in %d group%s: %s. ",
                 "Cutting highly correlated joint estimates can change the whole selection, not only that of ",
                 "these groups."),
          format(thr), nrow(tab), if (nrow(tab) > 1) "s" else "",
          .list_names(sprintf("%s (%.3g)", tab$group, tab$max_neglected), 10))
}

# Rows of type "neglected" of the table of warnings, from the current blocks;
# the alert counts as one warning
.update_neglected <- function(data) {
  w <- data$warnings
  had <- any(w$type == "neglected")
  w <- w[w$type != "neglected", , drop = FALSE]
  tab <- .neglected_table(data)
  if (nrow(tab)) {
    w <- rbind(w, data.frame(group = tab$group, study = NA_character_, type = "neglected",
                             message = sprintf(paste0("Artificial blocks neglect a correlation of %.3g, above %s ",
                                                      "(warn_neglected): cutting highly correlated joint estimates ",
                                                      "can change the whole selection."),
                                               tab$max_neglected, format(.warn_neglected_of(data))),
                             stringsAsFactors = FALSE))
  }
  rownames(w) <- NULL
  data$warnings <- w
  data$n_warnings <- as.integer(data$n_warnings - had + (nrow(tab) > 0))
  data
}

# Checks of the options of the artificial blocks of mpsg_data()
.check_block_options <- function(threshold, max_group_size, max_block_size) {
  if (!is.null(threshold) && (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold) ||
                              threshold < 0 || threshold >= 1)) {
    stop("'block_threshold' must be NULL or a number in [0, 1).", call. = FALSE)
  }
  for (a in list(list("max_group_size", max_group_size), list("max_block_size", max_block_size))) {
    v <- a[[2]]
    if (!is.numeric(v) || length(v) != 1 || is.na(v) || v < 1 || v != round(v)) {
      stop("'", a[[1]], "' must be a positive whole number.", call. = FALSE)
    }
  }
  if (max_block_size > max_group_size) {
    stop("'max_block_size' must not exceed 'max_group_size'.", call. = FALSE)
  }
  invisible(NULL)
}
