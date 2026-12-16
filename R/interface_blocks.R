# Artificial blocks: partition of the variables of a group, common to all the
# studies, by a threshold and by the automatic split of large groups;
# application of a partition (from these rules or from set_blocks()) to the
# (group, study) pairs.
#
# The method uses the covariance V of the estimates only through the precision
# V^-1. Artificial blocks approximate the precision: within a block, the
# precision is kept exactly (diagonal block of V^-1); the terms of V^-1 between
# blocks are neglected. The blocks are chosen, and the approximation measured,
# on the scaled precision P (V^-1 scaled to unit diagonal; for joint
# estimates, the correlations between the variables themselves).
#
# A partition is a list of blocks, each a sorted vector of positions of
# variables in the group, the blocks ordered by their first variable. In every
# study, the blocks used in the computation are the intersections of the
# artificial blocks with the exact blocks of V (the diagonal blocks of V^-1 of
# different exact blocks are zero); their precision is taken from the inverse
# of the covariance of the exact block that contains them (`prec_from` of the
# pair, given to the engine). The ad hoc filter is not affected (it is computed
# on the data as given).

# P comes from a matrix inversion: values that differ by less than this are
# considered equal (ties of the cutting rule, comparison with a threshold),
# so that the blocks and the warnings do not depend on rounding errors
.pcor_tol <- 1e-10

# Scaled precision of a pair (ND): V (with the regularization, if any) is
# inverted exact block by exact block; zero diagonal
.pair_pcor <- function(pair) {
  V <- .pair_cov(pair)
  m <- nrow(V)
  P <- matrix(0, m, m)
  ex <- if (is.null(pair$exact_blocks)) list(seq_len(m)) else pair$exact_blocks
  for (e in ex) {
    Pe <- solve(V[e, e, drop = FALSE])
    P[e, e] <- (Pe + t(Pe)) / 2
  }
  d <- diag(P)
  P <- P / sqrt(outer(d, d))
  diag(P) <- 0
  P
}

# Precision of a pair with artificial blocks (used by the preset "paper"): the
# diagonal blocks of V^-1, each taken from the inverse of the covariance of its
# parent block (an exact block), zero between the blocks
.block_precision <- function(V, blocks, prec_from) {
  m <- nrow(V)
  P <- matrix(0, m, m)
  for (e in prec_from) {
    Pe <- solve(V[e, e, drop = FALSE])
    Pe <- (Pe + t(Pe)) / 2
    for (b in blocks) {
      if (!(b[1] %in% e)) next
      loc <- match(b, e)
      P[b, b] <- Pe[loc, loc]
    }
  }
  P
}

# Scaled precisions of the studies of a group (NULL for a study in mode D)
.group_pcors <- function(pairs) {
  lapply(pairs, function(p) if (p$mode == "ND") .pair_pcor(p) else NULL)
}

# Maximum over the studies in mode ND of |P| (A) and, if needed, sum over the
# studies of P^2 (B); NULL if no study is in mode ND
.cor_summaries <- function(pcors, squares = TRUE) {
  A <- B <- NULL
  for (P in pcors) {
    if (is.null(P)) next
    A <- if (is.null(A)) abs(P) else pmax(A, abs(P))
    if (squares) B <- if (is.null(B)) P^2 else B + P^2
  }
  if (is.null(A)) return(NULL)
  list(A = A, B = B)
}

# Connected components of the graph "|P| > threshold" (A: maximum over the
# studies of |P|), as a partition
.threshold_partition <- function(A, threshold) {
  m <- nrow(A)
  adj <- A > threshold + .pcor_tol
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

# Split of a sequence of n variables into contiguous blocks of at most
# max_block variables. a: maximum over the studies of |P|; b: sum over the
# studies of P^2 (zero diagonals). Among the contiguous partitions into blocks
# of at most max_block variables, the one
#   1. whose largest neglected value of a (between two blocks) is the smallest
#      (up to .pcor_tol);
#   2. then with the fewest blocks;
#   3. then with the smallest sum of b between blocks (sums equal up to
#      rounding, relative difference below 1e-10, are ties);
#   4. then with the most balanced blocks (smallest sum of the squared sizes:
#      for two blocks, the cut closest to the middle);
#   5. then with the first cuts.
# A pair of variables is in different blocks if and only if it straddles a cut,
# so the largest neglected value of a partition is the largest, over its cuts c,
# of mx(c), the largest a between a variable in 1..c and one in c+1..n. Step 1:
# smallest t such that the cuts with mx(c) <= t leave no piece larger than
# max_block (binary search on the values of mx). Steps 2 to 5: dynamic
# programming over the admissible cuts (mx(c) <= t), maximizing the sum of b
# within the blocks (two-dimensional cumulative sums). Time O(n^2) for mx and
# the cumulative sums, O(n max_block) for the dynamic programming.
# Returns list(cuts, max_cross).
.best_cuts <- function(a, b, max_block) {
  n <- nrow(a)
  if (n <= max_block) return(list(cuts = integer(0), max_cross = 0))
  # S[i, j] = max over j' >= j of a[i, j']; C[i, j] = max over i' <= i of S[i', j]; mx(c) = C[c, c + 1]
  S <- t(apply(a, 1, function(r) rev(cummax(rev(r)))))
  C <- apply(S, 2, cummax)
  mx <- C[cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)]
  rm(S, C)
  feasible <- function(t) all(diff(c(0L, which(mx <= t), n)) <= max_block)
  vals <- sort(unique(mx))
  lo <- 1L
  hi <- length(vals)
  while (lo < hi) {
    mid <- (lo + hi) %/% 2L
    if (feasible(vals[mid])) hi <- mid else lo <- mid + 1L
  }
  t <- vals[lo] + .pcor_tol
  # W[i + 1, j + 1] = sum of b[1..i, 1..j]; sum within the block s..e: wsum(s, e)
  W <- matrix(0, n + 1L, n + 1L)
  W[-1, -1] <- t(apply(apply(b, 2, cumsum), 1, cumsum))
  wsum <- function(s, e) W[cbind(e + 1L, e + 1L)] - W[cbind(s, e + 1L)] - W[cbind(e + 1L, s)] + W[cbind(s, s)]
  ends <- c(which(mx <= t), n)            # possible ends of a block
  starts <- c(0L, which(mx <= t))         # possible positions of the previous cut
  cnt <- rep(NA_integer_, n + 1L)         # indexed by position + 1
  ws <- sq <- rep(NA_real_, n + 1L)
  prev <- rep(NA_integer_, n + 1L)
  cnt[1] <- 0L
  ws[1] <- sq[1] <- 0
  for (e in ends) {
    j <- starts[starts < e & starts >= e - max_block]
    j <- j[!is.na(cnt[j + 1L])]
    if (!length(j)) next
    c1 <- cnt[j + 1L] + 1L
    w1 <- ws[j + 1L] + wsum(j + 1L, rep(e, length(j)))
    s1 <- sq[j + 1L] + (e - j)^2
    k <- which(c1 == min(c1))
    k <- k[w1[k] >= max(w1[k]) - 1e-10 * max(abs(w1[k]))]
    k <- k[order(s1[k], j[k])][1]
    cnt[e + 1L] <- c1[k]
    ws[e + 1L] <- w1[k]
    sq[e + 1L] <- s1[k]
    prev[e + 1L] <- j[k]
  }
  cuts <- integer(0)
  e <- prev[n + 1L]
  while (e > 0L) {
    cuts <- c(e, cuts)
    e <- prev[e + 1L]
  }
  list(cuts = cuts, max_cross = if (length(cuts)) max(mx[cuts]) else 0)
}

# Split of a block (positions idx, in the order of the group) into contiguous
# blocks of at most max_block variables, by the rule of .best_cuts()
.split_block <- function(idx, A, B, max_block) {
  if (length(idx) <= max_block) return(list(idx))
  cuts <- .best_cuts(A[idx, idx, drop = FALSE], B[idx, idx, drop = FALSE], max_block)$cuts
  unname(split(idx, findInterval(seq_along(idx), cuts + 1L)))
}

# Partition of group g from the rules of the data (threshold, then automatic
# split of the blocks larger than max_group_size), on the scaled precisions;
# NULL if nothing is cut. threshold: NULL or a number; auto: logical.
# Returns list(blocks, rule, pcors) (pcors: scaled precisions of the studies,
# reused to apply the partition).
.rule_partition <- function(data, g, threshold, auto, max_group_size, max_block_size) {
  m <- data$m[[g]]
  pairs <- data$pairs[[g]]
  if (m <= 1 || !any(vapply(pairs, `[[`, character(1), "mode") == "ND")) return(NULL)
  pcors <- .group_pcors(pairs)
  bl <- list(seq_len(m))
  rule <- character(0)
  if (!is.null(threshold)) {
    cs <- .cor_summaries(pcors, squares = auto && m > max_group_size)
    bl <- .threshold_partition(cs$A, threshold)
    if (length(bl) > 1) rule <- paste0("threshold ", format(threshold))
  }
  if (auto && any(lengths(bl) > max_group_size)) {
    if (is.null(threshold) || is.null(cs$B)) cs <- .cor_summaries(pcors, squares = TRUE)
    nb <- length(bl)
    bl <- unlist(lapply(bl, function(z) {
      if (length(z) > max_group_size) .split_block(z, cs$A, cs$B, max_block_size) else list(z)
    }), recursive = FALSE)
    if (length(bl) > nb) rule <- c(rule, "automatic split")
  }
  if (length(bl) <= 1) return(NULL)
  list(blocks = .order_partition(bl), rule = paste(rule, collapse = ", "), pcors = pcors)
}

.order_partition <- function(bl) {
  bl <- lapply(bl, function(z) sort(as.integer(z)))
  bl[order(vapply(bl, `[`, integer(1), 1))]
}

# Blocks used in the computation for every pair of group g: intersections of
# the blocks of the partition bl with the exact blocks of the pair (NULL: no
# partition, exact blocks only). When the partition cuts an exact block, the
# exact blocks are given to the engine as parent blocks (`prec_from`): the
# precision of a block is then the diagonal block of the precision. pcors:
# scaled precisions of the studies (computed if NULL). Returns list(pairs,
# record), record giving the partition and the measures of the approximation
# (on the scaled precision; NULL without partition).
.apply_partition <- function(data, g, bl, rule, pcors = NULL) {
  pairs <- data$pairs[[g]]
  if (is.null(bl)) {
    for (s in seq_along(pairs)) {
      if (pairs[[s]]$mode != "ND") next
      pairs[[s]]["blocks"] <- list(pairs[[s]]$exact_blocks)
      pairs[[s]]$prec_from <- NULL
    }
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
    P <- if (is.null(pcors)) .pair_pcor(pairs[[s]]) else pcors[[s]]
    tot <- sum(P^2)
    lo <- sum(P[between]^2)
    mx <- if (any(between)) max(abs(P[between])) else 0
    per_study <- rbind(per_study, data.frame(study = data$studies[s], lost_share = if (tot > 0) lo / tot else 0,
                                             max_neglected = mx, stringsAsFactors = FALSE))
    lost <- c(lost, lo)
    total <- c(total, tot)
    max_neg <- max(max_neg, mx)
    # blocks of the computation: intersections of the artificial blocks with the exact blocks
    ex <- pairs[[s]]$exact_blocks
    lab_ex <- integer(m)
    if (is.null(ex)) lab_ex[] <- 1L else for (k in seq_along(ex)) lab_ex[ex[[k]]] <- k
    cells <- .order_partition(unname(split(seq_len(m), (lab - 1L) * max(lab_ex) + lab_ex)))
    pairs[[s]]["blocks"] <- list(if (length(cells) > 1) cells else NULL)
    n_ex <- if (is.null(ex)) 1L else length(ex)
    pairs[[s]]$prec_from <- if (length(cells) > n_ex) (if (is.null(ex)) list(seq_len(m)) else ex) else NULL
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
    if (is.null(cr) || !(cr$max_neglected > thr + .pcor_tol)) return(NULL)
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
                 "Cutting strongly correlated variables can change the whole selection, not only that of ",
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
                                                      "(warn_neglected): cutting strongly correlated variables ",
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
