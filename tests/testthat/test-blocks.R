# Tests of the artificial blocks: threshold and automatic split of large groups, set_blocks(). The blocks are
# chosen and measured on the scaled precision P (V^-1 scaled to unit diagonal) and approximate the precision
# (diagonal blocks of V^-1 kept, terms between blocks neglected).

E <- asNamespace("MPSG")

# Covariance of joint estimates from a matrix L of correlations between the variables (the scaled precision):
# V = D^1/2 L^-1 D^1/2 (D: squared standard errors). Exact zeros of L between sets of variables give exact zeros
# in V (inversion set by set).
cov_from_ld <- function(L, se, sets = list(seq_len(nrow(L)))) {
  V <- matrix(0, nrow(L), nrow(L))
  for (k in sets) V[k, k] <- solve(L[k, k, drop = FALSE])
  V <- (V + t(V)) / 2
  V * outer(se, se) / sqrt(outer(diag(V), diag(V)))
}

# G groups of 12 variables, 2 studies; within each group, two sets of 6 variables (L_ij = rho^|i - j| within a
# set) with L = `cross` (one value per study) between the two sets.
sim_blocks <- function(G = 3, cross = c(0.03, 0.01), rho = 0.6, seed = 2) {
  set.seed(seed)
  m <- 12
  studies <- c("S1", "S2")
  half <- rep(1:2, each = 6)
  long <- list()
  cor <- list(S1 = list(), S2 = list())
  cov <- list(S1 = list(), S2 = list())
  ld <- list(S1 = list(), S2 = list())
  for (g in seq_len(G)) {
    gn <- paste0("G", g)
    v <- paste0(gn, "_v", seq_len(m))
    for (s in 1:2) {
      L <- rho^abs(outer(seq_len(m), seq_len(m), "-"))
      L[outer(half, half, "!=")] <- cross[s]
      se <- runif(m, 0.04, 0.06)
      V <- cov_from_ld(L, se, if (cross[s] == 0) list(1:6, 7:12) else list(1:12))
      b <- drop(crossprod(chol(V), rnorm(m))) + if (g == 1) 0.2 else 0
      dimnames(V) <- dimnames(L) <- list(v, v)
      long[[length(long) + 1]] <- data.frame(variable = v, group = gn, study = studies[s], beta = b, se = se)
      cov[[s]][[gn]] <- V
      cor[[s]][[gn]] <- cov2cor(V)
      ld[[s]][[gn]] <- L
    }
  }
  list(long = do.call(rbind, long), cor = cor, cov = cov, ld = ld, n = c(S1 = 2000, S2 = 2500))
}

# Covariances with the precision replaced by its diagonal blocks (by hand)
cov_block_precision <- function(cov, blocks) {
  lapply(cov, function(s) lapply(s, function(V) {
    Q <- solve(V)
    Q <- (Q + t(Q)) / 2
    W <- matrix(0, nrow(V), ncol(V), dimnames = dimnames(V))
    for (k in blocks) W[k, k] <- solve(Q[k, k])
    W
  }))
}

# Brute force over all the contiguous partitions of 1..n into blocks of at most max_block: lexicographic
# optimum (largest neglected a, number of blocks, sum of neglected b, sum of squared sizes, first cuts)
brute_cuts <- function(a, b, max_block) {
  n <- nrow(a)
  comp <- function(rest) {
    if (rest == 0) return(list(integer(0)))
    out <- list()
    for (k in seq_len(min(max_block, rest))) for (r in comp(rest - k)) out[[length(out) + 1]] <- c(k, r)
    out
  }
  best <- NULL
  for (sz in comp(n)) {
    lab <- rep(seq_along(sz), sz)
    btw <- outer(lab, lab, "!=")
    key <- c(if (any(btw)) max(a[btw]) else 0, length(sz), sum(b[btw]), sum(sz^2))
    cuts <- head(cumsum(sz), -1)
    if (is.null(best) || key[1] < best$key[1] ||
        (key[1] == best$key[1] && (key[2] < best$key[2] ||
          (key[2] == best$key[2] && (key[3] < best$key[3] - 1e-10 * best$key[3] ||
            (abs(key[3] - best$key[3]) <= 1e-10 * best$key[3] && key[4] < best$key[4])))))) {
      best <- list(key = key, cuts = cuts)
    }
  }
  best
}

ctrl <- mpsg_control(alpha = c(0.3, 0.7), nlambda = 8)
same_fit <- function(f1, f2) {
  expect_identical(f1$MIC, f2$MIC)
  expect_identical(f1$coefficients, f2$coefficients)
  expect_identical(f1$path, f2$path)
  expect_identical(f1$refined, f2$refined)
}
x <- sim_blocks()
between <- outer(rep(1:2, each = 6), rep(1:2, each = 6), "!=")

test_that("the scaled precision of joint estimates is the matrix of correlations between the variables", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  P <- E$.pair_pcor(d$pairs$G1$S1)
  L <- x$ld$S1$G1
  diag(L) <- 0
  expect_equal(P, unname(L), tolerance = 1e-10)
})

test_that("a threshold that separates nothing, or a group of exactly max_group_size variables, changes nothing", {
  d0 <- mpsg_data(x$long, n = x$n, cov = x$cov)
  d1 <- mpsg_data(x$long, n = x$n, cov = x$cov, block_threshold = 0.005)
  d2 <- mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 12, max_block_size = 5)
  for (d in list(d1, d2)) {
    expect_identical(d$pairs, d0$pairs)
    expect_true(all(vapply(d$rule_blocks, is.null, TRUE)))
    expect_identical(d$adhoc, d0$adhoc)
  }
  f0 <- mpsg_fit(d0, control = ctrl)
  same_fit(mpsg_fit(d1, control = ctrl), f0)
  same_fit(mpsg_fit(d2, control = ctrl), f0)
})

test_that("artificial blocks equal to the exact blocks: same blocks and results, to the bit", {
  y <- sim_blocks(cross = c(0, 0))
  d0 <- mpsg_data(y$long, n = y$n, cov = y$cov)
  expect_identical(d0$pairs$G1$S1$blocks, list(1:6, 7:12))
  d1 <- mpsg_data(y$long, n = y$n, cov = y$cov, block_threshold = 0.05)
  d2 <- mpsg_data(y$long, n = y$n, cov = y$cov, blocks = "auto", max_group_size = 10, max_block_size = 6)
  for (d in list(d1, d2)) {
    expect_identical(d$pairs, d0$pairs)
    expect_identical(d$rule_blocks$G2$blocks, list(1:6, 7:12))
    expect_identical(d$rule_blocks$G2$lost_share, 0)
    expect_identical(d$rule_blocks$G2$max_neglected, 0)
  }
  expect_identical(d1$rule_blocks$G1$rule, "threshold 0.05")
  expect_identical(d2$rule_blocks$G1$rule, "automatic split")
  f0 <- mpsg_fit(d0, control = ctrl)
  same_fit(mpsg_fit(d1, control = ctrl), f0)
  same_fit(mpsg_fit(d2, control = ctrl), f0)
})

test_that("a fit with artificial blocks is the fit on the covariance [block-diag((V^-1)_bb)]^-1 given by hand", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov, block_threshold = 0.05)
  expect_identical(d$pairs$G1$S1$blocks, list(1:6, 7:12))
  # the precision of the blocks is kept in the object: the diagonal blocks of V^-1
  Q <- solve(unname(x$cov$S1$G1))
  Q <- (Q + t(Q)) / 2
  expect_identical(d$pairs$G1$S1$prec_blocks, list(Q[1:6, 1:6], Q[7:12, 7:12]))
  dz <- mpsg_data(x$long, n = x$n, cov = cov_block_precision(x$cov, list(1:6, 7:12)))
  expect_null(dz$pairs$G1$S1$prec_blocks)
  for (w in c("adaptive", "standard")) {
    f1 <- mpsg_fit(d, weights = w, control = ctrl)
    f2 <- mpsg_fit(dz, weights = w, control = ctrl)
    # not to the bit: the hand-made covariance is inverted back block by block; the coefficients then agree
    # up to the tolerance of the ADMM
    expect_identical(f1$diagnostics$best_id, f2$diagnostics$best_id)
    expect_equal(f1$MIC, f2$MIC, tolerance = 1e-10)
    expect_equal(f1$coefficients, f2$coefficients, tolerance = 1e-4)
    expect_identical(f1$selected, f2$selected)
  }
  # also with correlations given (instead of covariances)
  dc <- mpsg_data(x$long, n = x$n, cor = x$cor, block_threshold = 0.05)
  rz <- lapply(cov_block_precision(x$cor, list(1:6, 7:12)), lapply, cov2cor)
  f1 <- mpsg_fit(dc, control = ctrl)
  f2 <- mpsg_fit(mpsg_data(x$long, n = x$n, cor = rz), control = ctrl)
  expect_identical(f1$diagnostics$best_id, f2$diagnostics$best_id)
  expect_equal(f1$coefficients, f2$coefficients, tolerance = 1e-4)
})

test_that("the precision of a block is the diagonal block of the precision, not the inverse of the block of V", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov, block_threshold = 0.05)
  inp <- E$.engine_input(d)
  # the covariance of a study with kept precision blocks is not given to the engine
  expect_null(inp$sumstat[[1]]$covar[[1]])
  ed <- E$.v2_data(inp$sumstat, unname(d$n), blocks = inp$blocks, prec_blocks = inp$prec_blocks)
  pg <- E$.v2_prep_group(ed$groups[[1]], ed$n_s, adaptive = FALSE, alphas = 0.5)
  Q <- solve(unname(x$cov$S1$G1))
  for (k in 1:2) {
    bl <- pg$st[[1]]$blocks[[k]]
    expect_equal(bl$Q %*% diag(bl$d) %*% t(bl$Q), Q[bl$idx, bl$idx], tolerance = 1e-10)
  }
  # the inverse of the block of V (cutting V) differs
  V <- unname(x$cov$S1$G1)
  expect_gt(max(abs(solve(V[1:6, 1:6]) - Q[1:6, 1:6])) / max(abs(Q[1:6, 1:6])), 1e-4)
})

test_that("rule of the cut: brute force over all the partitions (largest neglected value, fewest blocks, sums)", {
  set.seed(3)
  for (n in c(7, 9, 11)) for (mb in c(3, 4)) {
    a <- matrix(runif(n * n), n, n)
    a <- (a + t(a)) / 2
    diag(a) <- 0
    for (b in list(a^2, matrix(0, n, n))) {
      r <- E$.best_cuts(a, b, mb)
      bf <- brute_cuts(a, b, mb)
      expect_identical(r$cuts, as.integer(bf$cuts))
      expect_identical(r$max_cross, bf$key[1])
      bl <- E$.split_block(seq_len(n), a, b, mb)
      expect_true(all(lengths(bl) <= mb))
      expect_identical(unlist(bl), seq_len(n))
    }
  }
})

test_that("rule of the cut: ties broken by the fewest blocks, the sum of squares, then the balance of the blocks", {
  a <- matrix(0.1, 10, 10)
  diag(a) <- 0
  # all the cuts neglect 0.1; fewest blocks: 2; equal sums (b = 0): the cut closest to the middle
  expect_identical(E$.best_cuts(a, matrix(0, 10, 10), 6)$cuts, 5L)
  # with b = a^2, the cuts after 4 and 6 neglect the fewest pairs (24 against 25): same balance, the first one
  expect_identical(E$.best_cuts(a, a^2, 6)$cuts, 4L)
  # a cut that neglects less is taken even if it needs more blocks
  a[3, 4] <- a[4, 3] <- 0.9
  a[6, 7] <- a[7, 6] <- 0.9
  r <- E$.best_cuts(a, a^2, 6)
  expect_equal(r$max_cross, 0.1)
  expect_false(any(r$cuts %in% c(3L, 6L)))
})

test_that("rounding errors of the scaled precision change neither the blocks nor the warnings", {
  set.seed(7)
  n <- 317
  a <- matrix(0.5, n, n)
  noise <- matrix(runif(n * n, -1e-12, 1e-12), n, n)
  noisy <- a + (noise + t(noise)) / 2
  diag(a) <- diag(noisy) <- 0
  r <- E$.best_cuts(noisy, noisy^2, 200)
  expect_identical(r$cuts, E$.best_cuts(a, a^2, 200)$cuts)
  expect_length(r$cuts, 1)
  # values equal to the threshold up to rounding are not above it
  expect_length(E$.threshold_partition(noisy, 0.5), n)
  # the alert is given from the threshold on (at least warn_neglected or warn_lost), up to rounding
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  d$rule_blocks$G1 <- list(max_neglected = 0.5 - 1e-13, lost_share = 0)
  d$rule_blocks$G2 <- list(max_neglected = 0.5 - 1e-6, lost_share = 0.2 - 1e-13)
  d$rule_blocks$G3 <- list(max_neglected = 0.5 - 1e-6, lost_share = 0.2 - 1e-6)
  tab <- E$.neglected_table(d)
  expect_identical(tab$group, c("G1", "G2"))
  expect_identical(tab$by_neglected, c(TRUE, FALSE))
  expect_identical(tab$by_lost, c(FALSE, TRUE))
})

test_that("rule of the cut: maximum over the studies", {
  # 10 variables; in S1 the weakest link is after variable 6, in S2 after variable 4;
  # after variable 5, both studies have 0.3: the largest neglected value over the studies is smallest there
  m <- 10
  v <- paste0("v", seq_len(m))
  mk <- function(weak) {
    L <- 0.3^abs(outer(seq_len(m), seq_len(m), "-"))
    for (i in seq_len(m - 1)) L[i, i + 1] <- L[i + 1, i] <- if (i == weak) 0.01 else 0.6
    L[5, 6] <- L[6, 5] <- 0.3
    C <- cov2cor(solve(L))
    C <- (C + t(C)) / 2
    dimnames(C) <- list(v, v)
    C
  }
  set.seed(4)
  long <- data.frame(variable = rep(v, 2), group = "A", study = rep(c("S1", "S2"), each = m),
                     beta = rnorm(2 * m, sd = 0.05), se = 0.05)
  cr <- list(S1 = list(A = mk(6)), S2 = list(A = mk(4)))
  d <- mpsg_data(long, n = c(S1 = 1000, S2 = 1000), cor = cr, blocks = "auto", max_group_size = 9, max_block_size = 6)
  expect_identical(d$rule_blocks$A$blocks, list(1:5, 6:10))
  expect_equal(d$rule_blocks$A$max_neglected, 0.3, tolerance = 1e-10)
  # with S1 only, the cut is after variable 6
  d1 <- mpsg_data(long, n = c(S1 = 1000, S2 = 1000), cor = cr["S1"], blocks = "auto", max_group_size = 9,
                  max_block_size = 6)
  expect_identical(d1$rule_blocks$A$blocks, list(1:6, 7:10))
  expect_equal(d1$rule_blocks$A$max_neglected, 0.09, tolerance = 1e-10)
})

test_that("rule of the cut: blocks of LD built through V = D^1/2 LD^-1 D^1/2, cut at their boundaries", {
  ar1 <- function(n, r) r^abs(outer(seq_len(n), seq_len(n), "-"))
  # 400 variables (a multiple of 200); the old rule (K minimal) could only cut after 200
  cases <- list(list(sz = c(80, 60, 90, 70, 100), n_blocks = 3L), list(sz = c(70, 90, 40, 100, 80, 20), n_blocks = 2L))
  for (cs in cases) {
    sz <- cs$sz
    m <- sum(sz)
    L <- 0.05 * ar1(m, 0.98)
    st <- cumsum(c(0, head(sz, -1)))
    for (k in seq_along(sz)) {
      i <- st[k] + seq_len(sz[k])
      L[i, i] <- L[i, i] + 0.95 * ar1(sz[k], 0.95)
    }
    v <- paste0("v", seq_len(m))
    se <- seq(0.02, 0.04, length.out = m)
    V <- cov_from_ld(L, se)
    dimnames(V) <- list(v, v)
    set.seed(5)
    long <- data.frame(variable = rep(v, 2), group = "A", study = rep(c("S1", "S2"), each = m),
                       beta = rnorm(2 * m, sd = 0.03), se = rep(se, 2))
    d <- mpsg_data(long, n = c(S1 = 2000, S2 = 2000), cov = list(S1 = list(A = V), S2 = list(A = V)), blocks = "auto")
    r <- d$rule_blocks$A
    cuts <- vapply(r$blocks[-1], `[`, integer(1), 1) - 1L
    expect_true(all(cuts %in% cumsum(sz)))
    expect_true(all(lengths(r$blocks) <= 200))
    expect_lt(r$max_neglected, 0.05)
    expect_identical(length(r$blocks), cs$n_blocks)   # more blocks than the minimum (2) when needed
  }
})

test_that("uniform LD (E3-bis in small): a threshold of 0.05 cuts nothing; the automatic split warns", {
  m <- 400
  v <- paste0("v", seq_len(m))
  set.seed(6)
  long <- data.frame(variable = rep(v, 2), group = "A", study = rep(c("S1", "S2"), each = m),
                     beta = rnorm(2 * m, sd = 0.03), se = 0.03)
  mk <- function(rho) {
    L <- matrix(rho, m, m)
    diag(L) <- 1
    C <- cov2cor(solve(L))
    C <- (C + t(C)) / 2
    dimnames(C) <- list(v, v)
    list(S1 = list(A = C), S2 = list(A = C))
  }
  d <- mpsg_data(long, n = c(S1 = 2000, S2 = 2000), cor = mk(0.5), block_threshold = 0.05)
  expect_null(d$rule_blocks$A)
  expect_null(d$pairs$A$S1$blocks)
  # LD 0.5, the case of E3-bis: both criteria are reached (0.5 is at least warn_neglected; about half of the
  # correlation is lost)
  expect_warning(d1 <- mpsg_data(long, n = c(S1 = 2000, S2 = 2000), cor = mk(0.5), blocks = "auto"),
                 "in 1 group .*: A \\(neglected 0.5, lost 50.1%\\)")
  expect_identical(lengths(d1$rule_blocks$A$blocks), c(200L, 200L))
  expect_equal(d1$rule_blocks$A$lost_share, 200 * 200 * 2 / (400 * 399), tolerance = 1e-8)
  expect_warning(d2 <- mpsg_data(long, n = c(S1 = 2000, S2 = 2000), cor = mk(0.6), blocks = "auto"),
                 "in 1 group .*: A \\(neglected 0.6, lost 50.1%\\)")
  expect_equal(d2$rule_blocks$A$max_neglected, 0.6, tolerance = 1e-8)
  # LD 0.4: only the share lost is reached
  expect_warning(mpsg_data(long, n = c(S1 = 2000, S2 = 2000), cor = mk(0.4), blocks = "auto"),
                 "in 1 group .*: A \\(lost 50.1%\\)")
  expect_no_warning(mpsg_data(long, n = c(S1 = 2000, S2 = 2000), cor = mk(0.4), blocks = "auto", warn_lost = 0.6))
})

test_that("set_blocks has priority over the rules of mpsg_data(); invalid partitions are refused", {
  d <- mpsg_data(x$long, n = x$n, cor = x$cor, block_threshold = 0.05)
  d1 <- suppressWarnings(set_blocks(d, "G2", blocks = list(1:3, 4:12)))
  expect_identical(d1$pairs$G2$S1$blocks, list(1:3, 4:12))
  expect_identical(d1$user_blocks$G2$rule, "set by the user")
  expect_identical(d1$pairs$G1, d$pairs$G1)
  tb <- as.data.frame(summary(d1))
  expect_identical(unique(tb$cut[tb$group == "G2"]), "set by the user")
  expect_identical(unique(tb$cut[tb$group == "G1"]), "threshold 0.05")
  d0 <- set_blocks(d1, "G2", blocks = NULL)
  expect_identical(d0$pairs, d$pairs)
  expect_null(d0$user_blocks$G2)
  d2 <- suppressWarnings(set_blocks(d, "G2", threshold = 0.7))        # a threshold for one group: above all the values
  expect_identical(d2$user_blocks$G2$rule, "threshold 0.7")
  expect_identical(d2$user_blocks$G2$blocks, as.list(1:12))
  expect_identical(d2$pairs$G2$S1$blocks, as.list(1:12))
  d3 <- set_blocks(d, "G2", threshold = 0.001)      # separates nothing: the group is not cut
  expect_null(d3$pairs$G2$S1$blocks)
  expect_identical(d3$user_blocks$G2$lost_share, 0)
  expect_error(set_blocks(d, "G2", blocks = list(1:6, 6:12)), "partition")
  expect_error(set_blocks(d, "G2", blocks = list(1:6, 8:12)), "partition")
  expect_error(set_blocks(d, "G2", blocks = list(1:6, 7:12), threshold = 0.1), "either")
  expect_error(set_blocks(d, "G2", threshold = 1), "\\[0, 1\\)")
  expect_error(mpsg_data(x$long, n = x$n, cor = x$cor, block_threshold = -0.1), "\\[0, 1\\)")
  expect_error(mpsg_data(x$long, n = x$n, cor = x$cor, blocks = "auto", max_group_size = 100, max_block_size = 200),
               "must not exceed")
})

test_that("artificial blocks within exact blocks: intersections, precision taken within the exact block", {
  y <- sim_blocks(cross = c(0, 0.03))
  d <- suppressWarnings(set_blocks(mpsg_data(y$long, n = y$n, cov = y$cov), "G1", cut_after = 3))
  expect_identical(d$pairs$G1$S1$blocks, list(1:3, 4:6, 7:12))      # S1: exact blocks 1:6 and 7:12
  Q1 <- matrix(0, 12, 12)
  V1 <- unname(y$cov$S1$G1)
  for (e in list(1:6, 7:12)) {
    Qe <- solve(V1[e, e])
    Q1[e, e] <- (Qe + t(Qe)) / 2
  }
  expect_identical(d$pairs$G1$S1$prec_blocks, list(Q1[1:3, 1:3], Q1[4:6, 4:6], Q1[7:12, 7:12]))
  expect_identical(d$pairs$G1$S2$blocks, list(1:3, 4:12))
  expect_length(d$pairs$G1$S2$prec_blocks, 2)
  # groups not cut keep no precision
  expect_null(d$pairs$G2$S1$prec_blocks)
  f1 <- mpsg_fit(d, control = ctrl)
  cz <- y$cov
  cz$S1 <- cov_block_precision(y$cov["S1"], list(1:3, 4:6, 7:12))$S1
  cz$S2 <- cov_block_precision(y$cov["S2"], list(1:3, 4:12))$S2
  cz$S1[-1] <- y$cov$S1[-1]
  cz$S2[-1] <- y$cov$S2[-1]
  # the diagonal of the hand-made covariance is no longer se^2 (warning of mpsg_data())
  f2 <- mpsg_fit(suppressWarnings(mpsg_data(y$long, n = y$n, cov = cz)), control = ctrl)
  expect_identical(f1$diagnostics$best_id, f2$diagnostics$best_id)
  expect_equal(f1$coefficients, f2$coefficients, tolerance = 1e-4)
})

test_that("artificial blocks with matrices in .rds files give the results obtained in memory", {
  dir <- tempfile("mpsg_blocks")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  files <- lapply(names(x$cor), function(s) {
    vapply(names(x$cor[[s]]), function(g) {
      f <- file.path(dir, paste0(s, "_", g, ".rds"))
      saveRDS(x$cor[[s]][[g]], f)
      f
    }, "")
  })
  names(files) <- names(x$cor)
  for (opt in list(list(block_threshold = 0.05), list(blocks = "auto", max_group_size = 10, max_block_size = 5))) {
    dm <- suppressWarnings(do.call(mpsg_data, c(list(x$long, n = x$n, cor = x$cor), opt)))
    df <- suppressWarnings(do.call(mpsg_data, c(list(x$long, n = x$n, cor = files), opt)))
    expect_identical(lapply(df$pairs, lapply, `[[`, "blocks"), lapply(dm$pairs, lapply, `[[`, "blocks"))
    expect_identical(lapply(df$pairs, lapply, `[[`, "prec_blocks"), lapply(dm$pairs, lapply, `[[`, "prec_blocks"))
    expect_identical(df$rule_blocks, dm$rule_blocks)
    E$.io_clear()
    same_fit(mpsg_fit(df, control = ctrl), mpsg_fit(dm, control = ctrl))
  }
})

test_that("the statistics of the ad hoc filter do not depend on the blocks", {
  d0 <- mpsg_data(x$long, n = x$n, cov = x$cov)
  d1 <- mpsg_data(x$long, n = x$n, cov = x$cov, block_threshold = 0.05)
  d2 <- suppressWarnings(mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 4))
  d3 <- suppressWarnings(set_blocks(d0, "G1", cut_after = 3))
  for (d in list(d1, d2, d3)) expect_identical(d$adhoc, d0$adhoc)
})

test_that("share of correlation lost and largest neglected correlation, by hand, on the scaled precision", {
  d <- mpsg_data(x$long, n = x$n, cor = x$cor, block_threshold = 0.05)
  r <- d$rule_blocks$G1
  pc <- function(C) {
    P <- cov2cor(solve(unname(C)))
    diag(P) <- 0
    P
  }
  P1 <- pc(x$cor$S1$G1)
  P2 <- pc(x$cor$S2$G1)
  expect_equal(r$lost_share, (sum(P1[between]^2) + sum(P2[between]^2)) / (sum(P1^2) + sum(P2^2)), tolerance = 1e-10)
  expect_equal(r$max_neglected, 0.03, tolerance = 1e-10)
  expect_equal(r$per_study$lost_share, c(sum(P1[between]^2) / sum(P1^2), sum(P2[between]^2) / sum(P2^2)),
               tolerance = 1e-10)
  expect_equal(r$per_study$max_neglected, c(0.03, 0.01), tolerance = 1e-10)
  tb <- as.data.frame(summary(d))
  expect_equal(tb$max_neglected[tb$group == "G1"], c(0.03, 0.01), tolerance = 1e-10)
  expect_identical(tb$cut_blocks[tb$group == "G1"], c(2L, 2L))
  expect_output(print(d), "Groups cut into artificial blocks \\(threshold 0.05\\): 3")
  expect_output(print(summary(d)), "Largest neglected correlation: 0.03 \\(group G1\\)")
  expect_output(print(group_info(d, "G1")), "Artificial blocks \\(threshold 0.05; common to all the studies\\): 2")
  # a study in mode D is ignored by the threshold and the measures
  d4 <- mpsg_data(x$long, n = x$n, cor = list(S1 = x$cor$S1), block_threshold = 0.05)
  expect_equal(d4$rule_blocks$G1$max_neglected, 0.03, tolerance = 1e-10)
  expect_identical(d4$rule_blocks$G1$per_study$study, "S1")
})

test_that("preset 'paper' with artificial blocks: the covariance [block-diag((V^-1)_bb)]^-1", {
  skip_on_cran()
  pc <- mpsg_control(preset = "paper", alpha = c(0.3, 0.7), nlambda = 6)
  d <- mpsg_data(x$long, n = x$n, cov = x$cov, block_threshold = 0.05)
  f1 <- mpsg_fit(d, control = pc)
  f2 <- mpsg_fit(mpsg_data(x$long, n = x$n, cov = cov_block_precision(x$cov, list(1:6, 7:12))), control = pc)
  expect_equal(f1$MIC, f2$MIC, tolerance = 1e-10)
  expect_equal(f1$coefficients, f2$coefficients, tolerance = 1e-4)
})

test_that("warning on large neglected correlations: not given below warn_neglected", {
  expect_no_warning(d <- mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 6))
  expect_equal(max(E$.cut_summary(d)$max_neglected), 0.03, tolerance = 1e-10)
  expect_false(any(d$warnings$type == "neglected"))
  expect_identical(d$n_warnings, 0L)
  f <- mpsg_fit(d, control = ctrl)
  expect_identical(nrow(f$approximation$above), 0L)
  expect_false(any(grepl("Approximation", capture.output(print(f)))))
  expect_false(any(grepl("Approximation|Artificial blocks", capture.output(print(summary(f))))))
})

test_that("warning on large neglected correlations: given from warn_neglected or warn_lost on, shown everywhere", {
  crit <- paste0("\\(largest neglected correlation at least 0.5 \\(warn_neglected\\) or share of correlation lost at ",
                 "least 0.2 \\(warn_lost\\)\\)")
  expect_warning(d <- mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 4),
                 paste0("neglect strong correlations in 3 groups ", crit, ": G1 \\(neglected 0.6, lost 30.3%\\), ",
                        "G2 \\(neglected 0.6, lost 30.3%\\), G3 \\(neglected 0.6, lost 30.3%\\)\\. Cutting"))
  expect_identical(d$n_warnings, 1L)
  expect_output(print(d), "Warnings: 1 \\(see summary\\(\\)\\)")
  expect_output(print(summary(d)), paste0("neglect strong correlations in 3 groups ", crit))
  expect_output(print(group_info(d, "G2")),
                "neglect a correlation of 0.6 \\(at least 0.5, warn_neglected\\) and lose 30.3% of the correlation \\(at least 0.2, warn_lost\\)")
  f <- mpsg_fit(d, control = ctrl)
  expect_output(print(f), paste0("Approximation: artificial blocks neglect correlations up to 0.6 and up to 30.3% of the ",
                                 "correlation of a group \\(3 groups reach warn_neglected = 0.5 or warn_lost = 0.2; ",
                                 "see summary\\(\\) of the data\\)"))
  out <- capture.output(print(summary(f)))
  expect_true(any(grepl("Approximation: artificial blocks neglect correlations up to 0.6", out)))
  expect_true(any(grepl(paste0("Artificial blocks: 3 groups cut; largest neglected correlation at least 0.5 \\(warn_neglected\\) ",
                               "or share of correlation lost at least 0.2 \\(warn_lost\\) in: G1 \\(neglected 0.6, lost 30.3%\\)"), out)))
  # at most 10 groups named
  tab <- data.frame(group = paste0("G", 1:12), max_neglected = seq(0.9, 0.6, length.out = 12), lost_share = 0.1,
                    by_neglected = TRUE, by_lost = FALSE)
  expect_match(E$.neglected_message(tab, 0.5, 0.2), "G10 \\(neglected 0.655\\), \\.\\.\\. \\(12 in all\\)\\. Cutting")
})

test_that("warning on artificial blocks: each criterion alone, both, none, and equality with the threshold", {
  # x: cut between the two sets (cross 0.03 / 0.01): neglected 0.03, share lost small
  cut6 <- function(...) mpsg_data(x$long, n = x$n, cov = x$cov, block_threshold = 0.05, ...)
  d <- cut6()
  r <- d$rule_blocks$G1
  expect_lt(r$lost_share, 0.2)
  # none
  expect_no_warning(cut6())
  # neglected only (warn_neglected below 0.03; warn_lost at 1)
  expect_warning(cut6(warn_neglected = 0.02, warn_lost = 1), "G1 \\(neglected 0.03\\), G2")
  # lost only
  expect_warning(cut6(warn_lost = r$lost_share / 2), "G1 \\(lost [0-9.]+%\\)")
  # both
  expect_warning(dd <- cut6(warn_neglected = 0.02, warn_lost = r$lost_share / 2), "G1 \\(neglected 0.03, lost [0-9.]+%\\)")
  expect_identical(E$.neglected_table(dd)$by_neglected, rep(TRUE, 3))
  # equality with the threshold triggers the warning (values computed, equal up to rounding)
  expect_warning(cut6(warn_neglected = 0.03, warn_lost = 1), "G1 \\(neglected 0.03\\)")
  expect_warning(cut6(warn_lost = r$lost_share), "G1 \\(lost")
  expect_error(cut6(warn_lost = -0.1), "'warn_lost' must be a number in \\[0, 1\\]")
  expect_error(cut6(warn_lost = c(0.1, 0.2)), "'warn_lost'")
})

test_that("warning on large neglected correlations: the value of warn_neglected", {
  expect_warning(mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 6,
                           warn_neglected = 0.02), "in 3 groups \\(largest neglected correlation at least 0.02")
  expect_no_warning(mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 4,
                              warn_neglected = 0.7, warn_lost = 0.5))
  expect_no_warning(mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 4,
                              warn_neglected = 1, warn_lost = 1))
  expect_error(mpsg_data(x$long, n = x$n, cov = x$cov, warn_neglected = 1.5), "\\[0, 1\\]")
  expect_error(mpsg_data(x$long, n = x$n, cov = x$cov, warn_neglected = NA), "\\[0, 1\\]")
})

test_that("warning on large neglected correlations with set_blocks()", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  expect_no_warning(d1 <- set_blocks(d, "G1", cut_after = 6))
  expect_warning(d2 <- set_blocks(d1, "G2", cut_after = 3), "in 1 group .*: G2 \\(neglected 0.6\\)\\.")
  expect_identical(d2$n_warnings, 1L)
  expect_identical(d2$warnings$group[d2$warnings$type == "neglected"], "G2")
  expect_warning(d3 <- set_blocks(d2, "G3", cut_after = 2), "in 1 group .*: G3 \\(neglected 0.6\\)\\.")
  expect_identical(d3$n_warnings, 1L)
  expect_identical(d3$warnings$group[d3$warnings$type == "neglected"], c("G2", "G3"))
  expect_no_warning(d4 <- set_blocks(d3, "G2", blocks = NULL))
  expect_no_warning(d5 <- set_blocks(d4, "G3", blocks = NULL))
  expect_identical(d5$warnings, d$warnings)
  expect_identical(d5$n_warnings, 0L)
  expect_output(print(d5), "Warnings: 0")
  # the values given to mpsg_data() are used by set_blocks()
  d6 <- mpsg_data(x$long, n = x$n, cov = x$cov, warn_neglected = 0.7, warn_lost = 0.9)
  expect_no_warning(set_blocks(d6, "G2", cut_after = 3))
  d7 <- mpsg_data(x$long, n = x$n, cov = x$cov, warn_neglected = 0.7)
  expect_warning(set_blocks(d7, "G2", blocks = list(seq(1, 11, 2), seq(2, 12, 2))), "G2 \\(lost [0-9.]+%\\)")
})

test_that("without artificial blocks, no line on the approximation and the same results", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  f <- mpsg_fit(d, control = ctrl)
  expect_identical(f$approximation$n_groups_cut, 0L)
  out <- capture.output(print(f))
  expect_false(any(grepl("Approximation", out)))
  f0 <- f
  f0$approximation <- NULL
  expect_identical(capture.output(print(f0)), out)
  expect_identical(capture.output(print(summary(f0))), capture.output(print(summary(f))))
})
