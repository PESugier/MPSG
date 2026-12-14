# Tests of the artificial blocks: threshold on the correlations, automatic split of large groups, set_blocks().

E <- asNamespace("MPSG")

# G groups of 12 variables, 2 studies; within each group, two sets of 6 variables (correlations
# rho^|i - j| within a set) with the correlation `cross` (one value per study) between the two sets.
sim_blocks <- function(G = 3, cross = c(0.03, 0.01), rho = 0.6, seed = 2) {
  set.seed(seed)
  m <- 12
  studies <- c("S1", "S2")
  half <- rep(1:2, each = 6)
  long <- list()
  cor <- list(S1 = list(), S2 = list())
  cov <- list(S1 = list(), S2 = list())
  for (g in seq_len(G)) {
    gn <- paste0("G", g)
    v <- paste0(gn, "_v", seq_len(m))
    for (s in 1:2) {
      R <- rho^abs(outer(seq_len(m), seq_len(m), "-"))
      R[outer(half, half, "!=")] <- cross[s]
      dimnames(R) <- list(v, v)
      se <- runif(m, 0.04, 0.06)
      b <- drop(crossprod(chol(R), rnorm(m))) * se + if (g == 1) 0.2 else 0
      long[[length(long) + 1]] <- data.frame(variable = v, group = gn, study = studies[s], beta = b, se = se)
      cor[[s]][[gn]] <- R
      cov[[s]][[gn]] <- R * outer(se, se)
    }
  }
  list(long = do.call(rbind, long), cor = cor, cov = cov, n = c(S1 = 2000, S2 = 2500))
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

test_that("block-diagonal data: exact blocks, threshold and automatic split give the same blocks and results", {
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

test_that("a fit with artificial blocks is the fit on covariances set to zero by hand between the blocks", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov, block_threshold = 0.05)
  expect_identical(d$pairs$G1$S1$blocks, list(1:6, 7:12))
  cz <- lapply(x$cov, function(s) lapply(s, function(V) {
    V[between] <- 0
    V
  }))
  dz <- mpsg_data(x$long, n = x$n, cov = cz)
  same_fit(mpsg_fit(d, control = ctrl), mpsg_fit(dz, control = ctrl))
  same_fit(mpsg_fit(d, weights = "standard", control = ctrl), mpsg_fit(dz, weights = "standard", control = ctrl))
  # also with correlations given (instead of covariances)
  dc <- mpsg_data(x$long, n = x$n, cor = x$cor, block_threshold = 0.05)
  rz <- lapply(x$cor, function(s) lapply(s, function(R) {
    R[between] <- 0
    R
  }))
  same_fit(mpsg_fit(dc, control = ctrl), mpsg_fit(mpsg_data(x$long, n = x$n, cor = rz), control = ctrl))
})

test_that("rule of the cut: minimal number of blocks, never a block larger than max_block_size, recursion", {
  set.seed(3)
  for (n in c(7, 23, 41)) {
    a <- matrix(runif(n * n), n, n)
    a <- (a + t(a)) / 2
    diag(a) <- 0
    bl <- E$.split_block(seq_len(n), a, a^2, 5)
    expect_identical(length(bl), as.integer(ceiling(n / 5)))
    expect_true(all(lengths(bl) <= 5))
    expect_identical(unlist(bl), seq_len(n))
  }
  # 300 variables, blocks of at most 200: only cuts between the 100th and the 200th variable
  a <- matrix(0.1, 300, 300)
  diag(a) <- 0
  a[150, 151] <- a[151, 150] <- 0.9
  ch <- E$.choose_cut(a, a^2, 200)
  expect_true(ch$cut >= 100 && ch$cut <= 200)
  expect_false(ch$cut == 150)
})

test_that("rule of the cut: smallest largest neglected correlation, ties broken by the sum of squares", {
  # 10 variables, blocks of at most 6: admissible cuts after the 4th, 5th or 6th variable
  a <- matrix(0.1, 10, 10)
  diag(a) <- 0
  a[2, 9] <- a[9, 2] <- 0.3                      # crosses every admissible cut
  a[5, 6] <- a[6, 5] <- 0.5                      # crosses the cut after 5 only
  expect_identical(E$.choose_cut(a, a^2, 6)$cut, 4L)  # 4 and 6 tie (0.3), same sums: closest to the middle, then first
  a[4, 5] <- a[5, 4] <- 0.05                     # smaller sum of squares across the cut after 4
  a[6, 7] <- a[7, 6] <- 0.2                      # larger sum of squares across the cut after 6
  ch <- E$.choose_cut(a, a^2, 6)
  expect_identical(ch$cut, 4L)
  expect_equal(ch$max_cross, 0.3)
  a[4, 5] <- a[5, 4] <- 0.25
  expect_identical(E$.choose_cut(a, a^2, 6)$cut, 6L)
  a[1, 5] <- a[5, 1] <- 0.4                      # the cut after 4 now neglects 0.4
  a[6, 7] <- a[7, 6] <- 0.35                     # and the cut after 6 neglects 0.35
  expect_identical(E$.choose_cut(a, a^2, 6)$cut, 6L)
})

test_that("rule of the cut: maximum over the studies", {
  # 10 variables; in S1 the weakest link is after variable 6, in S2 after variable 4;
  # after variable 5, both studies have 0.3: the largest neglected correlation over the studies is smallest there
  m <- 10
  v <- paste0("v", seq_len(m))
  mk <- function(weak) {
    R <- 0.3^abs(outer(seq_len(m), seq_len(m), "-"))
    for (i in seq_len(m - 1)) R[i, i + 1] <- R[i + 1, i] <- if (i == weak) 0.01 else 0.6
    R[5, 6] <- R[6, 5] <- 0.3
    dimnames(R) <- list(v, v)
    R
  }
  set.seed(4)
  long <- data.frame(variable = rep(v, 2), group = "A", study = rep(c("S1", "S2"), each = m),
                     beta = rnorm(2 * m, sd = 0.05), se = 0.05)
  cr <- list(S1 = list(A = mk(6)), S2 = list(A = mk(4)))
  d <- mpsg_data(long, n = c(S1 = 1000, S2 = 1000), cor = cr, blocks = "auto", max_group_size = 9, max_block_size = 6)
  expect_identical(d$rule_blocks$A$blocks, list(1:5, 6:10))
  expect_equal(d$rule_blocks$A$max_neglected, 0.3, tolerance = 1e-12)
  # with S1 only, the cut is after variable 6
  d1 <- mpsg_data(long, n = c(S1 = 1000, S2 = 1000), cor = cr["S1"], blocks = "auto", max_group_size = 9,
                  max_block_size = 6)
  expect_identical(d1$rule_blocks$A$blocks, list(1:6, 7:10))
  expect_equal(d1$rule_blocks$A$max_neglected, 0.09, tolerance = 1e-12)
})

test_that("rule of the cut: the old criterion (sum of squares) would cut near an edge, the new one at the break", {
  # 300 variables, two sets of 150 (correlations 0.5^|i-j| within), 0.05 between the sets
  n <- 300
  half <- rep(1:2, each = 150)
  R <- 0.5^abs(outer(seq_len(n), seq_len(n), "-"))
  R[outer(half, half, "!=")] <- 0.05
  diag(R) <- 0
  a <- abs(R)
  b <- R^2
  ch <- E$.choose_cut(a, b, 200)
  expect_identical(ch$cut, 150L)
  expect_equal(ch$max_cross, 0.05)
  cross_sum <- function(k) sum(b[seq_len(k), (k + 1):n])
  sums <- vapply(100:200, cross_sum, 0)
  expect_identical((100:200)[which.min(sums)], 100L)  # the old criterion: at the edge of the admissible cuts
  expect_true(max(a[1:100, 101:n]) >= 0.5)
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
  d2 <- suppressWarnings(set_blocks(d, "G2", threshold = 0.7))        # a threshold for one group: above all the correlations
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

test_that("share of correlation lost and largest neglected correlation, by hand", {
  d <- mpsg_data(x$long, n = x$n, cor = x$cor, block_threshold = 0.05)
  r <- d$rule_blocks$G1
  R1 <- x$cor$S1$G1
  R2 <- x$cor$S2$G1
  diag(R1) <- diag(R2) <- 0
  expect_equal(r$lost_share, (sum(R1[between]^2) + sum(R2[between]^2)) / (sum(R1^2) + sum(R2^2)), tolerance = 1e-12)
  expect_equal(r$max_neglected, 0.03, tolerance = 1e-12)
  expect_equal(r$per_study$lost_share, c(sum(R1[between]^2) / sum(R1^2), sum(R2[between]^2) / sum(R2^2)),
               tolerance = 1e-12)
  expect_equal(r$per_study$max_neglected, c(0.03, 0.01), tolerance = 1e-12)
  tb <- as.data.frame(summary(d))
  expect_equal(tb$max_neglected[tb$group == "G1"], c(0.03, 0.01), tolerance = 1e-12)
  expect_identical(tb$cut_blocks[tb$group == "G1"], c(2L, 2L))
  expect_output(print(d), "Groups cut into artificial blocks \\(threshold 0.05\\): 3")
  expect_output(print(summary(d)), "Largest neglected correlation: 0.03 \\(group G1\\)")
  expect_output(print(group_info(d, "G1")), "Artificial blocks \\(threshold 0.05; common to all the studies\\): 2")
  # a study in mode D is ignored by the threshold and the measures
  d4 <- mpsg_data(x$long, n = x$n, cor = list(S1 = x$cor$S1), block_threshold = 0.05)
  expect_equal(d4$rule_blocks$G1$max_neglected, 0.03, tolerance = 1e-12)
  expect_identical(d4$rule_blocks$G1$per_study$study, "S1")
})

test_that("preset 'paper' with artificial blocks: full matrices with zeros between the blocks", {
  skip_on_cran()
  pc <- mpsg_control(preset = "paper", alpha = c(0.3, 0.7), nlambda = 6)
  d <- mpsg_data(x$long, n = x$n, cov = x$cov, block_threshold = 0.05)
  cz <- lapply(x$cov, function(s) lapply(s, function(V) {
    V[between] <- 0
    V
  }))
  f1 <- mpsg_fit(d, control = pc)
  f2 <- mpsg_fit(mpsg_data(x$long, n = x$n, cov = cz), control = pc)
  expect_identical(f1$MIC, f2$MIC)
  expect_identical(f1$coefficients, f2$coefficients)
})

test_that("warning on large neglected correlations: not given below warn_neglected", {
  expect_no_warning(d <- mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 6))
  expect_equal(max(E$.cut_summary(d)$max_neglected), 0.03, tolerance = 1e-12)
  expect_false(any(d$warnings$type == "neglected"))
  expect_identical(d$n_warnings, 0L)
  f <- mpsg_fit(d, control = ctrl)
  expect_identical(nrow(f$approximation$above), 0L)
  expect_false(any(grepl("Approximation", capture.output(print(f)))))
  expect_false(any(grepl("Approximation|Artificial blocks", capture.output(print(summary(f))))))
})

test_that("warning on large neglected correlations: given above warn_neglected, shown everywhere", {
  expect_warning(d <- mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 4),
                 "neglect correlations above 0.5 \\(warn_neglected\\) in 3 groups: G1 \\(0.6\\), G2 \\(0.6\\), G3 \\(0.6\\)\\. Cutting")
  expect_identical(d$n_warnings, 1L)
  expect_output(print(d), "Warnings: 1 \\(see summary\\(\\)\\)")
  expect_output(print(summary(d)), "neglect correlations above 0.5 \\(warn_neglected\\) in 3 groups")
  expect_output(print(group_info(d, "G2")), "neglect a correlation of 0.6, above 0.5")
  f <- mpsg_fit(d, control = ctrl)
  expect_output(print(f), paste0("Approximation: artificial blocks neglect correlations up to 0.6 \\(3 groups above 0.5; ",
                                 "see summary\\(\\) of the data\\)"))
  out <- capture.output(print(summary(f)))
  expect_true(any(grepl("Approximation: artificial blocks neglect correlations up to 0.6", out)))
  expect_true(any(grepl("Artificial blocks: 3 groups cut; largest neglected correlation above 0.5", out)))
  # at most 10 groups named
  tab <- data.frame(group = paste0("G", 1:12), max_neglected = seq(0.9, 0.6, length.out = 12))
  expect_match(E$.neglected_message(tab, 0.5), "G10 \\(0.655\\), \\.\\.\\. \\(12 in all\\)\\. Cutting")
})

test_that("warning on large neglected correlations: the value of warn_neglected", {
  expect_warning(mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 6,
                           warn_neglected = 0.02), "above 0.02 \\(warn_neglected\\) in 3 groups")
  expect_no_warning(mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 4,
                              warn_neglected = 0.7))
  expect_no_warning(mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 4,
                              warn_neglected = 1))
  expect_error(mpsg_data(x$long, n = x$n, cov = x$cov, warn_neglected = 1.5), "\\[0, 1\\]")
  expect_error(mpsg_data(x$long, n = x$n, cov = x$cov, warn_neglected = NA), "\\[0, 1\\]")
})

test_that("warning on large neglected correlations with set_blocks()", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  expect_no_warning(d1 <- set_blocks(d, "G1", cut_after = 6))
  expect_warning(d2 <- set_blocks(d1, "G2", cut_after = 3), "in 1 group: G2 \\(0.6\\)\\.")
  expect_identical(d2$n_warnings, 1L)
  expect_identical(d2$warnings$group[d2$warnings$type == "neglected"], "G2")
  expect_warning(d3 <- set_blocks(d2, "G3", cut_after = 2), "in 1 group: G3 \\(0.6\\)\\.")
  expect_identical(d3$n_warnings, 1L)
  expect_identical(d3$warnings$group[d3$warnings$type == "neglected"], c("G2", "G3"))
  expect_no_warning(d4 <- set_blocks(d3, "G2", blocks = NULL))
  expect_no_warning(d5 <- set_blocks(d4, "G3", blocks = NULL))
  expect_identical(d5$warnings, d$warnings)
  expect_identical(d5$n_warnings, 0L)
  expect_output(print(d5), "Warnings: 0")
  # the value given to mpsg_data() is used by set_blocks()
  d6 <- mpsg_data(x$long, n = x$n, cov = x$cov, warn_neglected = 0.7)
  expect_no_warning(set_blocks(d6, "G2", cut_after = 3))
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
