E <- asNamespace("MPSG")

test_that("simulate_mpsg() returns the documented elements, in the format of mpsg_data()", {
  sim <- simulate_mpsg(n_groups = 12, size_median = 8, size_max = 30, n_active = 2, n_active_single = 1, seed = 1)
  expect_named(sim, c("sumstats", "prec", "n", "truth", "settings"))
  expect_named(sim$sumstats, c("variable", "group", "study", "beta", "se", "chr", "pos"))
  expect_identical(sim$n, c(S1 = 10000, S2 = 10000))
  expect_named(sim$prec, c("S1", "S2"))
  groups <- unique(sim$sumstats$group)
  expect_length(groups, 12)
  expect_named(sim$prec$S1, groups)
  for (g in groups) {
    v <- sim$sumstats$variable[sim$sumstats$group == g & sim$sumstats$study == "S1"]
    expect_identical(dimnames(sim$prec$S2[[g]]), list(v, v))
  }
  expect_true(all(sim$sumstats$chr %in% 1:22))
  expect_false(anyDuplicated(paste(sim$sumstats$chr, sim$sumstats$pos)[sim$sumstats$study == "S1"]) > 0)
  expect_named(sim$truth, c("variables", "groups", "active", "single"))
  expect_identical(sim$truth$variables[, c("variable", "group", "study")], sim$sumstats[, c("variable", "group", "study")])
  expect_identical(sim$settings$scenario, "realistic")
  expect_identical(sim$settings$seed, 1)
  expect_identical(sim$settings$n_active, 2L)
  d <- expect_silent(mpsg_data(sim$sumstats, n = sim$n, prec = sim$prec))
  expect_s3_class(d, "mpsg_data")
})

test_that("seed: reproducible, and the state of the random number generator is kept", {
  a <- simulate_mpsg(n_groups = 5, size_median = 5, size_max = 10, n_active = 1, seed = 3)
  b <- simulate_mpsg(n_groups = 5, size_median = 5, size_max = 10, n_active = 1, seed = 3)
  c <- simulate_mpsg(n_groups = 5, size_median = 5, size_max = 10, n_active = 1, seed = 4)
  expect_identical(a, b)
  expect_false(identical(a$sumstats$beta, c$sumstats$beta))
  set.seed(10)
  s0 <- .Random.seed
  simulate_mpsg(n_groups = 5, size_median = 5, size_max = 10, n_active = 1, seed = 3)
  expect_identical(.Random.seed, s0)
  # without seed: the current stream is used (and advanced), as by rnorm()
  set.seed(11)
  a <- simulate_mpsg(n_groups = 5, size_median = 5, size_max = 10, n_active = 1)
  expect_false(identical(.Random.seed, s0))
  set.seed(11)
  b <- simulate_mpsg(n_groups = 5, size_median = 5, size_max = 10, n_active = 1)
  expect_identical(a$sumstats, b$sumstats)
  expect_null(a$settings$seed)
})

test_that("precisions and covariances are consistent, se is the square root of the variances", {
  args <- list(n_groups = 6, size_median = 15, size_max = 40, n = c(A = 3000, B = 5000), n_active = 1)
  p <- do.call(simulate_mpsg, c(args, list(seed = 2)))
  v <- do.call(simulate_mpsg, c(args, list(output = "cov", seed = 2)))
  expect_named(v, c("sumstats", "cov", "n", "truth", "settings"))
  expect_identical(p$sumstats, v$sumstats)
  expect_identical(p$n, c(A = 3000, B = 5000))
  for (s in c("A", "B")) for (g in names(p$prec[[s]])) {
    P <- p$prec[[s]][[g]]
    V <- v$cov[[s]][[g]]
    expect_equal(unname(P %*% V), diag(nrow(P)), tolerance = 1e-8)
    expect_true(isSymmetric(P))
    se <- p$sumstats$se[p$sumstats$study == s & p$sumstats$group == g]
    expect_equal(se, unname(sqrt(diag(V))))
  }
})

test_that("the scaled precision is the LD built for the group", {
  # block sizes fixed (5): blocks of 5 and 7 variables for a group of 12
  sim <- simulate_mpsg(group_sizes = c(12, 3), ld_block_size = c(5, 5), n_active = 0, seed = 1)
  set <- sim$settings
  R <- E$.sim_ld(12, set)
  expect_equal(unname(stats::cov2cor(sim$prec$S1$G1)), R, tolerance = 1e-12)
  expect_equal(unname(stats::cov2cor(sim$prec$S2$G1)), R, tolerance = 1e-12)
  ar <- function(m, r) r^abs(outer(seq_len(m), seq_len(m), "-"))
  R0 <- 0.05 * ar(12, 0.98)
  R0[1:5, 1:5] <- R0[1:5, 1:5] + 0.95 * ar(5, 0.95)
  R0[6:12, 6:12] <- R0[6:12, 6:12] + 0.95 * ar(7, 0.95)
  expect_equal(R, R0)
  # ld_weight = 1: exactly independent blocks (exact blocks of mpsg_data())
  s1 <- simulate_mpsg(group_sizes = 12, ld_block_size = c(5, 5), ld_weight = 1, n_active = 0, seed = 1)
  d <- mpsg_data(s1$sumstats, n = s1$n, prec = s1$prec)
  expect_identical(lengths(d$pairs$G1$S1$exact_blocks), c(5L, 7L))
  # precision = n D^1/2 R D^1/2 / sigma2: diagonal n * 2p(1 - p) / sigma2, p in freq_range
  s2 <- simulate_mpsg(group_sizes = 40, n = 2000, sigma2 = 2, n_active = 0, seed = 5)
  p2 <- diag(s2$prec$S1$G1) * 2 / 2000
  expect_true(all(p2 >= 2 * 0.05 * 0.95 - 1e-12 & p2 <= 0.5 + 1e-12))
  expect_equal(s2$prec$S1$G1, s2$prec$S2$G1)
})

test_that("the truth is consistent: active groups, groups active in one study, effects", {
  sim <- simulate_mpsg(n_groups = 30, size_median = 10, size_max = 50, n_studies = 3, n_active = 4, n_active_single = 2,
                       active_share = 0.2, seed = 7)
  tr <- sim$truth
  expect_length(tr$active, 4)
  expect_length(tr$single, 2)
  expect_identical(sort(tr$groups$group[tr$groups$type == "all"]), sort(tr$active))
  tv <- tr$variables
  for (g in tr$active) {
    x <- tv[tv$group == g, ]
    b <- split(x$beta, x$study)
    expect_identical(b$S1, b$S2)
    expect_identical(b$S1, b$S3)
    m <- sum(x$study == "S1")
    expect_equal(sum(b$S1 != 0), max(1, round(0.2 * m)))
    expect_true(all(abs(b$S1[b$S1 != 0]) == 0.1))
  }
  for (g in tr$single) {
    x <- tv[tv$group == g, ]
    act <- tapply(x$active, x$study, any)
    expect_equal(sum(act), 1)
    expect_identical(names(act)[act], tr$groups$studies[tr$groups$group == g])
  }
  other <- setdiff(tr$groups$group, c(tr$active, tr$single))
  expect_true(all(tv$beta[tv$group %in% other] == 0))
  expect_identical(tr$groups$n_active[match(tr$active, tr$groups$group)],
                   as.integer(tapply(tv$active & tv$study == "S1", tv$group, sum)[tr$active]))
  # effects drawn from a normal distribution
  s2 <- simulate_mpsg(n_groups = 10, size_median = 20, n_active = 2, active_share = 0.5, effect_type = "normal",
                      effect = 0.2, seed = 1)
  b <- s2$truth$variables$beta[s2$truth$variables$active]
  expect_gt(length(unique(abs(b))), 2)
})

test_that("group sizes: log-normal below size_max, or given", {
  sim <- simulate_mpsg(n_groups = 200, size_median = 30, size_sdlog = 1, size_max = 60, n_active = 0, seed = 1)
  sz <- sim$truth$groups$size
  expect_true(all(sz >= 1 & sz <= 60))
  expect_gt(stats::median(sz), 20)
  s2 <- simulate_mpsg(group_sizes = c(3, 1, 7), n_active = 1, seed = 1)
  expect_identical(s2$truth$groups$size, c(3L, 1L, 7L))
  expect_identical(s2$truth$groups$group, c("G1", "G2", "G3"))
})

test_that("scenario paper: design of table 1 of the paper", {
  sim <- simulate_mpsg("paper", seed = 1)
  expect_identical(sim$settings[c("rho", "beta", "snr", "n_groups", "group_size", "n_active")],
                   list(rho = 0.25, beta = 0.1, snr = 0.3, n_groups = 5L, group_size = 50L, n_active = 2L))
  expect_identical(sim$n, c(S1 = 1500, S2 = 1500))
  expect_identical(sim$truth$groups$n_active, c(35L, 35L, 0L, 0L, 0L))
  expect_identical(sim$truth$active, c("G1", "G2"))
  tv <- sim$truth$variables
  b1 <- tv$beta[tv$study == "S1"]
  b2 <- tv$beta[tv$study == "S2"]
  g <- tv$group[tv$study == "S1"]
  expect_identical(b1[g == "G1"], b2[g == "G1"])
  expect_identical(b1[g == "G2"], -b2[g == "G2"])
  expect_identical(b1[g == "G1"], b1[g == "G2"])
  expect_true(all(abs(b1[g == "G1"][1:35]) == 0.1) && all(b1[g == "G1"][36:50] == 0))
  R <- matrix(0.25, 50, 50) + 0.75 * diag(50)
  expect_equal(unname(stats::cov2cor(sim$prec$S1$G3)), R)
  # covariance sigma^2 / n R^-1, sigma^2 = beta' R beta / snr (variables of unit variance)
  sig2 <- 2 * sum(b1[g == "G1"] * (R %*% b1[g == "G1"])) / 0.3
  v <- simulate_mpsg("paper", output = "cov", seed = 1)
  expect_equal(unname(v$cov$S2$G1), sig2 / 1500 * solve(R))
  expect_identical(simulate_mpsg("paper", beta = 0.15, seed = 1)$settings$snr, 0.6)
  expect_error(simulate_mpsg("paper", beta = 0.2), "Give 'snr'")
  expect_identical(simulate_mpsg("paper", beta = 0.2, snr = 1, n = 2000, seed = 1)$n, c(S1 = 2000, S2 = 2000))
  expect_error(simulate_mpsg("paper", n_groups = 10, group_sizes = 3), "Unknown argument.*group_sizes")
})

test_that("input errors", {
  expect_error(simulate_mpsg(5), "character")
  expect_error(simulate_mpsg("realistic", 5), "must be named")
  expect_error(simulate_mpsg(n_grups = 5), "Unknown argument.*n_grups")
  expect_error(simulate_mpsg(n_groups = 0), "n_groups")
  expect_error(simulate_mpsg(n = c(100, 200), n_studies = 3), "one value per study")
  expect_error(simulate_mpsg(n_groups = 3, n_active = 2, n_active_single = 2), "must not exceed")
  expect_error(simulate_mpsg(n = 100, n_studies = 1, n_active_single = 1), "at least two studies")
  expect_error(simulate_mpsg(ld_rho_within = 1), "ld_rho_within")
  expect_error(simulate_mpsg(freq_range = c(0.2, 0.1)), "freq_range")
  expect_error(simulate_mpsg(output_dir = "a directory that does not exist"), "existing directory")
  expect_error(simulate_mpsg(seed = "a"), "'seed'")
})

test_that("output_dir: files read on demand by mpsg_data(), same result as in memory", {
  dir <- tempfile("sim")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  m <- simulate_mpsg(n_groups = 4, size_median = 10, size_max = 20, n_active = 1, seed = 9)
  f <- simulate_mpsg(n_groups = 4, size_median = 10, size_max = 20, n_active = 1, seed = 9, output_dir = dir)
  expect_identical(f$prec$S1$G1, file.path(dir, "S1_G1.rds"))
  expect_true(all(file.exists(unlist(f$prec))))
  expect_identical(readRDS(f$prec$S2$G3), m$prec$S2$G3)
  dm <- mpsg_data(m$sumstats, n = m$n, prec = m$prec)
  df <- mpsg_data(f$sumstats, n = f$n, prec = f$prec)
  expect_identical(df$adhoc, dm$adhoc)
  expect_identical(df$storage, "files")
})

test_that("simulate_mpsg() -> mpsg_data() -> mpsg_fit() on a small case", {
  sim <- simulate_mpsg(n_groups = 8, size_median = 6, size_max = 15, n_active = 2, active_share = 0.5,
                       effect = 0.3, seed = 2)
  d <- mpsg_data(sim$sumstats, n = sim$n, prec = sim$prec)
  f <- mpsg_fit(d, weights = "standard")
  expect_s3_class(f, "mpsg_fit")
  expect_true(all(sim$truth$active %in% selected_groups(f)))
})
