# Tests of the input `prec` (precisions V^-1 given instead of covariances) and of the precision of the blocks kept
# in the object for the groups cut into artificial blocks.

E <- asNamespace("MPSG")

# G groups of 12 variables, 2 studies, correlated joint estimates: V = D^1/2 L^-1 D^1/2, L_ij = rho^|i - j| within
# two sets of 6 variables, `cross` between them
sim_prec <- function(G = 3, cross = c(0.03, 0.01), rho = 0.6, seed = 2) {
  set.seed(seed)
  m <- 12
  half <- rep(1:2, each = 6)
  long <- list()
  cov <- list(S1 = list(), S2 = list())
  for (g in seq_len(G)) {
    gn <- paste0("G", g)
    v <- paste0(gn, "_v", seq_len(m))
    for (s in 1:2) {
      L <- rho^abs(outer(seq_len(m), seq_len(m), "-"))
      L[outer(half, half, "!=")] <- cross[s]
      se <- runif(m, 0.04, 0.06)
      V <- solve(L)
      V <- (V + t(V)) / 2
      V <- V * outer(se, se) / sqrt(outer(diag(V), diag(V)))
      b <- drop(crossprod(chol(V), rnorm(m))) + if (g == 1) 0.2 else 0
      dimnames(V) <- list(v, v)
      long[[length(long) + 1]] <- data.frame(variable = v, group = gn, study = c("S1", "S2")[s], beta = b, se = se)
      cov[[s]][[gn]] <- V
    }
  }
  list(long = do.call(rbind, long), cov = cov, n = c(S1 = 2000, S2 = 2500))
}
inv_all <- function(cov) lapply(cov, lapply, function(V) {
  Q <- solve(V)
  dimnames(Q) <- dimnames(V)
  Q
})
x <- sim_prec()
pr <- inv_all(x$cov)
ctrl <- mpsg_control(alpha = c(0.3, 0.7), nlambda = 8)

# Same model as with cov, up to rounding: the precision given is solve(V), the one the engine computes from V;
# only the statistics of the ad hoc filter (beta' V^-1 beta computed with solve(V, beta) or with the precision)
# and the inverse used to choose the blocks may differ by rounding errors. The ADMM then gives the same point and
# the same selection; MIC and coefficients agree well within the tolerance of the ADMM (1e-4).
close_fit <- function(f1, f2) {
  expect_identical(f1$diagnostics$best_id, f2$diagnostics$best_id)
  expect_identical(f1$selected, f2$selected)
  expect_equal(f1$MIC, f2$MIC, tolerance = 1e-10)
  expect_equal(f1$coefficients, f2$coefficients, tolerance = 1e-8)
}

test_that("prec = solve(cov) gives the same data object up to rounding (ad hoc filter, blocks, measures)", {
  for (opt in list(list(), list(block_threshold = 0.05), list(blocks = "auto", max_group_size = 10, max_block_size = 6))) {
    d1 <- do.call(mpsg_data, c(list(x$long, n = x$n, cov = x$cov), opt))
    d2 <- do.call(mpsg_data, c(list(x$long, n = x$n, prec = pr), opt))
    expect_identical(d2$correlations, "prec")
    expect_equal(d1$adhoc, d2$adhoc, tolerance = 1e-10)
    expect_identical(lapply(d1$pairs, lapply, `[[`, "blocks"), lapply(d2$pairs, lapply, `[[`, "blocks"))
    expect_equal(d1$rule_blocks, d2$rule_blocks, tolerance = 1e-10)
    expect_equal(E$.pair_pcor(d1$pairs$G1$S1), E$.pair_pcor(d2$pairs$G1$S1), tolerance = 1e-10)
    # with prec, no precision is kept in the object: it is read from the matrix given
    expect_null(d2$pairs$G1$S1$prec_blocks)
  }
  expect_output(print(d2), "Correlations between the estimates: precisions, memory")
})

test_that("prec = solve(cov) gives the same point, selection, MIC and coefficients (two weights, with and without blocks)", {
  for (opt in list(list(), list(block_threshold = 0.05), list(blocks = "auto", max_group_size = 10, max_block_size = 6))) {
    d1 <- do.call(mpsg_data, c(list(x$long, n = x$n, cov = x$cov), opt))
    d2 <- do.call(mpsg_data, c(list(x$long, n = x$n, prec = pr), opt))
    for (w in c("adaptive", "standard")) {
      close_fit(mpsg_fit(d1, weights = w, control = ctrl), mpsg_fit(d2, weights = w, control = ctrl))
    }
  }
})

test_that("with prec, the engine reads the diagonal blocks of the precision, without inversion", {
  d <- mpsg_data(x$long, n = x$n, prec = pr, block_threshold = 0.05)
  inp <- E$.engine_input(d)
  expect_s3_class(inp$sumstat[[1]]$covar[[1]], "mpsg_lazy_prec")
  ed <- E$.v2_data(inp$sumstat, unname(d$n), blocks = inp$blocks, prec_blocks = inp$prec_blocks)
  pg <- E$.v2_prep_group(ed$groups[[1]], ed$n_s, adaptive = FALSE, alphas = 0.5)
  Q <- unname(pr$S1$G1)
  Q <- (Q + t(Q)) / 2
  for (k in 1:2) {
    bl <- pg$st[[1]]$blocks[[k]]
    expect_equal(bl$Q %*% diag(bl$d) %*% t(bl$Q), Q[bl$idx, bl$idx], tolerance = 1e-12)
  }
})

test_that("exact blocks with prec: the zeros of the precision", {
  y <- sim_prec(cross = c(0, 0.03))
  py <- inv_all(y$cov)
  py$S1$G1[1:6, 7:12] <- py$S1$G1[7:12, 1:6] <- 0    # exact zeros (solve() leaves rounding errors)
  d <- mpsg_data(y$long, n = y$n, prec = py)
  expect_identical(d$pairs$G1$S1$exact_blocks, list(1:6, 7:12))
  expect_null(d$pairs$G1$S2$exact_blocks)
})

test_that("prec in .rds files gives the results obtained in memory", {
  dir <- tempfile("mpsg_prec")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  files <- lapply(names(pr), function(s) {
    vapply(names(pr[[s]]), function(g) {
      f <- file.path(dir, paste0(s, "_", g, ".rds"))
      saveRDS(pr[[s]][[g]], f)
      f
    }, "")
  })
  names(files) <- names(pr)
  for (opt in list(list(), list(blocks = "auto", max_group_size = 10, max_block_size = 5))) {
    dm <- suppressWarnings(do.call(mpsg_data, c(list(x$long, n = x$n, prec = pr), opt)))
    df <- suppressWarnings(do.call(mpsg_data, c(list(x$long, n = x$n, prec = files), opt)))
    expect_identical(df$storage, "files")
    expect_identical(df$adhoc, dm$adhoc)
    expect_identical(df$rule_blocks, dm$rule_blocks)
    E$.io_clear()
    fm <- mpsg_fit(dm, control = ctrl)
    ff <- mpsg_fit(df, control = ctrl)
    expect_identical(ff$MIC, fm$MIC)
    expect_identical(ff$coefficients, fm$coefficients)
  }
})

test_that("prec: errors and warnings on the input", {
  expect_error(mpsg_data(x$long, n = x$n, cov = x$cov, prec = pr), "only one of 'cov'.*'cor'.*'prec'")
  expect_error(mpsg_data(x$long, n = x$n, cor = x$cov, prec = pr), "only one of")
  # not positive definite: error, no regularization
  bad <- pr
  bad$S2$G2 <- -bad$S2$G2
  expect_error(mpsg_data(x$long, n = x$n, prec = bad), "precision matrix of group G2, study S2 is not positive definite")
  bad <- pr
  ev <- eigen(bad$S1$G3, symmetric = TRUE)
  ev$values[12] <- -1
  bad$S1$G3 <- ev$vectors %*% diag(ev$values) %*% t(ev$vectors)
  dimnames(bad$S1$G3) <- dimnames(pr$S1$G3)
  expect_error(mpsg_data(x$long, n = x$n, prec = bad), "G3, study S1 is not positive definite")
  # not symmetric: used symmetrized, with a warning
  asy <- pr
  asy$S1$G1[1, 2] <- asy$S1$G1[1, 2] * 1.001
  expect_warning(d <- mpsg_data(x$long, n = x$n, prec = asy), "Precision matrices not symmetric")
  expect_true(grepl("asymmetric_prec", as.data.frame(summary(d))$warnings[1]))
  # names
  nn <- pr
  dimnames(nn$S1$G1) <- NULL
  expect_error(mpsg_data(x$long, n = x$n, prec = nn), "precision matrix of group G1, study S1 must be square")
  # se^2 compared with the diagonal of the inverse of the precision
  sc <- pr
  sc$S2$G2 <- sc$S2$G2 / 1.1
  expect_warning(d <- mpsg_data(x$long, n = x$n, prec = sc), "diagonal of the inverse of the precision")
  expect_identical(study_info(d, "S2")$se_cov, "G2")
  expect_no_warning(mpsg_data(x$long, n = x$n, prec = pr))
  # missing precision for a group: mode D
  mi <- pr
  mi$S2$G3 <- NULL
  d <- mpsg_data(x$long, n = x$n, prec = mi)
  expect_identical(d$pairs$G3$S2$mode, "D")
  expect_identical(d$pairs$G3$S1$mode, "ND")
})

test_that("prec: se^2 is not compared above 1,000 variables in a group", {
  skip_on_cran()
  m <- 1001
  v <- paste0("v", seq_len(m))
  Q <- diag(m) * 100
  dimnames(Q) <- list(v, v)
  long <- data.frame(variable = rep(v, 2), group = "A", study = rep(c("S1", "S2"), each = m), beta = 0.01, se = 1)
  expect_no_warning(mpsg_data(long, n = c(S1 = 1000, S2 = 1000), prec = list(S1 = list(A = Q), S2 = list(A = Q))))
  Q2 <- Q[-1, -1]
  long2 <- long[long$variable != "v1", ]
  expect_warning(mpsg_data(long2, n = c(S1 = 1000, S2 = 1000), prec = list(S1 = list(A = Q2), S2 = list(A = Q2))),
                 "diagonal of the inverse of the precision")
})

test_that("preset 'paper' with prec: converted to covariances, same results as with cov", {
  skip_on_cran()
  pc <- mpsg_control(preset = "paper", alpha = c(0.3, 0.7), nlambda = 6)
  for (opt in list(list(), list(block_threshold = 0.05))) {
    f1 <- mpsg_fit(do.call(mpsg_data, c(list(x$long, n = x$n, cov = x$cov), opt)), control = pc)
    f2 <- mpsg_fit(do.call(mpsg_data, c(list(x$long, n = x$n, prec = pr), opt)), control = pc)
    expect_equal(f1$MIC, f2$MIC, tolerance = 1e-10)
    expect_equal(f1$coefficients, f2$coefficients, tolerance = 1e-6)
  }
})

test_that("precision of the blocks kept in the object: groups cut only, updated by set_blocks(), also with files", {
  d0 <- mpsg_data(x$long, n = x$n, cov = x$cov)
  expect_true(all(vapply(unlist(d0$pairs, recursive = FALSE), function(p) is.null(p$prec_blocks), TRUE)))
  d1 <- suppressWarnings(set_blocks(d0, "G2", cut_after = 3))
  Q <- solve(unname(x$cov$S2$G2))
  Q <- (Q + t(Q)) / 2
  expect_identical(d1$pairs$G2$S2$prec_blocks, list(Q[1:3, 1:3], Q[4:12, 4:12]))
  expect_null(d1$pairs$G1$S1$prec_blocks)
  d2 <- suppressWarnings(set_blocks(d1, "G2", cut_after = c(3, 8)))
  expect_identical(d2$pairs$G2$S2$prec_blocks, list(Q[1:3, 1:3], Q[4:8, 4:8], Q[9:12, 9:12]))
  d3 <- set_blocks(d2, "G2", blocks = NULL)
  expect_identical(d3$pairs, d0$pairs)
  # covariances in files: the precision of the blocks is in the object, the covariance is not read by the fit
  dir <- tempfile("mpsg_pb")
  dir.create(dir)
  on.exit(unlink(dir, recursive = TRUE))
  files <- lapply(names(x$cov), function(s) vapply(names(x$cov[[s]]), function(g) {
    f <- file.path(dir, paste0(s, "_", g, ".rds"))
    saveRDS(x$cov[[s]][[g]], f)
    f
  }, ""))
  names(files) <- names(x$cov)
  df <- suppressWarnings(mpsg_data(x$long, n = x$n, cov = files, blocks = "auto", max_group_size = 10, max_block_size = 6))
  dm <- suppressWarnings(mpsg_data(x$long, n = x$n, cov = x$cov, blocks = "auto", max_group_size = 10, max_block_size = 6))
  expect_identical(df$pairs$G1$S1$prec_blocks, dm$pairs$G1$S1$prec_blocks)
  expect_length(df$pairs$G1$S1$prec_blocks, 2)
  E$.io_clear()
  for (s in names(files)) for (g in names(files[[s]])) file.remove(files[[s]][[g]])
  ff <- mpsg_fit(df, control = ctrl)                 # all groups are cut: no file is read
  fm <- mpsg_fit(dm, control = ctrl)
  expect_identical(ff$MIC, fm$MIC)
  expect_identical(ff$coefficients, fm$coefficients)
})
