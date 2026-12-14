# Tests of the group-wise engine (v2).
#
# Fixture v2_small.rds: small simulated data (5 groups of 20 variables, 2 studies) and
# the results of an independent implementation of the same procedure on the same data
# and grids; a data set where the safeguard against empty models changes the retained
# model; a coarse grid where the extension below the smallest lambda is triggered.

E <- asNamespace("MPSG")
fx <- readRDS(test_path("fixtures", "v2_small.rds"))

fit_v2 <- function(sumstat, n_s, weights, grid, ...) {
  E$.v2_fit(E$.v2_data(sumstat, n_s), weights, lambda_grid = grid, ...)
}

# block-diagonal version of a matrix
block_diag <- function(V, blocks) {
  out <- matrix(0, nrow(V), ncol(V))
  for (b in blocks) out[b, b] <- V[b, b]
  out
}

# TRUE if x contains (recursively) a matrix of dimension m x m
has_square <- function(x, m) {
  if (is.matrix(x) && all(dim(x) == m)) return(TRUE)
  if (is.array(x) && length(dim(x)) == 3 && all(dim(x)[1:2] == m)) return(TRUE)
  if (is.list(x)) return(any(vapply(x, has_square, logical(1), m = m)))
  FALSE
}

test_that("the engine reproduces an independent implementation of the procedure", {
  for (w in c("standard", "adaptive")) {
    ex <- fx$main[[w]]
    f <- fit_v2(fx$main$sumstat, fx$main$n_s, w, ex$grid)
    expect_identical(f$best_index, ex$expected$best_index, label = w)
    expect_identical(as.integer(f$selected_variables$index), ex$expected$variables, label = w)
    expect_equal(f$MIC, ex$expected$MIC, tolerance = 1e-10, label = w)
    expect_identical(f$diagnostics$n_empty_guard, ex$expected$n_empty_guard, label = w)
  }
})

test_that("at the precision of reference, the engine retains the model of the current engine", {
  # sub-grid of the grid of the fixture: alpha 0.3 and 0.7, 3 values of lambda around the best model of
  # alpha 0.3; the whole grid of these two values is compared in dev/verification/engine_v2_precision.R
  skip_on_cran()
  w <- "adaptive"
  grid <- fx$main[[w]]$grid
  grid <- grid[round(grid$alpha, 10) %in% c(0.3, 0.7), ]
  grid <- do.call(rbind, lapply(split(grid, round(grid$alpha, 10)), function(g) g[order(-g$lambda), ][16:18, ]))
  ref <- E$.mpsg_engine(fx$main$sumstat |> lapply(function(g) list(beta = g$beta, cov_inv = E$f_cpp_inv_var(g$covar))),
                        fx$main$n_s, weights = w, lambda_grid = grid,
                        control = E$.engine_control(strategy = "single", warm_start = TRUE, tol_abs = 1e-7,
                                                 tol_rel = 1e-6, max_iter = 1e5))
  f <- fit_v2(fx$main$sumstat, fx$main$n_s, w, grid,
              control = E$.v2_control(explore = c(1e-7, 1e-6), refine = c(1e-7, 1e-6), max_iter = 1e5, rule = "all"))
  expect_identical(f$best_index, ref$best_index)
  expect_equal(f$MIC, as.numeric(ref$MIC), tolerance = 1e-6)
  ref_vars <- which(unlist(lapply(ref$beta, function(x) rowSums(x^2) > 0)))
  expect_identical(as.integer(f$selected_variables$index), as.integer(ref_vars))
  expect_equal(unname(unlist(f$beta)), unname(unlist(ref$beta)), tolerance = 1e-4)
})

test_that("diagonal inputs are kept as vectors and give the result of full diagonal matrices", {
  ss <- fx$main$sumstat
  m <- nrow(ss[[1]]$beta)
  vec <- lapply(ss, function(g) list(beta = g$beta, var = cbind(diag(g$covar[, , 1]), diag(g$covar[, , 2]))))
  full <- lapply(ss, function(g) {
    list(beta = g$beta, covar = array(c(diag(diag(g$covar[, , 1])), diag(diag(g$covar[, , 2]))), c(m, m, 2)))
  })
  d <- E$.v2_data(vec, fx$main$n_s)
  expect_false(has_square(d, m))
  pg <- E$.v2_prep_group(d$groups[[1]], fx$main$n_s, TRUE, seq(0.1, 0.9, 0.1))
  expect_false(has_square(pg, m))
  grid <- fx$main$adaptive$grid
  f1 <- E$.v2_fit(d, "adaptive", lambda_grid = grid)
  f2 <- fit_v2(full, fx$main$n_s, "adaptive", grid)
  expect_identical(f1$best_index, f2$best_index)
  expect_identical(f1$selected_variables, f2$selected_variables)
  expect_equal(f1$MIC, f2$MIC, tolerance = 1e-12)
  expect_equal(f1$beta, f2$beta, tolerance = 1e-12)
})

test_that("exact blocks: same result with the list of blocks and with one block", {
  blocks <- list(c(1:6, 15:20), 7:10, c(11, 13), c(12, 14))
  ss <- lapply(fx$main$sumstat, function(g) {
    V <- array(c(block_diag(g$covar[, , 1], blocks), block_diag(g$covar[, , 2], blocks)), dim(g$covar))
    list(beta = g$beta, covar = V)
  })
  grid <- fx$main$standard$grid
  f1 <- fit_v2(ss, fx$main$n_s, "standard", grid)
  f2 <- E$.v2_fit(E$.v2_data(ss, fx$main$n_s, blocks = rep(list(blocks), length(ss))), "standard", lambda_grid = grid)
  expect_identical(f1$best_index, f2$best_index)
  expect_identical(f1$selected_variables, f2$selected_variables)
  expect_equal(f1$MIC, f2$MIC, tolerance = 1e-8)
  expect_equal(f1$path$MIC_explore, f2$path$MIC_explore, tolerance = 1e-6)
  expect_error(E$.v2_data(ss, fx$main$n_s, blocks = rep(list(list(1:10, 10:20)), length(ss))), "partition")
})

test_that("modes may differ between the studies of a group", {
  ss <- fx$main$sumstat
  m <- nrow(ss[[1]]$beta)
  mixed <- lapply(ss, function(g) list(beta = g$beta, covar = list(g$covar[, , 1], diag(g$covar[, , 2]))))
  full <- lapply(ss, function(g) list(beta = g$beta, covar = array(c(g$covar[, , 1], diag(diag(g$covar[, , 2]))), c(m, m, 2))))
  d <- E$.v2_data(mixed, fx$main$n_s)
  expect_identical(d$groups[[1]]$mode, c("ND", "D"))
  grid <- fx$main$adaptive$grid
  grid <- grid[round(grid$alpha, 10) %in% c(0.2, 0.5, 0.8), ]
  f1 <- E$.v2_fit(d, "adaptive", lambda_grid = grid)
  f2 <- fit_v2(full, fx$main$n_s, "adaptive", grid)
  expect_identical(f1$best_index, f2$best_index)
  expect_identical(f1$selected_variables, f2$selected_variables)
  expect_equal(f1$MIC, f2$MIC, tolerance = 1e-12)
})

test_that("one and two processes give identical results", {
  skip_on_cran()
  grid <- fx$main$standard$grid
  f1 <- fit_v2(fx$main$sumstat, fx$main$n_s, "standard", grid, ncores = 1)
  f2 <- fit_v2(fx$main$sumstat, fx$main$n_s, "standard", grid, ncores = 2)
  expect_identical(f2$diagnostics$n_workers, 2L)
  expect_identical(f1$MIC, f2$MIC)
  expect_identical(f1$beta, f2$beta)
  expect_identical(f1$path, f2$path)
  expect_identical(f1$refined, f2$refined)
})

test_that("the grid is extended below its smallest lambda when needed", {
  x <- fx$extension
  f <- fit_v2(fx$main$sumstat, fx$main$n_s, x$weights, x$grid)
  expect_gt(nrow(f$diagnostics$extensions), 0)
  expect_gt(max(f$diagnostics$extensions$steps), 0)
  expect_identical(f$best_id, x$expected$best_id)
  expect_true(is.na(f$best_index))
  expect_equal(f$MIC, x$expected$MIC, tolerance = 1e-10)
  expect_identical(as.integer(f$selected_variables$index), x$expected$variables)
})

test_that("the memory window does not change the result", {
  grid <- fx$main$adaptive$grid
  f8 <- fit_v2(fx$main$sumstat, fx$main$n_s, "adaptive", grid)
  f0 <- fit_v2(fx$main$sumstat, fx$main$n_s, "adaptive", grid, control = E$.v2_control(window = 0))
  expect_gt(f0$diagnostics$n_recomputed, 0)
  for (f in list(f0)) {
    expect_identical(f$MIC, f8$MIC)
    expect_identical(f$beta, f8$beta)
    expect_identical(f$refined, f8$refined)
  }
  expect_lt(f0$diagnostics$states_peak_bytes, f8$diagnostics$states_peak_bytes + 1)
})

test_that("the safeguard against empty models changes the retained model", {
  x <- fx$empty_guard
  f <- fit_v2(x$sumstat, x$n_s, x$weights, x$grid)
  expect_gt(f$diagnostics$n_empty_guard, 0)
  expect_true(f$diagnostics$empty_guard_used)
  expect_identical(f$best_id, x$expected$best_id)
  expect_equal(f$MIC, x$expected$MIC, tolerance = 1e-10)
  f0 <- fit_v2(x$sumstat, x$n_s, x$weights, x$grid, control = E$.v2_control(empty_guard = FALSE))
  expect_identical(f0$best_id, x$expected_without$best_id)
  expect_lt(f$MIC, f0$MIC)
})

test_that("screening of the values of alpha: same model as without it on the fixture, choices recorded", {
  # sub-grid: 5 values of alpha
  for (w in "adaptive") {
    grid <- fx$main[[w]]$grid
    grid <- grid[round(grid$alpha, 10) %in% c(0.1, 0.3, 0.5, 0.7, 0.9), ]
    f0 <- fit_v2(fx$main$sumstat, fx$main$n_s, w, grid)
    for (k in 2) {
      f <- fit_v2(fx$main$sumstat, fx$main$n_s, w, grid, control = E$.v2_control(alpha_screening = TRUE, screening_factor = k))
      expect_identical(f$best_id, f0$best_id, label = w)
      expect_identical(f$MIC, f0$MIC, label = w)
      expect_identical(f$beta, f0$beta, label = w)
      scr <- f$diagnostics$alpha_screening
      expect_identical(nrow(scr), 5L)
      expect_identical(scr$approx_best, sort(scr$approx_best))
      # every point refined with screening is refined identically without it
      r0 <- f0$refined[match(f$refined$id, f0$refined$id), ]
      expect_identical(f$refined$MIC, r0$MIC, label = w)
    }
  }
  # a value of alpha is skipped when its best approximate MIC is far above the best refined MIC
  grid <- fx$main$standard$grid
  grid <- grid[round(grid$alpha, 10) %in% c(0.1, 0.3, 0.5, 0.7, 0.9), ]
  f <- fit_v2(fx$main$sumstat, fx$main$n_s, "standard", grid,
              control = E$.v2_control(alpha_screening = TRUE, screening_factor = 1e-9))
  scr <- f$diagnostics$alpha_screening
  skipped <- which(!scr$refined)
  if (length(skipped)) {
    k <- skipped[1]
    expect_gte(scr$approx_best[k] - scr$margin_before[k] * f$unit, scr$best_refined_before[k])
    expect_false(any(f$refined$alpha %in% scr$alpha[skipped]))
  }
  expect_null(fit_v2(fx$main$sumstat, fx$main$n_s, "standard", grid)$diagnostics$alpha_screening)
})

test_that("cost of the refinement and stability of the group selection are consistent", {
  grid <- fx$main$adaptive$grid
  f <- fit_v2(fx$main$sumstat, fx$main$n_s, "adaptive", grid)
  rc <- f$diagnostics$refine_cost
  expect_identical(rc$id, f$refined$id)
  expect_equal(sum(rc$nonconv), f$diagnostics$nonconv_refine)
  expect_true(all(rc$cpu >= 0))
  expect_true(all(rc$round >= 1 & rc$round <= f$diagnostics$rounds))
  st <- f$stability
  r <- f$refined
  near <- setdiff(r$id[r$MIC <= min(r$MIC) + f$unit], f$best_id)
  expect_true(all(st$near$point %in% near))
  expect_true(all(st$individual$gap_units < 0))
  expect_true(all(st$individual$selected_retained == (st$individual$group %in% f$selected_groups)))
})

test_that("control and data checks", {
  expect_error(E$.v2_control(explore = 0))
  expect_error(E$.v2_data(list(list(beta = matrix(1, 2, 2))), c(100, 100)), "required")
  expect_error(E$.v2_data(list(list(beta = matrix(1, 2, 2), var = matrix(-1, 2, 2))), c(100, 100)), "positive")
})
