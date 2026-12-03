# Tests of the computation engine (step 6). See dev/DECISIONS.md, decisions 12 to 16.

E <- asNamespace("MPSG")
ref <- readRDS(test_path("fixtures", "ref_15genes.rds"))

test_that("preset 'paper' reproduces the original code (tag v1.1)", {
  skip_on_cran()
  for (cfg in ref$configs) {
    f <- E$.mpsg_engine(ref$sumstat, ref$n_s, alpha = cfg$alpha, nlambda = cfg$npts,
                        lambda_min_ratio = cfg$eps,
                        weights = if (cfg$adaptive) "adaptive" else "standard",
                        control = E$mpsg_control(preset = "paper"), keep_path = TRUE)
    label <- sprintf("adaptive = %s, alpha = %.1f", cfg$adaptive, cfg$alpha)
    expect_equal(f$path$lambda, cfg$selmod$lambda, tolerance = 1e-6, label = label)
    expect_equal(f$path$MIC, cfg$selmod$MIC, tolerance = 1e-6, label = label)
    expect_identical(f$path$iterations, cfg$selmod$iter, label = label)
    expect_identical(f$path$n_groups, cfg$selmod$ng_hit, label = label)
    expect_identical(f$path$n_variants, cfg$selmod$nv_hit, label = label)
    for (i in seq_along(cfg$beta_select)) {
      expect_equal(unname(unlist(f$path_beta[[i]])), unname(unlist(cfg$beta_select[[i]])),
                   tolerance = 1e-6, label = label)
    }
  }
})

test_that("mpsg_control: presets and overrides", {
  p <- E$mpsg_control(preset = "paper")
  expect_identical(p$strategy, "single")
  expect_false(p$warm_start)
  expect_identical(c(p$tol_abs, p$tol_rel), c(1e-3, 1e-2))
  expect_identical(p$lambda_max, "search")
  d <- E$mpsg_control()
  expect_identical(d$strategy, "two_step")
  expect_true(d$warm_start)
  expect_identical(d$n_candidates, 3)
  o <- E$mpsg_control(preset = "paper", warm_start = TRUE)
  expect_true(o$warm_start)
  expect_identical(o$strategy, "single")
  expect_error(E$mpsg_control(screen_factor = 0.5))
})

test_that("the KKT lambda_max is the smallest lambda giving an empty model", {
  skip_on_cran()
  d <- E$.engine_data(ref$sumstat[1:5], ref$n_s)
  ctrl <- E$mpsg_control(strategy = "single", tol_abs = 1e-9, tol_rel = 1e-9, max_iter = 2e5)
  for (adaptive in c(TRUE, FALSE)) for (a in c(0.2, 0.8)) {
    w <- list(w_p = lapply(d$beta, E$f_weight_p_per_group, adaptive = adaptive),
              w_g = lapply(d$beta, E$f_weight_g_per_group, adaptive = adaptive))
    lk <- E$.lambda_max_kkt(d, a, w)
    expect_true(E$.is_empty(E$.admm(d, a, lk * 1.001, w$w_p, w$w_g, 1e-9, 1e-9, ctrl)$z))
    expect_false(E$.is_empty(E$.admm(d, a, lk * 0.99, w$w_p, w$w_g, 1e-9, 1e-9, ctrl)$z))
  }
})

test_that("candidates of the refinement step and their safeguard", {
  path <- data.frame(alpha = rep(c(0.1, 0.9), each = 5),
                     MIC = c(5, 1, 3, 2, 4, 9, 8, 7, 6, 10))
  cand <- E$.initial_candidates(path, 3)
  expect_setequal(cand, c(2, 4, 3, 9, 8, 7))
  refined <- rep(NA_real_, 10)
  refined[c(2, 4, 3)] <- c(2.0, 1.5, 1.0)   # best = 3rd candidate (rank 3) -> extend
  refined[c(9, 8, 7)] <- c(5.0, 6.0, 7.0)   # best = 1st candidate -> stop
  expect_identical(E$.extend_candidates(path, refined), 5L)
  refined[5] <- 3.0                         # best is no longer the last one -> stop
  expect_length(E$.extend_candidates(path, refined), 0)
  expect_identical(E$.initial_candidates(path[1:2, ], 3), 2:1)   # n capped by nlambda
})

test_that("safeguards on rho", {
  d <- E$.engine_data(ref$sumstat[1:5], ref$n_s)
  w <- list(w_p = lapply(d$beta, E$f_weight_p_per_group, adaptive = TRUE),
            w_g = lapply(d$beta, E$f_weight_g_per_group, adaptive = TRUE))
  lam <- E$.lambda_max_kkt(d, 0.5, w) * 0.5
  f <- E$.admm(d, 0.5, lam, w$w_p, w$w_g, 1e-5, 1e-4, E$mpsg_control(rho_max = 8))
  expect_lte(f$rho_max_reached, 8)
  f1 <- E$.admm(d, 0.5, lam, w$w_p, w$w_g, 1e-5, 1e-4, E$mpsg_control(max_iter = 20000))
  f0 <- E$.admm(d, 0.5, lam, w$w_p, w$w_g, 1e-5, 1e-4,
                E$mpsg_control(rho_freeze_s0 = TRUE, max_iter = 20000))
  expect_true(f0$converged)
  expect_identical(unlist(f0$z) != 0, unlist(f1$z) != 0)
})

test_that("two-step and single strategies agree with a near-exact solution", {
  skip_on_cran()
  ss <- ref$sumstat[1:6]
  grid <- data.frame(alpha = 0.7, lambda = exp(seq(log(20), log(400), length.out = 5)))
  run <- function(ctrl) E$.mpsg_engine(ss, ref$n_s, control = ctrl, lambda_grid = grid)
  exact <- run(E$mpsg_control(strategy = "single", warm_start = FALSE,
                              tol_abs = 1e-9, tol_rel = 1e-9, max_iter = 2e5))
  supp <- function(B) unlist(lapply(B, function(x) rowSums(x^2) > 0))
  for (ctrl in list(E$mpsg_control(), E$mpsg_control(warm_start = FALSE),
                    E$mpsg_control(strategy = "single"))) {
    f <- run(ctrl)
    expect_identical(f$best_index, exact$best_index)
    expect_identical(supp(f$beta), supp(exact$beta))
    expect_equal(unlist(f$beta), unlist(exact$beta), tolerance = 1e-2)
  }
})

test_that("parallel runs give the same result as sequential runs", {
  skip_on_cran()
  ss <- ref$sumstat[1:6]
  run <- function(...) E$.mpsg_engine(ss, ref$n_s, alpha = c(0.3, 0.7), nlambda = 4, ...)
  f1 <- run(ncores = 1)
  f2 <- run(ncores = 2)
  expect_equal(f2$path, f1$path)
  expect_equal(f2$beta, f1$beta)
  skip_on_os("windows")   # on Windows, ncores = 2 above already uses a socket cluster
  f3 <- run(ncores = 2, .parallel_type = "psock")
  expect_equal(f3$path, f1$path)
  expect_equal(f3$beta, f1$beta)
})
