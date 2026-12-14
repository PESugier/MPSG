# At the precision of reference, the group-wise engine (.v2_fit) retains the model of the
# engine of R/engine.R, on the small simulated data of the test fixture
# (tests/testthat/fixtures/v2_small.rds), for the whole grid of alpha = 0.3 and 0.7 and both
# weights. The test suite runs the same comparison on a sub-grid (3 values of lambda per alpha,
# adaptive weights) to stay fast.
#
# Usage (from the repository root, after installing the package):
#   Rscript dev/verification/engine_v2_precision.R

E <- asNamespace("MPSG")
fx <- readRDS("tests/testthat/fixtures/v2_small.rds")
ok <- TRUE
for (w in c("standard", "adaptive")) {
  grid <- fx$main[[w]]$grid
  grid <- grid[round(grid$alpha, 10) %in% c(0.3, 0.7), ]
  t0 <- Sys.time()
  ref <- E$.mpsg_engine(lapply(fx$main$sumstat, function(g) list(beta = g$beta, cov_inv = E$f_cpp_inv_var(g$covar))),
                        fx$main$n_s, weights = w, lambda_grid = grid,
                        control = E$.engine_control(strategy = "single", warm_start = TRUE, tol_abs = 1e-7,
                                                    tol_rel = 1e-6, max_iter = 1e5))
  f <- E$.v2_fit(E$.v2_data(fx$main$sumstat, fx$main$n_s), w, lambda_grid = grid,
                 control = E$.v2_control(explore = c(1e-7, 1e-6), refine = c(1e-7, 1e-6), max_iter = 1e5, rule = "all"))
  ref_vars <- as.integer(which(unlist(lapply(ref$beta, function(x) rowSums(x^2) > 0))))
  res <- c(same_point = identical(f$best_index, ref$best_index),
           MIC = isTRUE(all.equal(f$MIC, as.numeric(ref$MIC), tolerance = 1e-6)),
           same_variables = identical(as.integer(f$selected_variables$index), ref_vars),
           coefficients = isTRUE(all.equal(unname(unlist(f$beta)), unname(unlist(ref$beta)), tolerance = 1e-4)))
  cat(sprintf("%-8s %d points: %s (%.0f s)\n", w, nrow(grid),
              paste(names(res), ifelse(res, "OK", "DIFFERENT"), collapse = ", "),
              as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  ok <- ok && all(res)
}
cat(if (ok) "All comparisons agree.\n" else "Some comparisons DIFFER.\n")
