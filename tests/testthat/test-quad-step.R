# The update of B uses an eigen-decomposition of V^-1 instead of inverting
# (2 V^-1 + rho I) at every change of rho. Both must give the same result.

test_that("the eigen-based update of B equals the direct solution", {
  set.seed(1)
  m <- 6
  K <- 2
  b <- matrix(rnorm(m * K, sd = 0.1), m, K)
  x <- matrix(rnorm(m * K, sd = 0.1), m, K)
  v_inv <- array(0, c(m, m, K))
  for (k in 1:K) {
    a <- matrix(rnorm(m * m), m, m)
    v_inv[, , k] <- 2000 * (crossprod(a) + diag(m)) / m
  }
  prep <- MPSG:::f_prep_quad_group(b = b, m = v_inv)
  for (rho in c(1e-3, 1, 64, 1e5)) {
    res <- MPSG:::meta_regul_solver_g(prep = prep, x = x, rho = rho)
    for (k in 1:K) {
      direct <- solve(2 * v_inv[, , k] + diag(rho, m), 2 * v_inv[, , k] %*% b[, k] + rho * x[, k])
      expect_equal(res[, k], drop(direct), tolerance = 1e-10)
    }
  }
})

test_that("the package contains no compiled code", {
  expect_false(file.exists(system.file("libs", package = "MPSG")))
})
