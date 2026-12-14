# Tests of the plots (ggplot2, optional dependency)

sim_plot_fit <- function(with_location = TRUE) {
  set.seed(2)
  beta <- matrix(rnorm(60 * 2, sd = 0.03), 60, 2, dimnames = list(paste0("v", 1:60), c("S1", "S2")))
  beta[1:3, ] <- beta[1:3, ] + 0.25
  beta[31:32, 1] <- beta[31:32, 1] + 0.2
  se <- matrix(0.03, 60, 2, dimnames = dimnames(beta))
  wide <- list(beta = beta, se = se, group = rep(paste0("G", 1:12), each = 5))
  if (with_location) {
    wide$chr <- rep(c("1", "X"), each = 30)
    wide$pos <- rep(seq(1e6, by = 2e4, length.out = 30), 2)
  }
  dat <- mpsg_data(wide, n = c(S1 = 2000, S2 = 2000))
  mpsg_fit(dat, control = mpsg_control(alpha = c(0.3, 0.7), nlambda = 10))
}

test_that("every type of plot returns a ggplot object, without error or warning", {
  skip_if_not_installed("ggplot2")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  f <- sim_plot_fit()
  expect_true(length(selected_groups(f, adhoc = FALSE)) > 0)
  plots <- list(plot(f), plot(f, adhoc = FALSE, threshold = 5e-8), plot(f, thin = TRUE), plot(f, type = "mic_path"),
                plot(f, type = "effects", group = selected_groups(f, adhoc = FALSE)[1]), plot(f, type = "adhoc"))
  for (p in plots) {
    expect_s3_class(p, "ggplot")
    expect_no_warning(g <- ggplot2::ggplotGrob(p))
  }
  # without chromosome and position: order of the data, with a message
  f0 <- sim_plot_fit(FALSE)
  expect_message(p <- plot(f0), "order of the data")
  expect_no_warning(ggplot2::ggplotGrob(p))
  # adhoc = FALSE: all the groups of MPSG coloured
  b <- ggplot2::ggplot_build(plot(f, adhoc = FALSE))
  fills <- unlist(lapply(b$data, function(d) d$fill))
  expect_false("grey60" %in% fills)
  expect_error(plot(f, type = "effects"), "one group")
  expect_error(plot(f, type = "effects", group = "G12"), "not selected")
})

test_that("plots of the settings of the paper", {
  skip_if_not_installed("ggplot2")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  skip_on_cran()
  set.seed(3)
  beta <- matrix(rnorm(20 * 2, sd = 0.03), 20, 2, dimnames = list(paste0("v", 1:20), c("S1", "S2")))
  beta[1:2, ] <- beta[1:2, ] + 0.3
  dat <- mpsg_data(list(beta = beta, se = matrix(0.03, 20, 2, dimnames = dimnames(beta)), group = rep(c("A", "B"), each = 10)),
                   n = c(2000, 2000))
  f <- suppressWarnings(mpsg_fit(dat, weights = "standard", control = mpsg_control(preset = "paper", alpha = 0.5, nlambda = 5)))
  expect_no_warning(ggplot2::ggplotGrob(plot(f, type = "mic_path")))
  expect_output(print(summary(f)), "not available with the settings of the paper")
})

test_that("Manhattan plot: subtitle without selected group, thinning on a grid; MIC path limited to the best models", {
  skip_if_not_installed("ggplot2")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  f <- sim_plot_fit()
  # no group selected: no mention of bands
  f0 <- f
  f0$selected <- list(mpsg = character(0), adhoc = character(0))
  expect_identical(plot(f0)$labels$subtitle, "No group selected by MPSG")
  expect_no_warning(ggplot2::ggplotGrob(plot(f0)))
  f1 <- f
  f1$selected$adhoc <- character(0)
  expect_match(plot(f1)$labels$subtitle, "^No group kept by the ad hoc filter")
  # thinning: the points of "always" are all kept, the others at most one per cell and per shade, and every
  # occupied cell keeps one point
  set.seed(1)
  n <- 2e5
  xc <- runif(n, 0, 100)
  y <- rexp(n)
  shade <- as.integer(xc %/% 10) %% 2L
  always <- y >= 2
  keep <- MPSG:::.thin_keep(xc, y, shade, always, nx = 100L, ny = 50L)
  expect_true(all(keep[always]))
  rest <- !always
  cell <- paste(floor((xc - min(xc)) / (diff(range(xc)) / 100)), floor(y / max(y) * 50), shade)
  expect_false(anyDuplicated(cell[rest & keep]) > 0)
  expect_setequal(cell[rest & keep], cell[rest])
  expect_lt(sum(keep), n / 4)
  # small data: every point is in its own cell, nothing is removed
  p <- plot(f, thin = TRUE)
  expect_identical(nrow(p$data), 2L * sum(f$m))
  # MIC path: horizontal limits within the grid of lambda
  p <- plot(f, type = "mic_path")
  xl <- p$coordinates$limits$x
  expect_length(xl, 2)
  expect_true(xl[1] >= log(min(f$path$lambda)) - 1e-12 && xl[2] <= log(max(f$path$lambda)) + 1e-12)
})
