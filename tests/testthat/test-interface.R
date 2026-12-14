# Tests of the user interface: mpsg_data(), set_blocks(), mpsg_control(), mpsg_fit() and the accessor functions.

E <- asNamespace("MPSG")

# Small simulated data: G groups of m variables, 2 studies, correlations 0.5^|i - j| between the
# estimates of a group; the first group is associated with both studies.
sim_data <- function(G = 4, m = 6, seed = 1) {
  set.seed(seed)
  studies <- c("S1", "S2")
  R <- 0.5^abs(outer(seq_len(m), seq_len(m), "-"))
  L <- chol(R)
  long <- list()
  cor <- list(S1 = list(), S2 = list())
  cov <- list(S1 = list(), S2 = list())
  for (g in seq_len(G)) {
    gn <- paste0("G", g)
    v <- paste0(gn, "_v", seq_len(m))
    for (s in 1:2) {
      se <- runif(m, 0.04, 0.06)
      b <- drop(crossprod(L, rnorm(m))) * se + if (g == 1) 0.25 else 0
      long[[length(long) + 1]] <- data.frame(variable = v, group = gn, study = studies[s], beta = b, se = se)
      Rn <- R
      dimnames(Rn) <- list(v, v)
      cor[[s]][[gn]] <- Rn
      cov[[s]][[gn]] <- Rn * outer(se, se)
    }
  }
  list(long = do.call(rbind, long), cor = cor, cov = cov, n = c(S1 = 2000, S2 = 2500))
}

small_ctrl <- mpsg_control(alpha = c(0.3, 0.7), nlambda = 10)
x <- sim_data()

test_that("long and wide formats give the same object", {
  d1 <- mpsg_data(x$long, n = x$n)
  l1 <- x$long[x$long$study == "S1", ]
  l2 <- x$long[x$long$study == "S2", ]
  stopifnot(identical(l1$variable, l2$variable))
  wide <- list(beta = cbind(S1 = l1$beta, S2 = l2$beta), se = cbind(S1 = l1$se, S2 = l2$se), group = l1$group)
  rownames(wide$beta) <- rownames(wide$se) <- l1$variable
  d2 <- mpsg_data(wide, n = x$n)
  for (k in c("studies", "n", "groups", "variables", "beta", "se", "adhoc", "pairs")) {
    expect_identical(d1[[k]], d2[[k]], label = k)
  }
})

test_that("cov and cor give the same results; both together are refused", {
  d1 <- mpsg_data(x$long, n = x$n, cov = x$cov)
  d2 <- mpsg_data(x$long, n = x$n, cor = x$cor)
  expect_equal(d1$adhoc, d2$adhoc, tolerance = 1e-12)
  expect_equal(E$.pair_cov(d1$pairs$G2$S1), E$.pair_cov(d2$pairs$G2$S1), tolerance = 1e-14)
  f1 <- mpsg_fit(d1, control = small_ctrl)
  f2 <- mpsg_fit(d2, control = small_ctrl)
  expect_identical(f1$selected, f2$selected)
  expect_equal(f1$MIC, f2$MIC, tolerance = 1e-10)
  expect_error(mpsg_data(x$long, n = x$n, cov = x$cov, cor = x$cor), "not both")
})

test_that("modes are chosen per group and study; missing correlations give mode D with a warning", {
  cv <- x$cov
  cv$S2$G1 <- NULL                              # no matrix: mode D, no warning
  d <- mpsg_data(x$long, n = x$n, cov = cv)
  expect_identical(d$pairs$G1$S1$mode, "ND")
  expect_identical(d$pairs$G1$S2$mode, "D")
  tb <- as.data.frame(summary(d))
  expect_identical(tb$mode[tb$group == "G1"], c("ND", "D"))
  # the fit is the one of the engine with variances for G1 in S2
  ss <- lapply(d$groups, function(g) {
    list(beta = d$beta[[g]], covar = lapply(1:2, function(s) {
      if (g == "G1" && s == 2) unname(d$se[[g]][, 2]^2) else unname(x$cov[[s]][[g]])
    }))
  })
  ref <- E$.v2_fit(E$.v2_data(ss, unname(x$n)), "adaptive", alpha = small_ctrl$alpha, nlambda = small_ctrl$nlambda)
  f <- mpsg_fit(d, control = small_ctrl)
  expect_identical(unname(lapply(f$coefficients, unname)), unname(lapply(ref$beta, unname)))
  # incomplete matrix (missing variable) and missing value
  cv <- x$cov
  cv$S1$G2 <- cv$S1$G2[-1, -1]
  cv$S2$G3[1, 2] <- cv$S2$G3[2, 1] <- NA
  expect_warning(d <- mpsg_data(x$long, n = x$n, cov = cv), "Correlations missing")
  expect_identical(c(d$pairs$G2$S1$mode, d$pairs$G2$S2$mode, d$pairs$G3$S2$mode), c("D", "ND", "D"))
  expect_identical(d$adhoc$basis[d$adhoc$group == "G2"], c("diagonal", "as_given"))
  expect_true(all(c("G2", "G3") %in% d$warnings$group[d$warnings$type == "incomplete"]))
  # mode = "diag"
  d <- mpsg_data(x$long, n = x$n, cov = x$cov, mode = "diag")
  expect_true(all(unlist(lapply(d$pairs, function(p) vapply(p, `[[`, "", "mode"))) == "D"))
})

test_that("variables absent from a study are removed, with a warning", {
  long <- x$long[!(x$long$variable == "G2_v3" & x$long$study == "S2"), ]
  long$beta[long$variable == "G3_v1" & long$study == "S1"] <- NA
  expect_warning(d <- mpsg_data(long, n = x$n, cov = x$cov), "not present in all the studies")
  expect_identical(sort(d$removed$variable), c("G2_v3", "G3_v1"))
  expect_identical(d$variables$G2, paste0("G2_v", c(1:2, 4:6)))
  expect_identical(d$pairs$G2$S1$mode, "ND")          # the matrix may contain other variables
  expect_identical(E$.pair_cov(d$pairs$G2$S1), unname(x$cov$S1$G2[-3, -3]))
})

test_that("chromosome and position: checks, order of the variables, location of the groups", {
  long <- x$long
  k <- as.integer(sub(".*_v", "", long$variable))
  g <- as.integer(sub("G(.*)_v.*", "\\1", long$variable))
  long$chr <- ifelse(g <= 2, "chr1", "2")
  long$pos <- 1e6 * g + 100 * k
  long$pos[long$group == "G1"] <- 1e6 + 100 * (7L - k[long$group == "G1"])
  d <- mpsg_data(long, n = x$n, cov = x$cov)
  expect_identical(d$variables$G1, paste0("G1_v", 6:1))
  expect_identical(d$variables$G2, paste0("G2_v", 1:6))
  expect_identical(E$.pair_cov(d$pairs$G1$S1), unname(x$cov$S1$G1[6:1, 6:1]))
  expect_identical(d$chr$G1, rep("1", 6))
  expect_identical(d$location$chr, c("1", "1", "2", "2"))
  expect_identical(d$location$start[3], 3e6 + 100)
  expect_identical(d$location$end[3], 3e6 + 600)
  tb <- as.data.frame(summary(d))
  expect_identical(names(tb)[4:6], c("chr", "start", "end"))
  expect_output(print(group_info(d, "G3")), "Chromosome 2, positions 3,000,100 to 3,000,600")
  # without positions: order of entry
  d0 <- mpsg_data(x$long[c(6:1, 7:48), ], n = x$n)
  expect_identical(d0$variables$G1, paste0("G1_v", 6:1))
  expect_null(d0$chr)
  # wide format
  l1 <- long[long$study == "S1", ]
  l2 <- long[long$study == "S2", ]
  wide <- list(beta = cbind(S1 = l1$beta, S2 = l2$beta), se = cbind(S1 = l1$se, S2 = l2$se), group = l1$group,
               chr = l1$chr, pos = l1$pos)
  rownames(wide$beta) <- rownames(wide$se) <- l1$variable
  dw <- mpsg_data(wide, n = x$n, cov = x$cov)
  for (k in c("variables", "beta", "chr", "pos", "location", "adhoc")) expect_identical(dw[[k]], d[[k]], label = k)
  # checks
  bad <- long
  bad$pos[bad$variable == "G2_v2" & bad$study == "S2"] <- 5
  expect_error(mpsg_data(bad, n = x$n), "different 'chr' or 'pos'")
  bad <- long
  bad$pos[1] <- 10.5
  expect_error(mpsg_data(bad, n = x$n), "positive whole numbers")
  bad <- long
  bad$pos <- NULL
  expect_error(mpsg_data(bad, n = x$n), "both 'chr' and 'pos'")
  multi <- long
  multi$chr[multi$variable == "G4_v1"] <- "X"
  expect_warning(dm <- mpsg_data(multi, n = x$n), "several chromosomes: G4")
  expect_identical(dm$location$chr[4], "2,X")
})

test_that("studies without names are called study_1, study_2, ...; lists without names follow their order", {
  l1 <- x$long[x$long$study == "S1", ]
  l2 <- x$long[x$long$study == "S2", ]
  wide <- list(beta = cbind(l1$beta, l2$beta), se = cbind(l1$se, l2$se), group = l1$group)
  rownames(wide$beta) <- rownames(wide$se) <- l1$variable
  d <- mpsg_data(wide, n = c(2000, 2500), cov = unname(x$cov))
  expect_identical(d$studies, c("study_1", "study_2"))
  expect_identical(d$pairs$G1$study_2$mode, "ND")
  f <- mpsg_fit(d, control = small_ctrl)
  expect_identical(grep("^coef_", names(selected_variables(f)), value = TRUE), c("coef_study_1", "coef_study_2"))
})

test_that("se differing from the covariance and non-invertible covariances are reported", {
  cv <- x$cov
  cv$S1$G2 <- cv$S1$G2 * 1.1
  expect_warning(d <- mpsg_data(x$long, n = x$n, cov = cv), "se\\^2 and the diagonal")
  expect_true("se_cov" %in% d$warnings$type)
  cv <- x$cov
  V <- cv$S2$G3
  V[, 2] <- V[, 1]
  V[2, ] <- V[1, ]                                    # two identical variables: not invertible
  cv$S2$G3 <- V
  cv$S1$G3 <- V
  ws <- character(0)
  d <- withCallingHandlers(mpsg_data(x$long, n = x$n, cov = cv),
                           warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(ws == "Covariance not invertible, diagonal increased by 1%: G3 (both studies)"))
  expect_false(any(grepl("diagonal increased", capture.output(print(group_info(d, "G3"))))))
  expect_output(print(group_info(d, "G3")), "covariance regularized")
  cv$S1$G3 <- x$cov$S1$G3
  cv$S2$G1 <- cv$S2$G3
  dimnames(cv$S2$G1) <- dimnames(x$cov$S2$G1)
  ws <- character(0)
  d <- withCallingHandlers(mpsg_data(x$long, n = x$n, cov = cv),
                           warning = function(w) { ws <<- c(ws, conditionMessage(w)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("diagonal increased by 1%: G1, G3 \\(S2\\)$", ws)))
  p <- d$pairs$G3$S2
  expect_true(p$lazy$ridge)
  V0 <- unname(V)
  diag(V0) <- diag(V0) + 0.01 * diag(V0)
  expect_identical(E$.pair_cov(p), V0)
  b <- d$beta$G3[, 2]
  expect_equal(d$adhoc$Q[d$adhoc$group == "G3" & d$adhoc$study == "S2"], sum(b * solve(V0, b)))
  expect_identical(d$adhoc$basis[d$adhoc$group == "G3" & d$adhoc$study == "S2"], "regularized")
})

test_that("exact blocks are detected and give the result of the whole matrix", {
  cv <- x$cov
  for (s in 1:2) cv[[s]]$G1[1:3, 4:6] <- cv[[s]]$G1[4:6, 1:3] <- 0
  cv$S2$G2[c(1, 3), -c(1, 3)] <- cv$S2$G2[-c(1, 3), c(1, 3)] <- 0
  cv$S2$G2[1, 3] <- cv$S2$G2[3, 1] <- 0.001
  d <- mpsg_data(x$long, n = x$n, cov = cv)
  expect_identical(d$pairs$G1$S1$blocks, list(1:3, 4:6))
  expect_identical(d$pairs$G2$S2$blocks, list(c(1L, 3L), c(2L, 4L, 5L, 6L)))
  expect_null(d$pairs$G2$S1$blocks)
  gi <- group_info(d, "G2")
  expect_false(gi$studies[[2]]$blocks$contiguous[1])
  ss <- lapply(d$groups, function(g) list(beta = d$beta[[g]], covar = lapply(1:2, function(s) unname(cv[[s]][[g]]))))
  ref <- E$.v2_fit(E$.v2_data(ss, unname(x$n)), "adaptive", alpha = small_ctrl$alpha, nlambda = small_ctrl$nlambda)
  f <- mpsg_fit(d, control = small_ctrl)
  expect_identical(f$diagnostics$best_id, ref$best_id)
  expect_equal(unname(unlist(f$coefficients)), unname(unlist(ref$beta)), tolerance = 1e-8)
})

test_that("set_blocks: blocks, cut_after, cancellation, invalid partitions; the ad hoc filter is unchanged", {
  d <- mpsg_data(x$long, n = x$n, cor = x$cor)
  d1 <- set_blocks(d, "G2", blocks = list(1:3, 4:6))
  d2 <- set_blocks(d, "G2", cut_after = "G2_v3")
  d3 <- set_blocks(d, "G2", blocks = list(paste0("G2_v", 1:3), paste0("G2_v", 4:6)))
  expect_identical(d1$pairs, d2$pairs)
  expect_identical(d1$pairs, d3$pairs)
  expect_identical(d1$pairs$G2$S1$blocks, list(1:3, 4:6))
  ub <- d1$user_blocks$G2
  R <- 0.5^abs(outer(1:6, 1:6, "-"))
  diag(R) <- 0
  between <- outer(1:6 <= 3, 1:6 <= 3, "!=")
  expect_equal(ub$lost_share, sum(R[between]^2) / sum(R^2), tolerance = 1e-12)
  expect_equal(ub$max_neglected, 0.5, tolerance = 1e-12)
  expect_identical(d1$adhoc, d$adhoc)
  expect_output(print(group_info(d1, "G2")), "Blocks set by the user")
  d0 <- set_blocks(d1, "G2", blocks = NULL)
  expect_identical(d0$pairs, d$pairs)
  expect_null(d0$user_blocks$G2)
  expect_error(set_blocks(d, "G2", blocks = list(1:3, 3:6)), "partition")
  expect_error(set_blocks(d, "G2", blocks = list(1:3, 5:6)), "partition")
  expect_error(set_blocks(d, "G2", cut_after = "G2_v6"), "last variable")
  expect_error(set_blocks(d, "G9", cut_after = 1), "Unknown group")
  expect_error(set_blocks(d, "G2"), "either")
  # the fit uses the blocks: same result as the engine with block-diagonal matrices
  f <- mpsg_fit(d1, control = small_ctrl)
  ss <- lapply(d$groups, function(g) list(beta = d$beta[[g]], covar = lapply(1:2, function(s) {
    V <- E$.pair_cov(d$pairs[[g]][[s]])
    if (g == "G2") V[between] <- 0
    V
  })))
  ref <- E$.v2_fit(E$.v2_data(ss, unname(x$n)), "adaptive", alpha = small_ctrl$alpha, nlambda = small_ctrl$nlambda)
  expect_identical(f$diagnostics$best_id, ref$best_id)
  expect_equal(unname(unlist(f$coefficients)), unname(unlist(ref$beta)), tolerance = 1e-8)
})

test_that("matrices in .rds files are read on demand and give the results obtained in memory", {
  dir <- tempfile("mpsg_files")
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
  dm <- mpsg_data(x$long, n = x$n, cor = x$cor)
  df <- mpsg_data(x$long, n = x$n, cor = files)
  expect_identical(df$adhoc, dm$adhoc)
  expect_identical(df$storage, "files")
  expect_true(is.character(df$pairs$G1$S1$lazy$src))
  expect_false(any(vapply(unlist(df$pairs, recursive = FALSE), function(p) is.matrix(p$lazy$src), TRUE)))
  fm <- mpsg_fit(dm, control = small_ctrl)
  ff <- mpsg_fit(df, control = small_ctrl)
  expect_identical(ff$coefficients, fm$coefficients)
  expect_identical(ff$MIC, fm$MIC)
  # a file changed after mpsg_data() is detected
  M <- x$cor$S1$G1
  dimnames(M) <- list(rev(rownames(M)), rev(rownames(M)))
  saveRDS(M, files$S1[["G1"]])
  E$.io_clear()
  expect_error(mpsg_fit(df, control = small_ctrl), "has changed")
})

test_that("mpsg_fit gives the result of the engine on the same data", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  ss <- lapply(d$groups, function(g) list(beta = d$beta[[g]], covar = lapply(1:2, function(s) unname(x$cov[[s]][[g]]))))
  for (w in c("adaptive", "standard")) {
    f <- mpsg_fit(d, weights = w, control = small_ctrl)
    ref <- E$.v2_fit(E$.v2_data(ss, unname(x$n)), w, alpha = small_ctrl$alpha, nlambda = small_ctrl$nlambda)
    expect_identical(f$MIC, ref$MIC, label = w)
    expect_identical(unname(lapply(f$coefficients, unname)), unname(lapply(ref$beta, unname)), label = w)
    expect_identical(f$selected$mpsg, d$groups[ref$selected_groups], label = w)
    expect_identical(f$stability$near$group, d$groups[ref$stability$near$group], label = w)
    expect_identical(f$stability$individual$group, d$groups[ref$stability$individual$group], label = w)
    expect_identical(f$path, ref$path, label = w)
  }
  # default grid of mpsg_control(): 9 alpha, 30 lambda
  expect_identical(mpsg_control()$alpha, seq(0.1, 0.9, by = 0.1))
  expect_identical(mpsg_control()$nlambda, 30L)
})

test_that("preset 'paper' gives the result of the engine of the paper", {
  skip_on_cran()
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  ctrl <- mpsg_control(preset = "paper", alpha = c(0.3, 0.7), nlambda = 6)
  f <- mpsg_fit(d, weights = "standard", control = ctrl)
  ss <- lapply(d$groups, function(g) {
    covar <- array(0, c(6, 6, 2))
    for (s in 1:2) covar[, , s] <- x$cov[[s]][[g]]
    list(beta = d$beta[[g]], cov_inv = E$f_cpp_inv_var(covar))
  })
  ref <- E$.mpsg_engine(ss, unname(x$n), alpha = c(0.3, 0.7), nlambda = 6, weights = "standard",
                        control = E$.engine_control(preset = "paper"))
  expect_identical(f$MIC, as.numeric(ref$MIC))
  expect_identical(unname(lapply(f$coefficients, unname)), unname(lapply(ref$beta, unname)))
  expect_identical(f$path$MIC, ref$path$MIC)
  expect_output(print(summary(f)), "Settings of the paper")
  expect_warning(mpsg_control(preset = "paper", window = 3), "Ignored")
})

test_that("accessor functions read both layers", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  f <- mpsg_fit(d, control = small_ctrl)
  expect_s3_class(f, "mpsg_fit")
  expect_identical(f$model, "group-variable")
  expect_true("G1" %in% selected_groups(f, adhoc = FALSE))
  expect_true(all(selected_groups(f) %in% selected_groups(f, adhoc = FALSE)))
  expect_identical(selected_groups(f, adhoc = TRUE), selected_groups(f))
  a <- adhoc_details(f)
  expect_identical(unique(a$group), selected_groups(f, adhoc = FALSE))
  expect_identical(unique(a$group[a$kept]), selected_groups(f))
  expect_identical(names(a), c("group", "study", "m", "Q", "threshold", "p_value", "pass", "basis", "kept"))
  expect_identical(nrow(adhoc_details(f, all = TRUE)), 8L)
  sv <- selected_variables(f)
  expect_identical(names(sv), c("group", "variable", "index_in_group", "coef_S1", "coef_S2"))
  b <- coef(f)
  expect_identical(names(b), d$groups)
  expect_identical(sv$variable, unlist(lapply(selected_groups(f), function(g) rownames(b[[g]])[rowSums(b[[g]] != 0) > 0]),
                                       use.names = FALSE))
  expect_equal(as.matrix(sv[sv$group == "G1", c("coef_S1", "coef_S2")]),
               b$G1[rowSums(b$G1 != 0) > 0, , drop = FALSE], ignore_attr = TRUE)
  sv0 <- selected_variables(f, adhoc = FALSE)
  expect_identical(unique(sv0$group), selected_groups(f, adhoc = FALSE))
  expect_identical(nrow(selected_variables(f, group = "G4", adhoc = FALSE)), sum(rowSums(b$G4 != 0) > 0))
  expect_identical(selected_variables(f, group = c("G1", "G4"), adhoc = FALSE), sv0[sv0$group %in% c("G1", "G4"), ],
                   ignore_attr = TRUE)
  expect_error(selected_variables(f, group = "G9"), "Unknown group")
  u <- unstable_groups(f)
  expect_identical(names(u), c("group", "status", "check", "status_elsewhere", "passes_adhoc"))
  expect_output(print(f), "Layer 1 - MPSG selection")
  expect_output(print(f), "Layer 2 - ad hoc filter: [0-9]+ groups? and [0-9]+ variables? kept")
  expect_output(print(f), "Group selection: ")
  expect_output(print(f), "Details: selected_groups\\(fit\\), selected_variables\\(fit\\), summary\\(fit\\)")
  expect_output(print(summary(f)), "Stability of the group selection \\(indicative\\)")
  expect_output(print(summary(f)), "of [0-9,]+ group fits \\(refinement\\) \\(see \\?mpsg_control\\)")
  f0 <- mpsg_fit(d, adhoc = FALSE, control = small_ctrl)
  expect_identical(selected_groups(f0), selected_groups(f, adhoc = FALSE))
  expect_error(selected_groups(f0, adhoc = TRUE), "not applied")
  expect_true(all(is.na(unstable_groups(f0)$passes_adhoc)))
  expect_output(print(f0), "not applied")
  expect_error(mpsg_fit(d, model = "other"))
})

test_that("stability of the group selection: both checks, as computed from the refined points", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  f <- mpsg_fit(d, control = small_ctrl)
  r <- f$refined
  near_ids <- setdiff(r$id[r$MIC <= min(r$MIC) + f$unit], f$diagnostics$best_id)
  expect_true(all(f$stability$near$point %in% near_ids))
  expect_true(all(f$stability$near$gap_units <= 1 & f$stability$near$gap_units >= 0))
  expect_true(all(f$stability$individual$gap_units < 0))
  u <- unstable_groups(f)
  st <- f$stability
  expect_setequal(u$group[u$check == "near-equivalent models"], unique(st$near$group))
  ind <- st$individual
  expect_setequal(u$group[u$check == "best individual fit"], ind$group[ind$selected_retained != ind$selected_elsewhere])
  k <- length(unique(st$near$group))
  expect_output(print(f), if (k) sprintf("Group selection: %d groups? depends? on the choice", k)
                          else "Group selection: stable \\(no near-equivalent model changes it\\)")
  # a constructed object: one group changes with a near-equivalent model, another one only in its variables
  f2 <- f
  f2$stability$near <- data.frame(group = "G3", point = "p1", selected_retained = FALSE, selected_elsewhere = TRUE,
                                  gap_units = 0.5)
  f2$stability$individual <- data.frame(group = c("G1", "G2"), point = "p2", selected_retained = c(TRUE, TRUE),
                                        selected_elsewhere = c(TRUE, FALSE), variables_differ = TRUE, gap_units = -1)
  out <- capture.output(print(summary(f2)))
  expect_true(any(grepl("G3: not selected in the retained model, selected with a near-equivalent model", out)))
  expect_true(any(grepl("G2: selected in the retained model, not selected with its best individual fit", out)))
  expect_true(any(grepl("selected variables differ for 1 group \\(G1\\)", out)))
  expect_output(print(f2), "Group selection: 1 group depends on the choice between near-equivalent models")
  expect_false(any(grepl("units", out)))
})

test_that("display: p-values below 1e-300, Q with one decimal, many groups removed", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  f <- mpsg_fit(d, control = small_ctrl)
  f$adhoc_table$p_value[1] <- 0
  f$selected$mpsg <- unique(c("G1", f$selected$mpsg))
  expect_output(print(adhoc_details(f)), "< 1e-300")
  expect_identical(adhoc_details(f)$p_value[1], 0)
  tb <- capture.output(print(summary(f)))
  q <- round(f$adhoc_table$Q[1], 1)
  expect_true(any(grepl(format(q, nsmall = 1), tb, fixed = TRUE)))
  g <- paste0("X", 1:12)
  f$selected <- list(mpsg = g, adhoc = character(0))
  f$coefficients[g] <- list(matrix(1, 1, 2))
  expect_output(print(f), "12 groups removed \\(X1, X2, X3, X4, X5, X6, X7, X8, X9, X10, \\.\\.\\. \\(12 in all\\)\\)")
})

test_that("screening of the values of alpha: same model on small data, reported by summary()", {
  d <- mpsg_data(x$long, n = x$n, cov = x$cov)
  ctrl <- mpsg_control(alpha = c(0.3, 0.5, 0.7), nlambda = 10)
  f <- mpsg_fit(d, control = ctrl)
  fs <- mpsg_fit(d, control = mpsg_control(alpha = c(0.3, 0.5, 0.7), nlambda = 10, alpha_screening = TRUE))
  expect_false(mpsg_control()$alpha_screening)
  expect_identical(fs$MIC, f$MIC)
  expect_identical(fs$coefficients, f$coefficients)
  scr <- fs$diagnostics$alpha_screening
  expect_identical(nrow(scr), 3L)
  expect_true(scr$refined[1])
  expect_output(print(summary(fs)), "Screening of the values of alpha")
  expect_error(mpsg_control(alpha_screening = NA), "TRUE or FALSE")
  expect_warning(mpsg_control(preset = "paper", alpha_screening = TRUE), "Ignored")
})

test_that("summaries of the data", {
  cv <- x$cov
  cv$S2$G1 <- NULL
  d <- mpsg_data(x$long, n = x$n, cov = cv)
  expect_output(print(d), "7 ND \\(one block\\), 0 ND \\(several blocks\\), 1 D")
  s <- summary(d)
  expect_output(print(s), "By study")
  tb <- as.data.frame(s)
  expect_identical(nrow(tb), 8L)
  expect_identical(s$groups[["mixed (ND and D)"]], 1L)
  expect_output(print(study_info(d, "S2")), "Study S2")
  expect_error(study_info(d, "S3"), "Unknown study")
  expect_output(print(group_info(d, "G1")), "Study S2: mode D")
})

test_that("declared marginal estimates and ld give warnings", {
  expect_warning(mpsg_data(x$long, n = x$n, estimates = "marginal"), "joint estimates")
  expect_warning(d <- mpsg_data(x$long, n = x$n, ld = x$cor), "not used in this version")
  expect_identical(d$ld, x$cor)
  expect_error(mpsg_data(x$long, n = c(1, 2, 3)), "number of individuals")
  expect_error(mpsg_data(x$long[, -4], n = x$n), "missing: beta")
})

test_that("a message suggests several cores for large data", {
  k <- suppressWarnings(parallel::detectCores())
  big <- list(m = c(a = 1500, b = 600))
  expect_silent(E$.cores_message(list(m = c(a = 100)), 1L))
  expect_silent(E$.cores_message(big, 2L))
  skip_if(is.na(k) || k < 2)
  expect_message(E$.cores_message(big, 1L), sprintf("ncores = %d", k - 1L))
})
