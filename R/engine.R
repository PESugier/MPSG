# MPSG computation engine (internal, step 6)
#
# This engine fits the same model as the legacy functions
# (f_selec_mod_metapsg_gv*), with options decided in dev/DECISIONS.md
# (decisions 12 to 16):
#   - eigen-decomposition of V^-1 computed once for the whole analysis;
#   - warm starts along the lambda path (one path per alpha, decreasing lambda);
#   - two-step procedure: exploration of the whole grid with a relaxed
#     tolerance, then refinement with the strict tolerance of the n_candidates
#     best models of each alpha, starting from the exploration solution;
#   - safeguards on rho and choice of the scale of the dual stopping threshold;
#   - preset "paper", which reproduces exactly the procedure of Sugier et al.
#     (2025) (cold starts, single pass, tolerances 1e-3 / 1e-2).
# Nothing here is exported yet: the user interface (mpsg(), documentation) comes
# at a later step, once the default values are fixed by the experiments.


# Control parameters ------------------------------------------------------------

# preset = "default": provisional defaults, to be fixed after experiment E1
#                     (lambda_max = "kkt": exact top of the grid, see .lambda_max_kkt).
# preset = "paper"  : procedure of the paper. Any argument given explicitly
#                     overrides the preset.
mpsg_control <- function(preset = c("default", "paper"), strategy, warm_start,
                         tol_abs, tol_rel, screen_factor, n_candidates,
                         dual_scale, rho_freeze_s0, rho_min, rho_max, lambda_max,
                         rho = 1, mu = 10, t_inc = 2, t_dec = 2, max_iter = 1000) {
  preset <- match.arg(preset)
  base <- switch(preset,
    default = list(strategy = "two_step", warm_start = TRUE, tol_abs = 1e-5, tol_rel = 1e-4,
                   screen_factor = 100, n_candidates = 3, dual_scale = "u",
                   rho_freeze_s0 = FALSE, rho_min = 0, rho_max = Inf, lambda_max = "kkt"),
    paper = list(strategy = "single", warm_start = FALSE, tol_abs = 1e-3, tol_rel = 1e-2,
                 screen_factor = 1, n_candidates = 3, dual_scale = "u",
                 rho_freeze_s0 = FALSE, rho_min = 0, rho_max = Inf, lambda_max = "search"))
  given <- list(strategy = if (!missing(strategy)) strategy,
                warm_start = if (!missing(warm_start)) warm_start,
                tol_abs = if (!missing(tol_abs)) tol_abs,
                tol_rel = if (!missing(tol_rel)) tol_rel,
                screen_factor = if (!missing(screen_factor)) screen_factor,
                n_candidates = if (!missing(n_candidates)) n_candidates,
                dual_scale = if (!missing(dual_scale)) dual_scale,
                rho_freeze_s0 = if (!missing(rho_freeze_s0)) rho_freeze_s0,
                rho_min = if (!missing(rho_min)) rho_min,
                rho_max = if (!missing(rho_max)) rho_max,
                lambda_max = if (!missing(lambda_max)) lambda_max)
  given <- given[!vapply(given, is.null, logical(1))]
  out <- utils::modifyList(base, given)
  out$strategy <- match.arg(out$strategy, c("two_step", "single"))
  out$dual_scale <- match.arg(out$dual_scale, c("u", "rho_u"))
  out$lambda_max <- match.arg(out$lambda_max, c("kkt", "search"))
  out <- c(out, list(preset = preset, rho = rho, mu = mu, t_inc = t_inc, t_dec = t_dec,
                     max_iter = as.integer(max_iter)))
  stopifnot(out$tol_abs > 0, out$tol_rel > 0, out$screen_factor >= 1,
            out$n_candidates >= 1, out$rho > 0, out$rho_min >= 0, out$rho_max > out$rho_min,
            out$rho >= out$rho_min, out$rho <= out$rho_max,
            out$mu > 0, out$t_inc > 1, out$t_dec > 1, out$max_iter >= 1)
  structure(out, class = "mpsg_control")
}


# Data preparation (done once per analysis) ------------------------------------

.engine_data <- function(sumstat, n_s) {
  beta <- lapply(sumstat, function(g) as.matrix(g$beta))
  cov_inv <- lapply(sumstat, function(g) g$cov_inv)
  S <- ncol(beta[[1]])
  list(sumstat = sumstat, beta = beta, cov_inv = cov_inv,
       prep = mapply(f_prep_quad_group, b = beta, m = cov_inv, SIMPLIFY = FALSE),
       n_s = n_s, S = S, P = length(unlist(beta)) / S,
       group_names = names(sumstat))
}


# ADMM for one (alpha, lambda) ---------------------------------------------------
#
# Same algorithm as metapsg_gv() (same updates, stopping rule and rho update),
# with optional initial state (warm start) and optional safeguards on rho.
# Norms are computed exactly as in metapsg_gv() so that the preset "paper"
# reproduces it bit for bit.

.admm <- function(d, alpha, lambda, w_p, w_g, tol_abs, tol_rel, ctrl, init = NULL) {
  G <- length(d$beta)
  lambda1 <- (1 - alpha) * lambda
  lambda2 <- alpha * lambda
  if (is.null(init)) {
    rho <- ctrl$rho
    z <- lapply(d$beta, function(x) array(0, dim = dim(x)))
    u <- z
  } else {
    rho <- init$rho
    z <- init$z
    u <- init$u
  }
  b <- z
  fro <- function(x) norm(as.matrix(x), type = "F")
  sq <- sqrt(d$P * d$S)
  converged <- FALSE
  rho_path_max <- rho
  iter <- 0L
  for (iter in seq_len(ctrl$max_iter)) {
    z_old <- z
    for (g in seq_len(G)) {
      b[[g]] <- meta_regul_solver_g(prep = d$prep[[g]], x = z[[g]] - u[[g]], rho = rho)
    }
    for (g in seq_len(G)) {
      z[[g]] <- prox_G21(prox_L21(b[[g]] + u[[g]], lambda2 / rho, w_p[[g]]), lambda1 / rho, w_g[[g]])
    }
    for (g in seq_len(G)) u[[g]] <- u[[g]] + b[[g]] - z[[g]]

    ub <- unlist(b)
    uz <- unlist(z)
    r_norm <- fro(ub - uz)
    s_norm <- fro(rho * (uz - unlist(z_old)))
    u_norm <- fro(unlist(u))
    eps_pri <- sq * tol_abs + tol_rel * max(fro(ub), fro(-uz))
    eps_dual <- sq * tol_abs + tol_rel * (if (ctrl$dual_scale == "rho_u") rho * u_norm else u_norm)
    if (r_norm < eps_pri && s_norm < eps_dual) {
      converged <- TRUE
      break
    }

    # rho update (residual balancing), with optional safeguards
    if (ctrl$rho_freeze_s0 && s_norm == 0) next
    if (r_norm > ctrl$mu * s_norm) {
      new_rho <- min(rho * ctrl$t_inc, ctrl$rho_max)
    } else if (s_norm > ctrl$mu * r_norm) {
      new_rho <- max(rho / ctrl$t_dec, ctrl$rho_min)
    } else {
      new_rho <- rho
    }
    if (new_rho != rho) {
      if (new_rho == rho * ctrl$t_inc) {
        u <- lapply(u, function(x) x / ctrl$t_inc)
      } else if (new_rho == rho / ctrl$t_dec) {
        u <- lapply(u, function(x) x * ctrl$t_dec)
      } else {
        u <- lapply(u, function(x) x * (rho / new_rho))
      }
      rho <- new_rho
      rho_path_max <- max(rho_path_max, rho)
    }
  }
  list(z = z, u = u, rho = rho, iterations = iter, converged = converged,
       rho_max_reached = rho_path_max)
}

.mic <- function(z, d, criterion) {
  if (criterion == "unweighted") f_mic_s(z, d$beta, d$n_s) else f_mic_v_inv(z, d$beta, d$n_s, d$cov_inv)
}

.is_empty <- function(z) all(vapply(z, function(x) all(x == 0), logical(1)))


# Largest lambda of the grid for one alpha (same rule as find_lambda_max) ----

.lambda_max <- function(d, alpha, w, tol_abs, tol_rel, ctrl,
                        f_test = 1.5, f_selec = 1.2, max_halving = 100) {
  l_max <- suppressWarnings(min(c(find_lambda_max_in_g_for_gnorm(d$sumstat, w$w_g),
                                  find_lambda_max_in_g_for_vsnorm(d$sumstat, w$w_p)), na.rm = TRUE))
  if (!is.finite(l_max)) {
    stop("Unable to compute a starting value for lambda: all observed effects are zero or undefined.")
  }
  empty_at <- function(l) .is_empty(.admm(d, alpha, l, w$w_p, w$w_g, tol_abs, tol_rel, ctrl)$z)
  n_halving <- 0
  while (empty_at(l_max)) {
    n_halving <- n_halving + 1
    if (n_halving > max_halving) {
      stop("No value of lambda giving a non-empty model was found after ", max_halving, " halvings.")
    }
    l_max <- l_max / 2
  }
  if (!empty_at(f_test * l_max)) f_test * l_max else f_selec * l_max
}


# Parallel map with dynamic scheduling ------------------------------------------
#
# fun(task, shared) is applied to each task. On Unix-alikes, processes are
# forked (shared data are not copied). Elsewhere, a socket cluster is used and
# the shared data are sent once to each worker.

.par_run <- function(tasks, fun, shared, ncores = 1, type = c("auto", "fork", "psock")) {
  type <- match.arg(type)
  ncores <- min(as.integer(ncores), length(tasks))
  if (ncores <= 1) return(lapply(tasks, fun, shared))
  if (type == "auto") type <- if (.Platform$OS.type == "unix") "fork" else "psock"
  if (type == "fork") {
    res <- parallel::mclapply(tasks, fun, shared, mc.cores = ncores, mc.preschedule = FALSE)
    err <- vapply(res, inherits, logical(1), what = "try-error")
    if (any(err)) stop("Parallel computation failed: ", as.character(res[[which(err)[1]]]))
    return(res)
  }
  cl <- parallel::makePSOCKcluster(ncores)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  env <- new.env()
  env$.mpsg_shared <- shared
  env$.mpsg_fun <- fun
  parallel::clusterExport(cl, c(".mpsg_shared", ".mpsg_fun"), envir = env)
  worker <- function(task) get(".mpsg_fun")(task, get(".mpsg_shared"))
  environment(worker) <- globalenv()
  parallel::clusterApplyLB(cl, tasks, worker)
}


# Tasks run by the workers -------------------------------------------------------

# task: list(alpha); returns the largest lambda of the grid for this alpha
# lambda_max = "kkt": exact value (top of the grid = smallest lambda giving an
# empty model); "search": rule of the paper (find_lambda_max).
.task_lambda_max <- function(task, sh) {
  if (sh$ctrl$lambda_max == "kkt") return(.lambda_max_kkt(sh$d, task$alpha, sh$w))
  .lambda_max(sh$d, task$alpha, sh$w, sh$tol[1], sh$tol[2], sh$ctrl)
}

# task: list(alpha, lambdas, warm). Fits the models of the task in decreasing
# order of lambda; with warm = TRUE, each fit starts from the previous solution.
.task_path <- function(task, sh) {
  out <- vector("list", length(task$lambdas))
  init <- NULL
  for (j in order(task$lambdas, decreasing = TRUE)) {
    f <- .admm(sh$d, task$alpha, task$lambdas[j], sh$w$w_p, sh$w$w_g, sh$tol[1], sh$tol[2],
               sh$ctrl, init = if (task$warm) init else NULL)
    f$MIC <- .mic(f$z, sh$d, sh$criterion)
    init <- f[c("z", "u", "rho")]
    out[[j]] <- f
  }
  out
}

# task: list(alpha, lambda, init). Refinement of one candidate.
.task_refine <- function(task, sh) {
  f <- .admm(sh$d, task$alpha, task$lambda, sh$w$w_p, sh$w$w_g, sh$tol[1], sh$tol[2],
             sh$ctrl, init = task$init)
  f$MIC <- .mic(f$z, sh$d, sh$criterion)
  f
}


# Candidates of the refinement step -----------------------------------------------
#
# path: data frame with columns alpha and MIC (exploration). For each alpha,
# models are ranked by increasing MIC. Returns, for each alpha, the indices of
# the n first ones.
.initial_candidates <- function(path, n) {
  unlist(lapply(split(seq_len(nrow(path)), path$alpha), function(i) {
    i[order(path$MIC[i])][seq_len(min(n, length(i)))]
  }), use.names = FALSE)
}

# Safeguard: for each alpha, if the best refined model is the last refined one
# in the exploration ranking, the next model of the ranking must be refined.
# refined_mic: MIC after refinement (NA if not refined). Returns new indices.
.extend_candidates <- function(path, refined_mic) {
  unlist(lapply(split(seq_len(nrow(path)), path$alpha), function(i) {
    ranked <- i[order(path$MIC[i])]
    done <- ranked[!is.na(refined_mic[ranked])]
    if (length(done) == 0 || length(done) == length(ranked)) return(integer(0))
    best <- done[which.min(refined_mic[done])]
    if (best == done[length(done)]) ranked[length(done) + 1] else integer(0)
  }), use.names = FALSE)
}


# Main engine -----------------------------------------------------------------------

.mpsg_engine <- function(sumstat, n_s, alpha = seq(0.1, 0.9, by = 0.1), nlambda = 30,
                         lambda_min_ratio = 1e-3, weights = c("adaptive", "standard"),
                         criterion = c("inverse_variance", "unweighted"), ncores = 1,
                         control = mpsg_control(), keep_path = FALSE, lambda_grid = NULL,
                         .parallel_type = "auto") {
  weights <- match.arg(weights)
  criterion <- match.arg(criterion)
  stopifnot(inherits(control, "mpsg_control"), length(alpha) >= 1,
            all(alpha > 0 & alpha < 1), nlambda >= 1)
  t_start <- Sys.time()
  timing <- c(lambda_max = NA_real_, exploration = NA_real_, refinement = 0, total = NA_real_)

  d <- .engine_data(sumstat, n_s)
  adaptive <- weights == "adaptive"
  w <- list(w_p = lapply(d$beta, f_weight_p_per_group, adaptive = adaptive),
            w_g = lapply(d$beta, f_weight_g_per_group, adaptive = adaptive))
  two_step <- control$strategy == "two_step"
  tol_explore <- c(control$tol_abs, control$tol_rel) * (if (two_step) control$screen_factor else 1)
  tol_strict <- c(control$tol_abs, control$tol_rel)
  shared <- list(d = d, w = w, ctrl = control, criterion = criterion, tol = tol_explore)

  # 1. grid of lambda for each alpha (or grid given by the caller, as a data
  #    frame with columns alpha and lambda, e.g. to compare settings on the
  #    same grid)
  t0 <- Sys.time()
  if (is.null(lambda_grid)) {
    lmax <- unlist(.par_run(lapply(alpha, function(a) list(alpha = a)), .task_lambda_max,
                            shared, ncores, .parallel_type))
    grid <- do.call(rbind, lapply(seq_along(alpha), function(i) {
      data.frame(alpha = alpha[i], lambda = f_grid_loge(lmax[i], eps = lambda_min_ratio, npts = nlambda))
    }))
  } else {
    grid <- data.frame(alpha = lambda_grid$alpha, lambda = lambda_grid$lambda)
    alpha <- unique(grid$alpha)
  }
  timing["lambda_max"] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  # 2. exploration (or single pass): one task per alpha with warm starts,
  #    one task per model otherwise
  t0 <- Sys.time()
  if (control$warm_start) {
    tasks <- lapply(alpha, function(a) list(alpha = a, lambdas = grid$lambda[grid$alpha == a], warm = TRUE))
    idx <- lapply(alpha, function(a) which(grid$alpha == a))
  } else {
    tasks <- lapply(seq_len(nrow(grid)), function(i) list(alpha = grid$alpha[i], lambdas = grid$lambda[i], warm = FALSE))
    idx <- as.list(seq_len(nrow(grid)))
  }
  res <- .par_run(tasks, .task_path, shared, ncores, .parallel_type)
  fits <- vector("list", nrow(grid))
  for (k in seq_along(res)) fits[idx[[k]]] <- res[[k]]
  rm(res)
  timing["exploration"] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  path <- grid
  path$MIC <- vapply(fits, `[[`, numeric(1), "MIC")
  path$n_groups <- vapply(fits, function(f) sum(vapply(f$z, function(x) any(x != 0), logical(1))), numeric(1))
  path$n_variants <- vapply(fits, function(f) sum(vapply(f$z, function(x) sum(rowSums(x^2) > 0), numeric(1))), numeric(1))
  path$iterations <- vapply(fits, `[[`, numeric(1), "iterations")
  path$converged <- vapply(fits, `[[`, logical(1), "converged")
  path$rho_max_reached <- vapply(fits, `[[`, numeric(1), "rho_max_reached")
  path$refined <- FALSE
  path$MIC_refined <- NA_real_
  path$iterations_refined <- NA_real_
  path$converged_refined <- NA

  # 3. refinement of the candidates (two-step strategy)
  if (two_step) {
    t0 <- Sys.time()
    shared$tol <- tol_strict
    refined <- vector("list", nrow(grid))
    todo <- .initial_candidates(path, control$n_candidates)
    while (length(todo)) {
      # most expensive candidates first (cost estimated by the number of
      # iterations of the exploration), so that the cores finish together;
      # the order of dispatch does not change the results
      todo <- todo[order(path$iterations[todo], decreasing = TRUE)]
      rtasks <- lapply(todo, function(i) list(alpha = grid$alpha[i], lambda = grid$lambda[i],
                                              init = fits[[i]][c("z", "u", "rho")]))
      refined[todo] <- .par_run(rtasks, .task_refine, shared, ncores, .parallel_type)
      path$refined[todo] <- TRUE
      path$MIC_refined[todo] <- vapply(refined[todo], `[[`, numeric(1), "MIC")
      path$iterations_refined[todo] <- vapply(refined[todo], `[[`, numeric(1), "iterations")
      path$converged_refined[todo] <- vapply(refined[todo], `[[`, logical(1), "converged")
      todo <- .extend_candidates(path, path$MIC_refined)
    }
    best <- which.min(path$MIC_refined)
    best_fit <- refined[[best]]
    timing["refinement"] <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  } else {
    best <- which.min(path$MIC)
    best_fit <- fits[[best]]
  }
  timing["total"] <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))

  beta <- best_fit$z
  names(beta) <- d$group_names
  list(alpha = grid$alpha[best], lambda = grid$lambda[best], MIC = best_fit$MIC,
       beta = beta, iterations = best_fit$iterations, converged = best_fit$converged,
       best_index = best, path = path,
       path_beta = if (keep_path) lapply(fits, `[[`, "z") else NULL,
       control = control, weights = weights, criterion = criterion, timing = timing)
}


# Exact lambda_max from the optimality (KKT) conditions -------------------------
#
# B = 0 is a solution for (alpha, lambda) if and only if, for every group g,
#   || T(C_g, alpha * lambda * w_p) ||_F <= (1 - alpha) * lambda * w_g,
# where C_g = 2 V^-1 beta_hat (one column per study) is minus the gradient of
# the loss at B = 0, and T shrinks each row c_j of C_g by alpha*lambda*w_j
# (c_j * max(0, 1 - alpha*lambda*w_j / ||c_j||)). The left-hand side decreases
# and the right-hand side increases with lambda, so the smallest lambda giving
# an empty model is found by a one-dimensional root search for each group.
# This value does not depend on the ADMM settings.

.lambda_max_kkt <- function(d, alpha, w) {
  per_group <- vapply(seq_along(d$beta), function(g) {
    C <- d$prep[[g]]$c2
    cn <- sqrt(rowSums(C^2))
    wp <- w$w_p[[g]]
    wg <- w$w_g[[g]]
    gap <- function(l) {
      s <- pmax(0, 1 - alpha * l * wp / cn)
      s[cn == 0] <- 0
      sqrt(sum((s * cn)^2)) - (1 - alpha) * l * wg
    }
    if (gap(0) <= 0) return(0)
    hi <- 1
    while (gap(hi) > 0) hi <- hi * 2
    stats::uniroot(gap, c(0, hi), tol = 1e-12 * hi)$root
  }, numeric(1))
  max(per_group)
}
