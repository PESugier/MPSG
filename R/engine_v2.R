# Group-wise computation engine (v2, internal)
#
# Same model and same criterion as .mpsg_engine(): sparse group penalty, loss
# sum_s (b_s - beta_s)' V_s^-1 (b_s - beta_s), MIC on a grid of (alpha, lambda)
# common to all groups. The loss, the penalties and the MIC are sums over the
# groups, so that every group is solved on its own at every point of the grid.
#
#   Step 0 (once per group): eigen-decomposition of V^-1 block by block, weights,
#     exact threshold lambda_max,g(alpha) for every alpha (the group is zero if
#     and only if lambda >= lambda_max,g(alpha)), contribution of the zero group
#     to the MIC.
#   Step 1, exploration (loose tolerance), one alpha at a time: for every group,
#     path of decreasing lambdas with warm starts, from zero at the first lambda
#     where the group is active (nothing is computed above). Approximate MIC of a
#     point = sum of the contributions of the groups (always summed in the order
#     of the groups, so that the result does not depend on the number of
#     processes).
#   Step 2, refinement (strict tolerance), local rule with a safeguard against
#     empty models (rule "loc"): for every alpha, the point i* with the best
#     approximate MIC and its neighbours i*-1, i*+1, i*+2 are refined; while the
#     best refined MIC of the search is at its border, the next point on that
#     side is refined. If the exploration solution at i* is empty, a second
#     search starts from j*, the best non-empty point of the alpha. Points where
#     no group is active have an exact MIC and are never refined. If the best
#     refined point of an alpha is its smallest lambda and lies within one unit
#     of the best MIC, the grid of this alpha is extended below (same step in
#     log scale, at most max_ext steps, while the MIC improves). The model is the
#     best refined MIC. Optionally (alpha_screening, off by default), the values
#     of alpha are refined one at a time by increasing best approximate MIC, and
#     the remaining ones are skipped once they cannot compete (see .v2_control).
#
# Data. For every group (m variables, S studies): the estimates (m x S) and, for
# every study, either the covariance of the estimates (mode "ND": one block, or
# several blocks given by the caller, the correlations between blocks being
# ignored) or their variances (mode "D": kept as vectors, no m x m matrix is
# ever created). Modes may differ between the studies of a group.
#
# Parallelism and memory. With ncores > 1, the groups are assigned once to the
# worker processes (fixed assignment balanced by an estimated cost, largest
# groups first). Each worker receives the data of its groups once, explores and
# refines them, and keeps their states; the main process only keeps small
# results (contributions to the MIC, selections). After the exploration of an
# alpha, only the states within `window` positions of i* (and j*) are kept; a
# point outside this window that has to be refined is recomputed from the last
# kept state (same result, more time). With ncores = 1 the same code runs in the
# main process.
#
# References: Boyd et al. (2011) for the ADMM; Friedman et al. (2010) for warm
# starts along the path; Simon et al. (2013) for the exact threshold of nullity of
# a group (see dev/CREDITS.md).
#' @noRd
NULL


# Control ----------------------------------------------------------------------

# explore, refine: c(tol_abs, tol_rel) of the exploration and of the refinement.
# rule = "loc": local rule, with the safeguard against empty models if
# empty_guard = TRUE; rule = "all":
# every point of the grid is refined (used to compare with reference solutions).
# alpha_screening = TRUE (rule "loc" only): the values of alpha are refined one
# at a time, by increasing best approximate MIC, and the remaining ones are
# skipped as soon as the best approximate MIC of the next one exceeds the best
# refined MIC by at least max(1, screening_factor * e) units, e being the largest
# difference between refined and approximate MIC observed so far (in units).
.v2_control <- function(explore = c(1e-2, 1e-1), refine = c(1e-4, 1e-3), max_iter = 1000L,
                        rule = c("loc", "all"), empty_guard = TRUE, window = 8, max_ext = 10L,
                        alpha_screening = FALSE, screening_factor = 2,
                        rho = 1, mu = 10, t_inc = 2, t_dec = 2) {
  rule <- match.arg(rule)
  stopifnot(length(explore) == 2, all(explore > 0), length(refine) == 2, all(refine > 0),
            max_iter >= 1, window >= 0, max_ext >= 0, rho > 0, mu > 0, t_inc > 1, t_dec > 1,
            is.logical(alpha_screening), length(alpha_screening) == 1, !is.na(alpha_screening),
            is.numeric(screening_factor), length(screening_factor) == 1, screening_factor > 0)
  list(explore = explore, refine = refine, max_iter = as.integer(max_iter), rule = rule,
       empty_guard = isTRUE(empty_guard), window = window, max_ext = as.integer(max_ext),
       alpha_screening = alpha_screening, screening_factor = screening_factor,
       admm = list(rho = rho, mu = mu, t_inc = t_inc, t_dec = t_dec, max_iter = as.integer(max_iter),
                   rho_min = 0, rho_max = Inf, rho_freeze_s0 = FALSE, dual_scale = "u"))
}


# Data -------------------------------------------------------------------------

# sumstat: list of groups, in the format of the scripts of the paper. Each group
# has `beta` (m x S) and one of
#   covar   : array m x m x S (covariances, mode ND), or a list of S elements,
#             each a m x m matrix (mode ND) or a vector of m variances (mode D);
#   cov_inv : array m x m x S of inverse covariances (mode ND);
#   var     : matrix m x S of variances (mode D for every study).
# Optional `blocks` (in the group, or in the argument blocks, one element per
# group): a list of index vectors forming a partition of 1..m, used for every ND
# study, or a list of S such lists (NULL for one block). With blocks, the
# correlations between blocks are ignored (exact when they are zero).
# Nothing is copied: the arrays given by the caller are kept as they are.
.v2_data <- function(sumstat, n_s, blocks = NULL) {
  G <- length(sumstat)
  if (G == 0) stop("No group of variables.")
  S <- length(n_s)
  groups <- vector("list", G)
  for (g in seq_len(G)) {
    x <- sumstat[[g]]
    b <- as.matrix(x$beta)
    m <- nrow(b)
    if (ncol(b) != S) stop("Group ", g, ": beta must have one column per study.")
    mode <- rep("ND", S)
    inv_diag <- NULL
    cov <- NULL
    ci <- NULL
    if (!is.null(x$var)) {
      v <- matrix(x$var, m, S)
      if (any(!is.finite(v) | v <= 0)) stop("Group ", g, ": variances must be positive.")
      mode[] <- "D"
      inv_diag <- 1 / v
    } else if (!is.null(x$cov_inv)) {
      ci <- x$cov_inv
      if (!identical(as.integer(dim(ci)), as.integer(c(m, m, S)))) stop("Group ", g, ": cov_inv must be m x m x S.")
    } else if (!is.null(x$covar)) {
      cov <- x$covar
      if (is.list(cov)) {
        if (length(cov) != S) stop("Group ", g, ": covar must have one element per study.")
        for (s in seq_len(S)) {
          if (is.null(dim(cov[[s]]))) {
            v <- as.numeric(cov[[s]])
            if (length(v) != m || any(!is.finite(v) | v <= 0)) stop("Group ", g, ", study ", s, ": variances must be positive.")
            if (is.null(inv_diag)) inv_diag <- matrix(NA_real_, m, S)
            inv_diag[, s] <- 1 / v
            mode[s] <- "D"
          } else if (!identical(as.integer(dim(cov[[s]])), as.integer(c(m, m)))) {
            stop("Group ", g, ", study ", s, ": the covariance must be m x m.")
          }
        }
      } else if (!identical(as.integer(dim(cov)), as.integer(c(m, m, S)))) {
        stop("Group ", g, ": covar must be m x m x S.")
      }
    } else {
      stop("Group ", g, ": covar, cov_inv or var is required.")
    }
    bl <- if (!is.null(blocks)) blocks[[g]] else x$blocks
    groups[[g]] <- list(beta = b, m = m, S = S, mode = mode, inv_diag = inv_diag, covar = cov, cov_inv = ci,
                        blocks = .v2_check_blocks(bl, m, S, g))
  }
  m <- vapply(groups, `[[`, numeric(1), "m")
  list(groups = groups, n_s = as.numeric(n_s), S = S, G = G, m = m,
       group_names = if (!is.null(names(sumstat))) names(sumstat) else paste0("group", seq_len(G)))
}

# Blocks of a group, one element per study (NULL = one block)
.v2_check_blocks <- function(bl, m, S, g) {
  out <- vector("list", S)
  if (is.null(bl)) return(out)
  per_study <- length(bl) == S && all(vapply(bl, function(x) is.null(x) || is.list(x), logical(1)))
  if (!per_study) bl <- rep(list(bl), S)
  for (s in seq_len(S)) {
    if (is.null(bl[[s]])) next
    idx <- lapply(bl[[s]], as.integer)
    all_idx <- unlist(idx)
    if (length(all_idx) != m || !setequal(all_idx, seq_len(m)) || anyDuplicated(all_idx)) {
      stop("Group ", g, ", study ", s, ": the blocks must form a partition of the variables of the group.")
    }
    if (length(idx) > 1) out[[s]] <- idx
  }
  out
}


# Step 0 for one group -----------------------------------------------------------

# Inverse covariance of block idx of study s (symmetrised as in f_prep_quad_group)
.v2_block_inv <- function(gd, s, idx) {
  k <- length(idx)
  if (!is.null(gd$cov_inv)) {
    mk <- matrix(gd$cov_inv[idx, idx, s], k, k)
  } else if (is.list(gd$covar)) {
    mk <- solve(matrix(gd$covar[[s]][idx, idx], k, k))
  } else {
    mk <- solve(matrix(gd$covar[idx, idx, s], k, k))
  }
  (mk + t(mk)) / 2
}

# Prepared group: per study, type "D" (vector d = diagonal of V^-1) or "ND" (list
# of blocks, each with idx, eigenvectors Q and eigenvalues d of V^-1); c2 = 2 V^-1
# beta (m x S); weights; lambda_max,g for every alpha; MIC contribution of zero.
.v2_prep_group <- function(gd, n_s, adaptive, alphas) {
  b <- gd$beta
  m <- gd$m
  S <- gd$S
  c2 <- matrix(NA_real_, m, S)
  st <- vector("list", S)
  for (s in seq_len(S)) {
    if (gd$mode[s] == "D") {
      d <- gd$inv_diag[, s]
      c2[, s] <- 2 * (d * b[, s])
      st[[s]] <- list(type = "D", d = d)
    } else {
      idx_list <- if (is.null(gd$blocks[[s]])) list(seq_len(m)) else gd$blocks[[s]]
      bl <- vector("list", length(idx_list))
      for (j in seq_along(idx_list)) {
        idx <- idx_list[[j]]
        mk <- .v2_block_inv(gd, s, idx)
        e <- eigen(mk, symmetric = TRUE)
        c2[idx, s] <- 2 * (mk %*% b[idx, s])
        bl[[j]] <- list(idx = idx, Q = e$vectors, d = e$values)
      }
      st[[s]] <- list(type = "ND", blocks = bl)
    }
  }
  pg <- list(beta = b, m = m, S = S, n_s = n_s, st = st, c2 = c2,
             w_p = f_weight_p_per_group(b, adaptive = adaptive),
             w_g = f_weight_g_per_group(b, adaptive = adaptive))
  d1 <- list(beta = list(b), prep = list(list(c2 = c2)))
  w1 <- list(w_p = list(pg$w_p), w_g = list(pg$w_g))
  pg$lmax <- vapply(alphas, function(a) .lambda_max_kkt(d1, a, w1), numeric(1))
  pg$mic0 <- .v2_mic_group(matrix(0, m, S), pg)
  pg
}

# Contribution of a group to the MIC: sum_s (z_s - beta_s)' V_s^-1 (z_s - beta_s) / n_s
# + number of nonzero coefficients x log(n_s) / n_s (same terms as f_mic_v_inv)
.v2_mic_group <- function(z, pg) {
  res <- 0
  for (s in seq_len(pg$S)) {
    r <- z[, s] - pg$beta[, s]
    st <- pg$st[[s]]
    if (st$type == "D") {
      res <- res + sum(st$d * r^2) / pg$n_s[s]
    } else {
      for (bl in st$blocks) {
        q <- crossprod(bl$Q, r[bl$idx])
        res <- res + sum(bl$d * q^2) / pg$n_s[s]
      }
    }
  }
  res + sum(colSums(z != 0) * log(pg$n_s) / pg$n_s)
}

# Update of B: for every study, b_s = (2 V_s^-1 + rho I)^-1 (2 V_s^-1 beta_s + rho x_s)
.v2_solve_b <- function(pg, x, rho) {
  out <- x
  for (s in seq_len(pg$S)) {
    st <- pg$st[[s]]
    rhs <- pg$c2[, s] + rho * x[, s]
    if (st$type == "D") {
      out[, s] <- rhs / (2 * st$d + rho)
    } else if (length(st$blocks) == 1L) {
      bl <- st$blocks[[1L]]
      out[, s] <- bl$Q %*% (crossprod(bl$Q, rhs) / (2 * bl$d + rho))
    } else {
      for (bl in st$blocks) {
        out[bl$idx, s] <- bl$Q %*% (crossprod(bl$Q, rhs[bl$idx]) / (2 * bl$d + rho))
      }
    }
  }
  out
}


# ADMM of one group --------------------------------------------------------------
#
# Same updates and same rules for rho as .admm(); the stopping thresholds are
# computed on the group (sqrt(m S) tol_abs + tol_rel ...).

.v2_admm_group <- function(pg, alpha, lambda, tol, ctrl, init = NULL) {
  lambda1 <- (1 - alpha) * lambda
  lambda2 <- alpha * lambda
  if (is.null(init)) {
    rho <- ctrl$rho
    z <- matrix(0, pg$m, pg$S)
    u <- z
  } else {
    rho <- init$rho
    z <- init$z
    u <- init$u
  }
  tol_abs <- tol[1]
  tol_rel <- tol[2]
  sq <- sqrt(pg$m * pg$S)
  converged <- FALSE
  iter <- 0L
  for (iter in seq_len(ctrl$max_iter)) {
    z_old <- z
    b <- .v2_solve_b(pg, z - u, rho)
    z <- prox_G21(prox_L21(b + u, lambda2 / rho, pg$w_p), lambda1 / rho, pg$w_g)
    u <- u + b - z
    r_norm <- sqrt(sum((b - z)^2))
    s_norm <- sqrt(sum((rho * (z - z_old))^2))
    u_norm <- sqrt(sum(u^2))
    eps_pri <- sq * tol_abs + tol_rel * max(sqrt(sum(b^2)), sqrt(sum(z^2)))
    eps_dual <- sq * tol_abs + tol_rel * (if (ctrl$dual_scale == "rho_u") rho * u_norm else u_norm)
    if (r_norm < eps_pri && s_norm < eps_dual) {
      converged <- TRUE
      break
    }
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
        u <- u / ctrl$t_inc
      } else if (new_rho == rho / ctrl$t_dec) {
        u <- u * ctrl$t_dec
      } else {
        u <- u * (rho / new_rho)
      }
      rho <- new_rho
    }
  }
  list(z = z, u = u, rho = rho, iterations = iter, converged = converged)
}


# Assignment of the groups to the worker processes ---------------------------------

# Estimated cost of a group: eigen-decompositions (b^3 per block) and iterations
# of the ADMM (b^2 per block and per iteration, m for a study in mode D)
.v2_cost <- function(gd) {
  cst <- 0
  for (s in seq_len(gd$S)) {
    if (gd$mode[s] == "D") {
      cst <- cst + 300 * gd$m
    } else {
      sz <- if (is.null(gd$blocks[[s]])) gd$m else lengths(gd$blocks[[s]])
      cst <- cst + sum(sz^3 + 300 * sz^2)
    }
  }
  cst
}

# Greedy assignment (largest costs first, to the least loaded worker); every
# worker gets its groups in increasing order
.v2_assign <- function(cost, n_workers) {
  load <- numeric(n_workers)
  who <- integer(length(cost))
  for (g in order(cost, decreasing = TRUE)) {
    k <- which.min(load)
    who[g] <- k
    load[k] <- load[k] + cost[g]
  }
  lapply(seq_len(n_workers), function(k) which(who == k))
}


# Functions run by the workers ------------------------------------------------------
#
# Each returns `busy` (seconds of computation) so that the idle time of the
# workers can be measured.

.v2_now <- function() as.numeric(Sys.time())

.v2_w_setup <- function(payload, run_id, n_s, adaptive, alphas, ctrl) {
  t0 <- .v2_now()
  G <- length(payload$ids)
  pgs <- vector("list", G)
  time <- numeric(G)
  for (k in seq_len(G)) {
    t1 <- .v2_now()
    pgs[[k]] <- .v2_prep_group(payload$data[[k]], n_s, adaptive, alphas)
    time[k] <- .v2_now() - t1
  }
  st <- new.env(parent = emptyenv())
  st$ids <- payload$ids
  st$pgs <- pgs
  st$ctrl <- ctrl
  st$alphas <- alphas
  st$lam <- vector("list", length(alphas))         # lambdas of every alpha (decreasing)
  st$ex <- vector("list", length(alphas))          # per alpha: per group, packed states
  st$refz <- list()                                # per refined point: per group, compact z
  st$full <- list()                                # per point: per group, full refined state
  assign(run_id, st, envir = .v2_env)
  list(ids = payload$ids, m = vapply(pgs, `[[`, numeric(1), "m"),
       lmax = do.call(rbind, lapply(pgs, `[[`, "lmax")),
       mic0 = vapply(pgs, `[[`, numeric(1), "mic0"), time = time, busy = .v2_now() - t0)
}

.v2_w_clear <- function(run_id) {
  .v2_clear(run_id)
  list(busy = 0)
}

# Keep, for alpha ai, the states of the positions in keep
.v2_w_prune_alpha <- function(st, prune) {
  if (is.null(prune)) return(invisible(NULL))
  ai <- prune$ai
  if (is.null(st$ex[[ai]])) return(invisible(NULL))
  for (k in seq_along(st$pgs)) {
    st$ex[[ai]][[k]] <- .v2_prune(st$ex[[ai]][[k]], prune$keep, st$pgs[[k]]$m, st$pgs[[k]]$S)
  }
  invisible(NULL)
}

.v2_states_bytes <- function(st) .v2_bytes(st$ex) + .v2_bytes(st$full)

# Path of decreasing lambdas of one group for one alpha, at positions from..to,
# starting from state init (NULL: zero) at position from - 1
.v2_chain <- function(pg, ai, alpha, lam, from, to, tol, ctrl, init = NULL, keep = TRUE) {
  n <- to - from + 1L
  contrib <- rep(pg$mic0, n)
  nonempty <- logical(n)
  iter <- integer(n)
  conv <- rep(TRUE, n)
  admm <- logical(n)
  states <- list()
  spos <- integer(0)
  state <- init
  for (j in seq_len(n)) {
    p <- from + j - 1L
    if (lam[p] < pg$lmax[ai]) {
      f <- .v2_admm_group(pg, alpha, lam[p], tol, ctrl, init = state)
      state <- f[c("z", "u", "rho")]
      contrib[j] <- .v2_mic_group(f$z, pg)
      nonempty[j] <- any(f$z != 0)
      iter[j] <- f$iterations
      conv[j] <- f$converged
      admm[j] <- TRUE
      if (keep) {
        states[[length(states) + 1L]] <- state
        spos <- c(spos, p)
      }
    }
  }
  list(contrib = contrib, nonempty = nonempty, iter = iter, conv = conv, admm = admm,
       states = states, spos = spos, last = state)
}

# Exploration of alpha ai for the groups of this worker
.v2_w_explore <- function(run_id, ai, lam, prune = NULL) {
  t0 <- .v2_now()
  st <- .v2_store(run_id)
  .v2_w_prune_alpha(st, prune)
  st$lam[[ai]] <- lam
  alpha <- st$alphas[ai]
  n <- length(lam)
  G <- length(st$pgs)
  out <- list(contrib = matrix(0, G, n), nonempty = matrix(FALSE, G, n), iter = matrix(0L, G, n),
              conv = matrix(TRUE, G, n), admm = matrix(FALSE, G, n))
  packs <- vector("list", G)
  for (k in seq_len(G)) {
    pg <- st$pgs[[k]]
    ch <- .v2_chain(pg, ai, alpha, lam, 1L, n, st$ctrl$explore, st$ctrl$admm)
    out$contrib[k, ] <- ch$contrib
    out$nonempty[k, ] <- ch$nonempty
    out$iter[k, ] <- ch$iter
    out$conv[k, ] <- ch$conv
    out$admm[k, ] <- ch$admm
    packs[[k]] <- .v2_pack(ch$states, ch$spos, pg$m, pg$S)
  }
  st$ex[[ai]] <- packs
  c(out, list(ids = st$ids, bytes = .v2_states_bytes(st), busy = .v2_now() - t0))
}

.v2_w_prune <- function(run_id, prune) {
  t0 <- .v2_now()
  st <- .v2_store(run_id)
  .v2_w_prune_alpha(st, prune)
  list(bytes = .v2_states_bytes(st), busy = .v2_now() - t0)
}

# Exploration state of local group k at position pos of alpha ai: the stored
# state, or a recomputation from the last stored state before pos (from zero at
# the activation of the group if there is none)
.v2_explore_state <- function(st, k, ai, pos) {
  pk <- st$ex[[ai]][[k]]
  j <- match(pos, pk$pos)
  pg <- st$pgs[[k]]
  if (!is.na(j)) return(list(state = .v2_unpack(pk, j, pg$m, pg$S), recomputed = FALSE))
  before <- which(pk$pos < pos)
  if (length(before)) {
    j0 <- before[which.max(pk$pos[before])]
    init <- .v2_unpack(pk, j0, pg$m, pg$S)
    from <- pk$pos[j0] + 1L
  } else {
    init <- NULL
    from <- 1L
  }
  ch <- .v2_chain(pg, ai, st$alphas[ai], st$lam[[ai]], from, pos, st$ctrl$explore, st$ctrl$admm,
                  init = init, keep = FALSE)
  list(state = ch$last, recomputed = TRUE)
}

# Refinement of a set of points for the groups of this worker. A point is
# list(id, ai, lambda, pos (NA below the grid), prev (id of the previous point of
# an extension, or NULL), keep_full).
.v2_w_refine <- function(run_id, points, prune = NULL) {
  t0 <- .v2_now()
  st <- .v2_store(run_id)
  .v2_w_prune_alpha(st, prune)
  res <- vector("list", length(points))
  for (i in seq_along(points)) {
    t_pt <- .v2_now()
    d <- points[[i]]
    act <- which(vapply(st$pgs, function(pg) d$lambda < pg$lmax[d$ai], logical(1)))
    n <- length(act)
    r <- list(ids = st$ids[act], contrib = numeric(n), sel = logical(n), nsel = integer(n),
              conv = logical(n), iter = integer(n), recomputed = logical(n), cpu = 0)
    zc <- list()
    full <- list()
    for (jj in seq_len(n)) {
      k <- act[jj]
      pg <- st$pgs[[k]]
      if (!is.na(d$pos)) {
        es <- .v2_explore_state(st, k, d$ai, d$pos)
        init <- es$state
        r$recomputed[jj] <- es$recomputed
      } else {
        init <- st$full[[d$prev]][[as.character(st$ids[k])]]
      }
      f <- .v2_admm_group(pg, st$alphas[d$ai], d$lambda, st$ctrl$refine, st$ctrl$admm, init = init)
      r$contrib[jj] <- .v2_mic_group(f$z, pg)
      nz <- rowSums(f$z != 0) > 0
      r$sel[jj] <- any(nz)
      r$nsel[jj] <- sum(nz)
      r$conv[jj] <- f$converged
      r$iter[jj] <- f$iterations
      key <- as.character(st$ids[k])
      if (r$sel[jj]) zc[[key]] <- .v2_zcompact(f$z)
      if (isTRUE(d$keep_full)) full[[key]] <- f[c("z", "u", "rho")]
    }
    st$refz[[d$id]] <- zc
    if (isTRUE(d$keep_full)) st$full[[d$id]] <- full
    r$cpu <- .v2_now() - t_pt
    res[[i]] <- r
  }
  list(res = res, bytes = .v2_states_bytes(st), busy = .v2_now() - t0)
}

# Indices of the nonzero rows (selected variables) of groups at refined points.
# req: list of list(id, group) (group: global index); returns, for every element
# of req held by this worker, list(k = position in req, rows).
.v2_w_support <- function(run_id, req) {
  t0 <- .v2_now()
  st <- .v2_store(run_id)
  out <- list()
  for (k in seq_along(req)) {
    q <- req[[k]]
    if (!(q$group %in% st$ids)) next
    zc <- st$refz[[q$id]][[as.character(q$group)]]
    out[[length(out) + 1L]] <- list(k = k, rows = if (is.null(zc)) integer(0) else zc$rows)
  }
  list(out = out, busy = .v2_now() - t0)
}

# Coefficients of the groups of this worker selected at point id
.v2_w_coef <- function(run_id, id) {
  t0 <- .v2_now()
  st <- .v2_store(run_id)
  zc <- st$refz[[id]]
  ids <- as.integer(names(zc))
  z <- lapply(seq_along(zc), function(j) {
    pg <- st$pgs[[match(ids[j], st$ids)]]
    .v2_zexpand(zc[[j]], pg$m, pg$S)
  })
  list(ids = ids, z = z, busy = .v2_now() - t0)
}


# Execution on the workers (or in the main process) ---------------------------------

# ex: list(cl = cluster or NULL, payload_ids, log = environment for idle times)
# per_worker: NULL (same arguments for every worker) or a list with one element
# per worker, passed as first argument.
.v2_run <- function(ex, step, fun, per_worker = NULL, ...) {
  t0 <- .v2_now()
  res <- if (is.null(ex$cl)) {
    if (is.null(per_worker)) list(fun(...)) else lapply(per_worker, fun, ...)
  } else {
    if (is.null(per_worker)) parallel::clusterCall(ex$cl, fun, ...) else parallel::clusterApply(ex$cl, per_worker, fun, ...)
  }
  wall <- .v2_now() - t0
  busy <- vapply(res, function(r) r$busy, numeric(1))
  ex$log[[step]] <- rbind(ex$log[[step]], c(wall = wall, busy = sum(busy), capacity = wall * length(res)))
  if (!is.null(res[[1]]$bytes)) ex$bytes <- max(ex$bytes, sum(vapply(res, `[[`, numeric(1), "bytes")))
  res
}


# Main function ------------------------------------------------------------------------

# data: output of .v2_data(). lambda_grid: NULL (grid built from the exact
# lambda_max) or a data frame with columns alpha and lambda. cl: an existing
# cluster (used as is; ncores is then ignored) or NULL.
.v2_fit <- function(data, weights = c("adaptive", "standard"), alpha = seq(0.1, 0.9, by = 0.1),
                    nlambda = 30, lambda_min_ratio = 1e-3, lambda_grid = NULL,
                    control = .v2_control(), ncores = 1, cl = NULL) {
  weights <- match.arg(weights)
  adaptive <- weights == "adaptive"
  t_start <- .v2_now()
  timing <- c(cluster = 0, step0 = NA, exploration = NA, refinement = NA, coefficients = NA, total = NA)
  G <- data$G
  m <- data$m
  n_s <- data$n_s
  unit <- sum(log(n_s) / n_s)
  if (!is.null(lambda_grid)) alpha <- unique(lambda_grid$alpha)
  A <- length(alpha)

  # workers
  ex <- new.env(parent = emptyenv())
  ex$log <- list()
  ex$bytes <- 0
  own_cluster <- FALSE
  if (!is.null(cl)) {
    n_workers <- min(length(cl), G)
    ex$cl <- if (n_workers < length(cl)) cl[seq_len(n_workers)] else cl
  } else {
    n_workers <- max(1L, min(as.integer(ncores), G))
    ex$cl <- NULL
    if (n_workers > 1) {
      t0 <- .v2_now()
      ex$cl <- parallel::makePSOCKcluster(n_workers)
      own_cluster <- TRUE
      timing["cluster"] <- .v2_now() - t0
    }
  }
  run_id <- paste0("run", format(t_start, digits = 15), "_", Sys.getpid(), "_", sample.int(1e9, 1))
  on.exit({
    try(.v2_run(ex, "clear", .v2_w_clear, run_id = run_id), silent = TRUE)
    if (own_cluster) try(parallel::stopCluster(ex$cl), silent = TRUE)
  }, add = TRUE)

  # step 0
  t0 <- .v2_now()
  cost <- vapply(data$groups, .v2_cost, numeric(1))
  assign_ids <- .v2_assign(cost, n_workers)
  payloads <- lapply(assign_ids, function(ids) list(ids = ids, data = data$groups[ids]))
  s0 <- .v2_run(ex, "step0", .v2_w_setup, payloads, run_id = run_id, n_s = n_s, adaptive = adaptive,
                alphas = alpha, ctrl = control)
  rm(payloads)
  lmax <- matrix(0, G, A)
  mic0 <- numeric(G)
  t_group0 <- numeric(G)
  for (r in s0) {
    lmax[r$ids, ] <- r$lmax
    mic0[r$ids] <- r$mic0
    t_group0[r$ids] <- r$time
  }
  if (is.null(lambda_grid)) {
    grid <- do.call(rbind, lapply(seq_len(A), function(i) {
      data.frame(alpha = alpha[i], lambda = f_grid_loge(max(lmax[, i]), eps = lambda_min_ratio, npts = nlambda))
    }))
  } else {
    grid <- data.frame(alpha = lambda_grid$alpha, lambda = lambda_grid$lambda)
  }
  ord <- lapply(alpha, function(a) {
    i <- which(grid$alpha == a)
    i[order(grid$lambda[i], decreasing = TRUE)]
  })
  n_a <- lengths(ord)
  timing["step0"] <- .v2_now() - t0

  # step 1: exploration, one alpha at a time
  t0 <- .v2_now()
  approx <- rep(NA_real_, nrow(grid))
  nonempty_pt <- logical(nrow(grid))
  n_active <- integer(nrow(grid))
  nonconv_explore <- 0L
  iter_explore <- 0
  starts <- vector("list", A)
  prune <- NULL
  keep_of <- function(s) {
    if (!is.finite(control$window)) return(NULL)
    sort(unique(unlist(lapply(s, function(i) seq.int(i - control$window, i + control$window)))))
  }
  for (ai in seq_len(A)) {
    lam <- grid$lambda[ord[[ai]]]
    r1 <- .v2_run(ex, "exploration", .v2_w_explore, run_id = run_id, ai = ai, lam = lam, prune = prune)
    contrib <- matrix(0, G, n_a[ai])
    ne <- matrix(FALSE, G, n_a[ai])
    for (r in r1) {
      contrib[r$ids, ] <- r$contrib
      ne[r$ids, ] <- r$nonempty
      nonconv_explore <- nonconv_explore + sum(!r$conv[r$admm])
      iter_explore <- iter_explore + sum(r$iter)
      n_active[ord[[ai]]] <- n_active[ord[[ai]]] + colSums(r$admm)
    }
    a <- colSums(contrib)
    approx[ord[[ai]]] <- a
    nonempty_pt[ord[[ai]]] <- colSums(ne) > 0
    i <- which.min(a)
    s <- c(main = i)
    if (control$rule == "loc" && control$empty_guard && !nonempty_pt[ord[[ai]][i]]) {
      cand <- which(nonempty_pt[ord[[ai]]])
      if (length(cand)) s <- c(s, guard = cand[which.min(a[cand])])
    }
    starts[[ai]] <- s
    keep <- if (control$rule == "loc") keep_of(s) else NULL
    prune <- if (is.null(keep)) NULL else list(ai = ai, keep = keep)
  }
  timing["exploration"] <- .v2_now() - t0

  # step 2: refinement
  t0 <- .v2_now()
  cache <- new.env(parent = emptyenv())
  ex$prune <- prune
  n_recomputed <- 0L
  points_recomputed <- character(0)
  eval_points <- function(descs) {
    descs <- Filter(function(d) is.null(cache[[d$id]]), descs)
    if (!length(descs)) return(invisible(NULL))
    exact <- vapply(descs, function(d) !any(d$lambda < lmax[, d$ai]), logical(1))
    for (d in descs[exact]) {
      cache[[d$id]] <- list(id = d$id, ai = d$ai, lambda = d$lambda, pos = d$pos, MIC = sum(mic0), exact = TRUE,
                            ids = integer(0), contrib = numeric(0), sel = logical(0), nsel = integer(0),
                            nonconv = 0L, iter = 0, cpu = 0, round = rounds)
    }
    todo <- descs[!exact]
    if (!length(todo)) return(invisible(NULL))
    rr <- .v2_run(ex, "refinement", .v2_w_refine, run_id = run_id, points = todo, prune = ex$prune)
    ex$prune <- NULL
    for (i in seq_along(todo)) {
      parts <- lapply(rr, function(x) x$res[[i]])
      ids <- unlist(lapply(parts, `[[`, "ids"))
      o <- order(ids)
      get <- function(f) unlist(lapply(parts, `[[`, f))[o]
      contrib <- get("contrib")
      ids <- ids[o]
      rec <- get("recomputed")
      if (any(rec)) {
        n_recomputed <<- n_recomputed + sum(rec)
        points_recomputed <<- c(points_recomputed, todo[[i]]$id)
      }
      d <- todo[[i]]
      cache[[d$id]] <- list(id = d$id, ai = d$ai, lambda = d$lambda, pos = d$pos,
                            MIC = sum(mic0) + sum(contrib - mic0[ids]), exact = FALSE, ids = ids,
                            contrib = contrib, sel = get("sel"), nsel = get("nsel"),
                            nonconv = sum(!get("conv")), iter = sum(get("iter")),
                            cpu = sum(vapply(parts, `[[`, numeric(1), "cpu")), round = rounds)
    }
    invisible(NULL)
  }
  desc_grid <- function(ai, pos) {
    p <- ord[[ai]][pos]
    list(id = paste0("p", p), ai = ai, lambda = grid$lambda[p], pos = pos, prev = NULL,
         keep_full = pos == n_a[ai])
  }
  mic_of <- function(ai, pos) cache[[paste0("p", ord[[ai]][pos])]]$MIC
  grid_ids <- function(rpos) {
    unlist(lapply(seq_len(A), function(ai) if (length(rpos[[ai]])) paste0("p", ord[[ai]][rpos[[ai]]])))
  }
  rounds <- 0L
  n_guard <- 0L
  ext <- data.frame(alpha = numeric(0), steps = integer(0), improved = integer(0))
  ext_ids <- character(0)
  srch <- list()
  screening <- NULL
  if (control$rule == "all") {
    descs <- lapply(order(seq_len(nrow(grid))), function(p) {
      ai <- match(grid$alpha[p], alpha)
      desc_grid(ai, match(p, ord[[ai]]))
    })
    rounds <- 1L
    eval_points(descs)
    ids <- paste0("p", seq_len(nrow(grid)))
    main_ids <- ids
  } else {
    # searches of one alpha (main, and the second search of the safeguard)
    make_srch <- function(ai) {
      out <- list()
      for (k in names(starts[[ai]])) {
        i <- starts[[ai]][[k]]
        out[[length(out) + 1L]] <- list(ai = ai, kind = k, start = i, rpos = integer(0),
                                        want = intersect((i - 1L):(i + 2L), seq_len(n_a[ai])))
        if (k == "guard") n_guard <<- n_guard + 1L
      }
      out
    }
    # rounds of refinement until no search asks for a new point
    run_rounds <- function(srch) {
      repeat {
        req <- list()
        for (s in srch) for (pos in setdiff(s$want, s$rpos)) {
          d <- desc_grid(s$ai, pos)
          if (is.null(req[[d$id]])) req[[d$id]] <- d
        }
        if (!length(req)) break
        rounds <<- rounds + 1L
        eval_points(unname(req))
        for (k in seq_along(srch)) {
          s <- srch[[k]]
          s$rpos <- sort(union(s$rpos, s$want))
          mics <- vapply(s$rpos, function(q) mic_of(s$ai, q), numeric(1))
          b <- s$rpos[which.min(mics)]
          lo <- min(s$rpos)
          hi <- max(s$rpos)
          s$want <- c(if (b == lo && lo > 1L) lo - 1L, if (b == hi && hi < n_a[s$ai]) hi + 1L)
          srch[[k]] <- s
        }
      }
      srch
    }
    screening <- NULL
    if (!isTRUE(control$alpha_screening)) {
      srch <- run_rounds(unlist(lapply(seq_len(A), make_srch), recursive = FALSE))
    } else {
      # values of alpha refined one at a time, by increasing best approximate MIC
      a_best <- vapply(seq_len(A), function(ai) min(approx[ord[[ai]]]), numeric(1))
      a_order <- order(a_best)
      screening <- data.frame(alpha = alpha[a_order], approx_best = a_best[a_order], rank = seq_len(A),
                              refined = FALSE, best_refined_before = NA_real_, e_before = NA_real_,
                              margin_before = NA_real_)
      best_ref <- Inf
      e_max <- 0
      for (k in seq_len(A)) {
        ai <- a_order[k]
        if (k > 1L) {
          margin <- max(1, control$screening_factor * e_max)
          screening$best_refined_before[k] <- best_ref
          screening$e_before[k] <- e_max
          screening$margin_before[k] <- margin
          if (a_best[ai] - margin * unit >= best_ref) break
        }
        s_ai <- run_rounds(make_srch(ai))
        srch <- c(srch, s_ai)
        screening$refined[k] <- TRUE
        pos <- sort(unique(unlist(lapply(s_ai, `[[`, "rpos"))))
        p <- ord[[ai]][pos]
        mic_r <- vapply(paste0("p", p), function(id) cache[[id]]$MIC, numeric(1))
        best_ref <- min(best_ref, mic_r)
        e_max <- max(e_max, abs(mic_r - approx[p]) / unit)
      }
    }
    rpos <- lapply(seq_len(A), function(ai) sort(unique(unlist(lapply(srch, function(s) if (s$ai == ai) s$rpos)))))
    # extension below the smallest lambda of the grid
    done_ext <- rep(FALSE, A)
    repeat {
      best_all <- min(vapply(c(grid_ids(rpos), ext_ids), function(k) cache[[k]]$MIC, numeric(1)))
      trig <- which(!done_ext & vapply(seq_len(A), function(ai) {
        pos <- rpos[[ai]]
        if (!length(pos)) return(FALSE)
        mics <- vapply(pos, function(q) mic_of(ai, q), numeric(1))
        n_a[ai] > 1L && pos[which.min(mics)] == n_a[ai] && min(mics) <= best_all + unit
      }, logical(1)))
      if (!length(trig)) break
      done_ext[trig] <- TRUE
      cur <- lapply(trig, function(ai) {
        pl <- grid$lambda[ord[[ai]][n_a[ai]]]
        list(ai = ai, prev = paste0("p", ord[[ai]][n_a[ai]]), lambda = pl,
             ratio = pl / grid$lambda[ord[[ai]][n_a[ai] - 1L]],
             best = min(vapply(rpos[[ai]], function(q) mic_of(ai, q), numeric(1))), steps = 0L, improved = 0L, go = TRUE)
      })
      for (k in seq_len(control$max_ext)) {
        go <- which(vapply(cur, `[[`, logical(1), "go"))
        if (!length(go)) break
        rounds <- rounds + 1L
        descs <- lapply(go, function(j) {
          x <- cur[[j]]
          list(id = sprintf("x%d_%d", x$ai, k), ai = x$ai, lambda = x$lambda * x$ratio, pos = NA_integer_,
               prev = x$prev, keep_full = TRUE)
        })
        eval_points(descs)
        for (jj in seq_along(go)) {
          j <- go[jj]
          d <- descs[[jj]]
          ext_ids <- c(ext_ids, d$id)
          cur[[j]]$steps <- k
          cur[[j]]$lambda <- d$lambda
          cur[[j]]$prev <- d$id
          mic <- cache[[d$id]]$MIC
          if (mic < cur[[j]]$best) {
            cur[[j]]$best <- mic
            cur[[j]]$improved <- k
          } else {
            cur[[j]]$go <- FALSE
          }
        }
      }
      ext <- rbind(ext, data.frame(alpha = alpha[vapply(cur, `[[`, numeric(1), "ai")],
                                   steps = vapply(cur, `[[`, integer(1), "steps"),
                                   improved = vapply(cur, `[[`, integer(1), "improved")))
    }
    ids <- c(grid_ids(rpos), ext_ids)
    main_ids <- grid_ids(lapply(seq_len(A), function(ai) {
      sort(unique(unlist(lapply(srch, function(s) if (s$ai == ai && s$kind == "main") s$rpos))))
    }))
  }
  pts <- lapply(ids, function(k) cache[[k]])
  mics <- vapply(pts, `[[`, numeric(1), "MIC")
  best <- pts[[which.min(mics)]]
  near <- pts[mics <= min(mics) + unit]
  sel_of <- function(pt) pt$ids[pt$sel]
  best_groups <- sel_of(best)
  uncertain <- setdiff(sort(unique(unlist(lapply(near, sel_of)))), best_groups)
  timing["refinement"] <- .v2_now() - t0

  # coefficients of the retained model
  t0 <- .v2_now()
  beta <- lapply(m, function(k) matrix(0, k, data$S))
  if (!best$exact) {
    rc <- .v2_run(ex, "coefficients", .v2_w_coef, run_id = run_id, id = best$id)
    for (r in rc) for (j in seq_along(r$ids)) beta[[r$ids[j]]] <- r$z[[j]]
  }
  names(beta) <- data$group_names
  for (g in seq_len(G)) dimnames(beta[[g]]) <- dimnames(data$groups[[g]]$beta)
  timing["coefficients"] <- .v2_now() - t0

  # combination diagnostic (indicative): best version of every group among the
  # refined points, against the retained model
  cmat <- matrix(mic0, G, length(pts))
  smat <- matrix(FALSE, G, length(pts))
  for (j in seq_along(pts)) {
    cmat[pts[[j]]$ids, j] <- pts[[j]]$contrib
    smat[pts[[j]]$ids, j] <- pts[[j]]$sel
  }
  jb <- which.min(mics)
  jmin <- apply(cmat, 1, which.min)
  combo <- sum(cmat[cbind(seq_len(G), jmin)])

  # stability of the selection of the groups
  # 1. models within one unit of the best MIC: groups whose status differs from
  #    the retained model
  near_rows <- lapply(setdiff(which(mics <= min(mics) + unit), jb), function(j) {
    g <- which(smat[, j] != smat[, jb])
    if (!length(g)) return(NULL)
    data.frame(group = g, point = pts[[j]]$id, selected_retained = smat[g, jb], selected_elsewhere = smat[g, j],
               gap_units = (mics[j] - mics[jb]) / unit)
  })
  near_tab <- do.call(rbind, near_rows)
  if (is.null(near_tab)) {
    near_tab <- data.frame(group = integer(0), point = character(0), selected_retained = logical(0),
                           selected_elsewhere = logical(0), gap_units = numeric(0))
  }
  # 2. best individual version of every group among the refined points (strictly
  #    better than its version in the retained model): status, or only the
  #    selected variables, different
  jind <- ifelse(cmat[cbind(seq_len(G), jmin)] < cmat[, jb], jmin, jb)
  other <- which(jind != jb & (smat[cbind(seq_len(G), jind)] | smat[, jb]))
  ind_tab <- data.frame(group = other, point = vapply(jind[other], function(j) pts[[j]]$id, character(1)),
                        selected_retained = smat[cbind(other, rep(jb, length(other)))],
                        selected_elsewhere = smat[cbind(other, jind[other])],
                        variables_differ = rep(NA, length(other)), gap_units = (cmat[cbind(other, jind[other])] - cmat[other, jb]) / unit)
  both <- which(ind_tab$selected_retained & ind_tab$selected_elsewhere)
  if (length(both)) {
    req <- c(lapply(both, function(k) list(id = best$id, group = ind_tab$group[k])),
             lapply(both, function(k) list(id = ind_tab$point[k], group = ind_tab$group[k])))
    rs <- .v2_run(ex, "support", .v2_w_support, run_id = run_id, req = req)
    rows_of <- vector("list", length(req))
    for (r in rs) for (o in r$out) rows_of[o$k] <- list(o$rows)
    nb <- length(both)
    ind_tab$variables_differ[both] <- vapply(seq_len(nb), function(k) !identical(rows_of[[k]], rows_of[[nb + k]]),
                                             logical(1))
  }
  ind_tab$variables_differ[ind_tab$selected_retained != ind_tab$selected_elsewhere] <- TRUE

  # outputs
  offs <- c(0, cumsum(m))[seq_len(G)]
  sv <- do.call(rbind, lapply(best_groups, function(g) {
    r <- which(rowSums(beta[[g]] != 0) > 0)
    if (!length(r)) return(NULL)
    data.frame(group = g, variable = r, index = offs[g] + r)
  }))
  if (is.null(sv)) sv <- data.frame(group = integer(0), variable = integer(0), index = numeric(0))
  path <- grid
  path$position <- 0L
  for (ai in seq_len(A)) path$position[ord[[ai]]] <- seq_len(n_a[ai])
  path$MIC_explore <- approx
  path$nonempty_explore <- nonempty_pt
  path$n_active <- n_active
  refined <- do.call(rbind, lapply(pts, function(pt) {
    data.frame(id = pt$id, alpha = alpha[pt$ai], lambda = pt$lambda, index = if (is.na(pt$pos)) NA_integer_ else ord[[pt$ai]][pt$pos],
               MIC = pt$MIC, exact = pt$exact, n_groups = sum(pt$sel), n_variables = sum(pt$nsel),
               nonconv = pt$nonconv, stringsAsFactors = FALSE)
  }))
  # cost of the refinement, point by point (group fits, ADMM iterations, CPU time
  # summed over the processes, round)
  refine_cost <- do.call(rbind, lapply(pts, function(pt) {
    data.frame(id = pt$id, alpha = alpha[pt$ai], round = pt$round, n_fits = length(pt$ids),
               nonconv = pt$nonconv, iterations = pt$iter, cpu = pt$cpu,
               n_groups = sum(pt$sel), n_variables = sum(pt$nsel), stringsAsFactors = FALSE)
  }))
  idle <- do.call(rbind, lapply(names(ex$log), function(s) {
    x <- ex$log[[s]]
    data.frame(step = s, calls = nrow(x), wall = sum(x[, "wall"]), busy = sum(x[, "busy"]),
               capacity = sum(x[, "capacity"]), idle_share = 1 - sum(x[, "busy"]) / max(1e-12, sum(x[, "capacity"])))
  }))
  timing["total"] <- .v2_now() - t_start
  list(alpha = alpha[best$ai], lambda = best$lambda,
       best_index = if (is.na(best$pos)) NA_integer_ else ord[[best$ai]][best$pos], best_id = best$id,
       MIC = best$MIC, beta = beta, selected_groups = as.integer(best_groups), selected_variables = sv,
       uncertain_groups = as.integer(uncertain), path = path, refined = refined, lambda_max = lmax, mic0 = mic0,
       unit = unit, stability = list(near = near_tab, individual = ind_tab),
       diagnostics = list(
         nonconv_explore = nonconv_explore, iterations_explore = iter_explore,
         nonconv_refine = sum(vapply(pts, `[[`, numeric(1), "nonconv")),
         n_points_refined = sum(!vapply(pts, `[[`, logical(1), "exact")),
         n_points_exact = sum(vapply(pts, `[[`, logical(1), "exact")), rounds = rounds,
         n_empty_guard = n_guard, empty_guard_used = control$rule == "loc" && !(best$id %in% c(main_ids, ext_ids)),
         starts = starts, extensions = ext, n_recomputed = n_recomputed,
         points_recomputed = unique(points_recomputed), states_peak_bytes = ex$bytes,
         combination_gap = (best$MIC - combo) / unit,
         combination_groups_changed = which(smat[cbind(seq_len(G), jmin)] != smat[, jb]),
         refine_cost = refine_cost, alpha_screening = screening,
         idle = idle, n_workers = n_workers, assignment = assign_ids, time_group_step0 = t_group0),
       timing = timing, control = control, weights = weights)
}
