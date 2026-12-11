# Group-wise engine (v2): storage of the worker processes and compact states
#
# Each worker process (or the main process when ncores = 1) keeps, for the groups
# it was given, the prepared data of step 0 and the states of the exploration.
# They live in .v2_env, one entry per run, and are freed at the end of the run.
#
# A state of the ADMM of one group at one point is (z, u, rho). It is stored in a
# compact form: u in full, z without its zero rows. The states of one group and
# one alpha are packed together (one array per group):
#   pos : positions of the stored points (1 = largest lambda of the alpha)
#   rho : rho of each point
#   u   : matrix m x (S * k), the u of the k points side by side
#   zn  : number of nonzero rows of z at each point
#   zr  : indices of these rows, point after point
#   zv  : values of these rows (sum(zn) x S)
# Unpacking a state gives back exactly the same z, u and rho (the zero rows of z
# are exact zeros), so that a computation restarted from a stored state gives
# the same result as the original one.
#' @noRd
NULL

.v2_env <- new.env(parent = emptyenv())

.v2_store <- function(run_id) {
  s <- .v2_env[[run_id]]
  if (is.null(s)) stop("Internal error: no data for this computation in this process.")
  s
}

.v2_clear <- function(run_id) {
  if (exists(run_id, envir = .v2_env, inherits = FALSE)) rm(list = run_id, envir = .v2_env)
  invisible(NULL)
}

# Pack a list of states (each list(z, u, rho)) observed at positions pos
.v2_pack <- function(states, pos, m, S) {
  k <- length(states)
  if (k == 0L) {
    return(list(pos = integer(0), rho = numeric(0), u = matrix(0, m, 0), zn = integer(0),
                zr = integer(0), zv = matrix(0, 0, S)))
  }
  rows <- lapply(states, function(st) which(rowSums(st$z != 0) > 0))
  zv <- do.call(rbind, lapply(seq_len(k), function(j) states[[j]]$z[rows[[j]], , drop = FALSE]))
  if (is.null(zv)) zv <- matrix(0, 0, S)
  list(pos = as.integer(pos), rho = vapply(states, `[[`, numeric(1), "rho"),
       u = matrix(unlist(lapply(states, `[[`, "u"), use.names = FALSE), m, S * k),
       zn = lengths(rows), zr = as.integer(unlist(rows, use.names = FALSE)), zv = zv)
}

# State of the j-th stored point
.v2_unpack <- function(pk, j, m, S) {
  z <- matrix(0, m, S)
  if (pk$zn[j] > 0L) {
    off <- sum(pk$zn[seq_len(j - 1L)])
    i <- off + seq_len(pk$zn[j])
    z[pk$zr[i], ] <- pk$zv[i, , drop = FALSE]
  }
  list(z = z, u = pk$u[, (j - 1L) * S + seq_len(S), drop = FALSE], rho = pk$rho[j])
}

# Keep only the stored points whose position is in keep
.v2_prune <- function(pk, keep, m, S) {
  j <- which(pk$pos %in% keep)
  if (length(j) == length(pk$pos)) return(pk)
  states <- lapply(j, function(jj) .v2_unpack(pk, jj, m, S))
  .v2_pack(states, pk$pos[j], m, S)
}

# Compact z only (refined solutions kept for the coefficients of the model)
.v2_zcompact <- function(z) {
  r <- which(rowSums(z != 0) > 0)
  list(rows = r, values = z[r, , drop = FALSE])
}

.v2_zexpand <- function(zc, m, S) {
  z <- matrix(0, m, S)
  if (length(zc$rows)) z[zc$rows, ] <- zc$values
  z
}

.v2_bytes <- function(x) as.numeric(utils::object.size(x))
