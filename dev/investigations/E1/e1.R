# Experiment E1 (dev/DECISIONS.md, decisions 15, 20 to 22): precision and
# computation time of the engine settings on the full application data.
#
# For each type of weights:
#   1. reference: near-exact solution on the whole grid (exact lambda_max,
#      alpha = 0.1..0.9, 30 lambda values, tolerance 1e-7 / 1e-6, warm starts);
#   2. check of the reference: the selected model and its two neighbours on the
#      lambda grid are recomputed from scratch at 1e-9 / 1e-8;
#   3. every setting below is run on the SAME grid as the reference, so that
#      differences only come from the precision of the computation;
#   4. preset "paper" is also run on its own grid (rule of the paper), for the
#      computation time and the published results.
#
# Usage (from the repository root, package installed, machine otherwise idle):
#   Rscript dev/investigations/E1/e1.R
# Environment variables: MPSG_NCPU (default: all cores but one);
#   MPSG_E1_GENES (number of genes, for a quick test only; default: all).

library(MPSG)
E <- asNamespace("MPSG")
out_dir <- "dev/investigations/E1"
ncpu <- as.integer(Sys.getenv("MPSG_NCPU", max(1, parallel::detectCores() - 1)))
n_genes <- as.integer(Sys.getenv("MPSG_E1_GENES", "0"))

# Data, built as in paper/application/script_metapsg_BC_TC.r -----------------
dir <- "paper/application"
load(file.path(dir, "summary_stat_application_gaussian_prior.RData"))
load(file.path(dir, "info_annot_data_BC_TC.RData"))
G <- if (n_genes > 0) n_genes else length(genes)
sumstat <- vector("list", G)
for (g in seq_len(G)) {
  ids <- which(annoted_gene == genes[g]); mg <- length(ids)
  s <- SUMSTAT_bglm_gaussian[[g]]
  covar <- array(0, c(mg, mg, 2)); covar[, , 1] <- s$sigmah1; covar[, , 2] <- s$sigmah2
  ci <- tryCatch(suppressWarnings(f_cpp_inv_var(covar = covar)), error = function(e) NULL)
  if (is.null(ci)) {
    for (k in 1:2) covar[, , k] <- covar[, , k] + 0.01 * diag(diag(covar[, , k]))
    ci <- f_cpp_inv_var(covar = covar)
  }
  beta <- cbind(s$betah1, s$betah2); rownames(beta) <- annoted_snp[ids, ]
  sumstat[[g]] <- list(beta = beta, cov_inv = ci)
}
names(sumstat) <- genes[seq_len(G)]
alpha <- seq(0.1, 0.9, 0.1); nlambda <- 30; ratio <- 1e-3

supp <- function(B) unlist(lapply(B, function(x) rowSums(x^2) > 0))
genes_sel <- function(B) names(B)[vapply(B, function(x) any(x != 0), logical(1))]
log_line <- function(...) { cat(format(Sys.time(), "%H:%M:%S"), ..., "\n"); flush.console() }

settings <- list(
  "paper (same grid)"     = E$mpsg_control(preset = "paper"),
  "single 1e-4 warm"      = E$mpsg_control(strategy = "single", tol_abs = 1e-4, tol_rel = 1e-3),
  "single 1e-5 warm"      = E$mpsg_control(strategy = "single", tol_abs = 1e-5, tol_rel = 1e-4),
  "two_step 1e-4 sf10"    = E$mpsg_control(tol_abs = 1e-4, tol_rel = 1e-3, screen_factor = 10),
  "two_step 1e-4 sf100"   = E$mpsg_control(tol_abs = 1e-4, tol_rel = 1e-3, screen_factor = 100),
  "two_step 1e-4 sf1000"  = E$mpsg_control(tol_abs = 1e-4, tol_rel = 1e-3, screen_factor = 1000),
  "two_step 1e-5 sf10"    = E$mpsg_control(tol_abs = 1e-5, tol_rel = 1e-4, screen_factor = 10),
  "two_step 1e-5 sf100"   = E$mpsg_control(tol_abs = 1e-5, tol_rel = 1e-4, screen_factor = 100),
  "two_step 1e-5 sf1000"  = E$mpsg_control(tol_abs = 1e-5, tol_rel = 1e-4, screen_factor = 1000))

results <- NULL
checks <- NULL
log_line(sprintf("%d genes, %d SNPs, %d cores", G, sum(vapply(sumstat, function(x) nrow(x$beta), 1L)), ncpu))

for (wt in c("adaptive", "standard")) {
  # 1. reference ---------------------------------------------------------------
  log_line("reference,", wt, "weights...")
  ref <- E$.mpsg_engine(sumstat, n_s, alpha = alpha, nlambda = nlambda, lambda_min_ratio = ratio,
                        weights = wt, ncores = ncpu, keep_path = TRUE,
                        control = E$mpsg_control(strategy = "single", warm_start = TRUE,
                                                 tol_abs = 1e-7, tol_rel = 1e-6, max_iter = 1e5))
  saveRDS(ref, file.path(out_dir, sprintf("reference_%s.rds", wt)))
  grid <- ref$path[, c("alpha", "lambda")]
  log_line(sprintf("reference done in %.1f min, %d models not converged",
                   ref$timing["total"] / 60, sum(!ref$path$converged)))

  # 2. check of the reference: best model and its neighbours, from scratch, 1e-9
  d <- E$.engine_data(sumstat, n_s)
  w <- list(w_p = lapply(d$beta, E$f_weight_p_per_group, adaptive = wt == "adaptive"),
            w_g = lapply(d$beta, E$f_weight_g_per_group, adaptive = wt == "adaptive"))
  same_alpha <- which(grid$alpha == ref$alpha)
  pos <- match(ref$best_index, same_alpha)
  idx <- same_alpha[intersect(seq_len(length(same_alpha)), pos + (-1:1))]
  # (MPSG::: so that the function also works on the workers of a socket cluster)
  chk <- E$.par_run(lapply(idx, function(i) i), function(i, sh) {
    f <- MPSG:::.admm(sh$d, sh$grid$alpha[i], sh$grid$lambda[i], sh$w$w_p, sh$w$w_g, 1e-9, 1e-8,
                      MPSG:::mpsg_control(strategy = "single", max_iter = 1e6))
    f$MIC <- MPSG:::.mic(f$z, sh$d, "inverse_variance")
    f
  }, list(d = d, w = w, grid = grid), ncpu)
  for (k in seq_along(idx)) {
    i <- idx[k]
    checks <- rbind(checks, data.frame(
      weights = wt, model = i, alpha = grid$alpha[i], lambda = grid$lambda[i],
      selected_by_reference = i == ref$best_index,
      MIC_ref = ref$path$MIC[i], MIC_1e9 = chk[[k]]$MIC, converged_1e9 = chk[[k]]$converged,
      SNPs_different = sum(supp(chk[[k]]$z) != supp(ref$path_beta[[i]])),
      max_abs_dbeta = max(abs(unlist(chk[[k]]$z) - unlist(ref$path_beta[[i]])))))
  }
  log_line("check of the reference done")
  ref_supp <- supp(ref$beta)
  ref_genes <- genes_sel(ref$beta)

  # 3. settings on the reference grid; 4. paper on its own grid ---------------
  runs <- c(lapply(names(settings), function(nm) list(name = nm, ctrl = settings[[nm]], grid = grid)),
            list(list(name = "paper (own grid)", ctrl = E$mpsg_control(preset = "paper"), grid = NULL)))
  for (r in runs) {
    log_line(wt, "-", r$name, "...")
    f <- E$.mpsg_engine(sumstat, n_s, alpha = alpha, nlambda = nlambda, lambda_min_ratio = ratio,
                        weights = wt, ncores = ncpu, control = r$ctrl, lambda_grid = r$grid,
                        keep_path = !is.null(r$grid))
    same_grid <- !is.null(r$grid)
    grid_errors <- if (same_grid) sum(vapply(seq_len(nrow(grid)), function(i)
      sum(supp(f$path_beta[[i]]) != supp(ref$path_beta[[i]])), numeric(1))) else NA
    g_sel <- genes_sel(f$beta)
    results <- rbind(results, data.frame(
      weights = wt, setting = r$name,
      time_min = f$timing["total"] / 60,
      time_explore_min = f$timing["exploration"] / 60,
      time_refine_min = f$timing["refinement"] / 60,
      iter_explore = sum(f$path$iterations),
      iter_refine = sum(f$path$iterations_refined, na.rm = TRUE),
      models_refined = sum(f$path$refined),
      alpha = f$alpha, lambda = f$lambda, MIC = f$MIC,
      same_model_as_reference = if (same_grid) f$best_index == ref$best_index else NA,
      n_genes = length(g_sel), n_SNPs = sum(supp(f$beta)),
      genes_missing = paste(setdiff(ref_genes, g_sel), collapse = " "),
      genes_extra = paste(setdiff(g_sel, ref_genes), collapse = " "),
      SNPs_different_best = if (same_grid) sum(supp(f$beta) != ref_supp) else NA,
      max_abs_dbeta_best = if (same_grid) max(abs(unlist(f$beta) - unlist(ref$beta))) else NA,
      SNPs_misclassified_grid_pass1 = grid_errors,
      row.names = NULL))
    write.csv(results, file.path(out_dir, "e1_results.csv"), row.names = FALSE)
    log_line(sprintf("  %.1f min", f$timing["total"] / 60))
  }
  results <- rbind(results, data.frame(
    weights = wt, setting = "REFERENCE (1e-7)", time_min = ref$timing["total"] / 60,
    time_explore_min = ref$timing["exploration"] / 60, time_refine_min = 0,
    iter_explore = sum(ref$path$iterations), iter_refine = 0, models_refined = 0,
    alpha = ref$alpha, lambda = ref$lambda, MIC = ref$MIC, same_model_as_reference = TRUE,
    n_genes = length(ref_genes), n_SNPs = sum(ref_supp), genes_missing = "", genes_extra = "",
    SNPs_different_best = 0, max_abs_dbeta_best = 0, SNPs_misclassified_grid_pass1 = 0,
    row.names = NULL))
  write.csv(results, file.path(out_dir, "e1_results.csv"), row.names = FALSE)
  write.csv(checks, file.path(out_dir, "e1_reference_check.csv"), row.names = FALSE)
  # genes and SNPs of the reference model
  sel <- ref$beta[ref_genes]
  write.csv(data.frame(gene = names(sel), n_SNPs = vapply(sel, function(x) sum(rowSums(x^2) > 0), numeric(1))),
            file.path(out_dir, sprintf("reference_model_%s.csv", wt)), row.names = FALSE)
}
log_line("E1 finished")
