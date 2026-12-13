# Full application of Sugier et al. (2025) with the new engine (step 6):
#   1. preset "paper": must reproduce Table 6 exactly (same genes, same numbers
#      of selected SNPs as paper/application/results_mpsg/);
#   2. provisional default settings (two-step, warm starts, KKT lambda_max):
#      results reported for information only (first look before experiment E1).
#
# Usage (from the repository root, after installing the package):
#   Rscript dev/verification/engine_table6.R
# Number of cores: environment variable MPSG_NCPU (default: all cores but one).

library(MPSG)
E <- asNamespace("MPSG")
dir <- "paper/application"
load(file.path(dir, "summary_stat_application_gaussian_prior.RData"))
load(file.path(dir, "info_annot_data_BC_TC.RData"))
G <- length(genes)
ncpu <- as.integer(Sys.getenv("MPSG_NCPU", max(1, parallel::detectCores() - 1)))

# Inputs built as in paper/application/script_metapsg_BC_TC.r
sumstat <- vector("list", G)
for (g in seq_len(G)) {
  ids <- which(annoted_gene == genes[g]); mg <- length(ids)
  s <- SUMSTAT_bglm_gaussian[[g]]
  covar <- array(0, c(mg, mg, 2)); covar[, , 1] <- s$sigmah1; covar[, , 2] <- s$sigmah2
  ci <- tryCatch(suppressWarnings(MPSG:::f_cpp_inv_var(covar = covar)), error = function(e) NULL)
  if (is.null(ci)) {
    for (k in 1:2) covar[, , k] <- covar[, , k] + 0.01 * diag(diag(covar[, , k]))
    ci <- MPSG:::f_cpp_inv_var(covar = covar)
  }
  beta <- cbind(s$betah1, s$betah2)
  rownames(beta) <- annoted_snp[ids, ]
  sumstat[[g]] <- list(beta = beta, cov_inv = ci)
}
names(sumstat) <- genes

n_sel <- function(b) sum(rowSums(b^2) > 0)
selected <- function(beta) beta[vapply(beta, function(b) any(b != 0), logical(1))]
lines <- sprintf("%d genes, %d SNPs, %d cores", G, length(annoted_gene), ncpu)

for (wt in c("adaptive", "standard")) {
  ref_file <- file.path(dir, "results_mpsg", if (wt == "adaptive") "RESULTS_MetaPSG_Best_Model_adaptive_weights.RData" else "RESULTS_MetaPSG_Best_Model.RData")
  e <- new.env(); load(ref_file, envir = e); ref <- e$metapsg_pleiotropic_genes

  fits <- list(paper = E$.mpsg_engine(sumstat, n_s, alpha = seq(0.1, 0.9, 0.1), nlambda = 30,
                                      lambda_min_ratio = 1e-3, weights = wt, ncores = ncpu,
                                      control = E$.engine_control(preset = "paper")),
               default = E$.mpsg_engine(sumstat, n_s, alpha = seq(0.1, 0.9, 0.1), nlambda = 30,
                                        lambda_min_ratio = 1e-3, weights = wt, ncores = ncpu,
                                        control = E$.engine_control()))
  for (nm in names(fits)) {
    f <- fits[[nm]]
    sel <- selected(f$beta)
    common <- intersect(names(sel), names(ref))
    out <- c(sprintf("== %s weights, settings '%s' ==", wt, nm),
             sprintf("time (min): total %.1f | lambda_max %.1f | exploration %.1f | refinement %.1f",
                     f$timing["total"] / 60, f$timing["lambda_max"] / 60,
                     f$timing["exploration"] / 60, f$timing["refinement"] / 60),
             sprintf("iterations: exploration %d | refinement %d | models refined %d",
                     sum(f$path$iterations), sum(f$path$iterations_refined, na.rm = TRUE), sum(f$path$refined)),
             sprintf("best model: alpha = %s, lambda = %s, MIC = %s",
                     f$alpha, signif(f$lambda, 8), signif(f$MIC, 8)),
             sprintf("genes selected: %d (Table 6: %d)", length(sel), length(ref)),
             sprintf("same genes as Table 6: %s", setequal(names(sel), names(ref))),
             sprintf("same number of selected SNPs per gene: %s",
                     length(common) == length(ref) && length(common) == length(sel) &&
                       all(vapply(common, function(g) n_sel(sel[[g]]) == n_sel(ref[[g]]), logical(1)))),
             if (length(common)) sprintf("max |beta - beta_Table6| over common genes: %.3g",
                     max(vapply(common, function(g) max(abs(unname(sel[[g]]) - unname(ref[[g]]))), numeric(1)))),
             "genes (selected SNPs / Table 6):",
             paste0("  ", vapply(union(names(sel), names(ref)), function(g)
               sprintf("%-8s %4s / %4s", g, if (g %in% names(sel)) n_sel(sel[[g]]) else "-",
                       if (g %in% names(ref)) n_sel(ref[[g]]) else "-"), character(1))),
             "")
    cat(out, sep = "\n")
    lines <- c(lines, "", out)
  }
}
writeLines(lines, "dev/verification/engine_table6_results.txt")
cat("Summary written to dev/verification/engine_table6_results.txt\n")
