# Ad hoc post-selection filter applied to the genes retained by MPSG-W
# (breast and thyroid cancer application, Table 6 of Sugier et al. 2025).
#
# Run from the root of the repository:
#   Rscript paper/application/script_adhoc_BC_TC.R
#
# Base R only. Study 1 = breast cancer, study 2 = thyroid cancer.

options(width = 150)
app_dir <- "paper/application"
if (!file.exists(file.path(app_dir, "adhoc_filter.R"))) {
  stop("Run this script from the root of the repository")
}
source(file.path(app_dir, "adhoc_filter.R"))

# Summary statistics (SUMSTAT_bglm_gaussian: one element per gene, in the order of `genes`)
load(file.path(app_dir, "summary_stat_application_gaussian_prior.RData"))
# Annotation (genes, annoted_gene, annoted_snp, n_s, ...)
load(file.path(app_dir, "info_annot_data_BC_TC.RData"))
# Genes retained by MPSG with adaptive weights (metapsg_pleiotropic_genes, named list)
load(file.path(app_dir, "results_mpsg", "RESULTS_MetaPSG_Best_Model_adaptive_weights.RData"))

# Inputs in the format of the scripts of the paper (as in script_metapsg_BC_TC.r)
sumstat <- list()
for (g in seq_along(genes)) {
  selected_ids <- which(annoted_gene == genes[g])
  mg <- length(selected_ids)
  sumstat[[g]] <- list(beta = array(NA, dim = c(mg, 2)), covar = array(0, dim = c(mg, mg, 2)))
  sumstat[[g]]$beta[, 1] <- SUMSTAT_bglm_gaussian[[g]]$betah1
  sumstat[[g]]$beta[, 2] <- SUMSTAT_bglm_gaussian[[g]]$betah2
  rownames(sumstat[[g]]$beta) <- annoted_snp[selected_ids, ]
  sumstat[[g]]$covar[, , 1] <- SUMSTAT_bglm_gaussian[[g]]$sigmah1
  sumstat[[g]]$covar[, , 2] <- SUMSTAT_bglm_gaussian[[g]]$sigmah2
}
names(sumstat) <- genes

# As in script_metapsg_BC_TC.r: when a covariance matrix cannot be inverted, a small
# diagonal term (1 % of the diagonal) is added to the covariance matrices of both studies
regularized <- c()
for (g in seq_along(genes)) {
  ok <- all(vapply(1:2, function(s) !inherits(try(solve(sumstat[[g]]$covar[, , s]), silent = TRUE), "try-error"),
                   logical(1)))
  if (!ok) {
    for (s in 1:2) {
      sumstat[[g]]$covar[, , s] <- sumstat[[g]]$covar[, , s] + 0.01 * diag(diag(sumstat[[g]]$covar[, , s]))
    }
    regularized <- c(regularized, genes[g])
  }
}
cat("Covariance matrices regularized (not invertible):", length(regularized), "genes\n")
stopifnot(identical(names(SUMSTAT_bglm_gaussian), genes))

retained <- names(metapsg_pleiotropic_genes)
cat(length(retained), "genes retained by MPSG-W:", paste(retained, collapse = ", "), "\n\n")

res <- adhoc_filter(sumstat, genes = retained, level = 0.95)

# Check: solve(V, beta) gives the same values as solve(V) %*% beta (original script)
q_orig <- unlist(lapply(retained, function(x) {
  g <- sumstat[[x]]
  sapply(1:2, function(s) as.numeric(t(g$beta[, s]) %*% solve(g$covar[, , s]) %*% g$beta[, s]))
}))
cat("Largest relative difference with solve(V) %*% beta:",
    format(max(abs(res$Q - q_orig) / abs(q_orig)), digits = 3), "\n\n")

# One line per gene
tab <- data.frame(gene = retained, m_g = res$m_g[res$study == 1],
                  threshold = res$threshold[res$study == 1],
                  Q_breast = res$Q[res$study == 1], p_breast = res$p_value[res$study == 1],
                  Q_thyroid = res$Q[res$study == 2], p_thyroid = res$p_value[res$study == 2],
                  kept = attr(res, "verdict")$kept,
                  regularized = retained %in% regularized)
print(format(tab, digits = 7), row.names = FALSE)
cat("\nKept by the filter (", sum(tab$kept), "):", paste(tab$gene[tab$kept], collapse = ", "), "\n")
cat("Discarded (", sum(!tab$kept), "):", paste(tab$gene[!tab$kept], collapse = ", "), "\n")
