#' Ad hoc post-selection filter of Sugier et al. (2025)
#'
#' For each gene g retained by MPSG and each study s, computes the Wald-type
#' statistic of the gene on all its SNPs,
#'   Q_s(g) = t(beta_s) %*% solve(V_s) %*% beta_s,
#' where beta_s is the vector of the m_g estimated effects of the SNPs of the
#' gene in study s and V_s their covariance matrix. Under the null hypothesis of
#' no association of the gene with the phenotype of study s, Q_s(g) follows a
#' chi-squared distribution with m_g degrees of freedom. A gene is kept if, for
#' every study, Q_s(g) is at least the quantile `level` of this distribution;
#' it is discarded if it is below the threshold for at least one study.
#'
#' The statistic depends only on the summary statistics of the gene, not on the
#' model retained by MPSG: the filter is applied downstream, to the genes
#' retained by MPSG.
#'
#' Base R only; no dependency.
#'
#' @param sumstat list with one element per gene, in the format of the scripts
#'   of the paper: `$beta`, matrix m_g x S of estimated effects (one column per
#'   study); `$covar`, array m_g x m_g x S of covariance matrices. Other
#'   elements (e.g. `$cov_inv`) are ignored.
#' @param genes indices or names (if `sumstat` is named) of the genes to test,
#'   typically the genes retained by MPSG. Default: all genes.
#' @param level level of the chi-squared quantile used as threshold
#'   (default 0.95).
#'
#' @return A data.frame with one row per gene and study and the columns
#'   `gene`, `m_g` (number of SNPs), `study`, `Q`, `threshold`
#'   (`qchisq(level, m_g)`), `p_value` (upper tail of the chi-squared
#'   distribution with m_g degrees of freedom) and `pass` (`Q >= threshold`).
#'   The verdict per gene is in the attribute `"verdict"`: a data.frame with
#'   the columns `gene` and `kept` (TRUE if the gene passes for all studies).
#'   If a covariance matrix cannot be inverted, `Q`, `p_value` and `pass` are
#'   NA for this gene and study (with a warning), and `kept` is NA unless
#'   another study already discards the gene.
#'
#' @examples
#' # res <- adhoc_filter(sumstat, genes = c("NEGR1", "TGFBR3"))
#' # res
#' # attr(res, "verdict")
adhoc_filter <- function(sumstat, genes = seq_along(sumstat), level = 0.95) {
  stopifnot(is.list(sumstat), length(level) == 1, level > 0, level < 1)
  if (is.character(genes)) {
    if (is.null(names(sumstat))) stop("'genes' are names but 'sumstat' has no names")
    unknown <- setdiff(genes, names(sumstat))
    if (length(unknown)) stop("Unknown gene(s): ", paste(unknown, collapse = ", "))
    idx <- match(genes, names(sumstat))
  } else {
    idx <- as.integer(genes)
    if (any(idx < 1 | idx > length(sumstat))) stop("'genes' out of range")
  }
  gene_names <- if (is.null(names(sumstat))) as.character(idx) else names(sumstat)[idx]

  rows <- lapply(seq_along(idx), function(k) {
    g <- sumstat[[idx[k]]]
    beta <- as.matrix(g$beta)
    m_g <- nrow(beta)
    S <- ncol(beta)
    threshold <- stats::qchisq(level, df = m_g)
    Q <- vapply(seq_len(S), function(s) {
      b <- beta[, s]
      V <- matrix(g$covar[, , s], m_g, m_g)
      tryCatch(sum(b * solve(V, b)), error = function(e) {
        warning("Gene ", gene_names[k], ", study ", s, ": covariance matrix not invertible (",
                conditionMessage(e), "); Q set to NA", call. = FALSE)
        NA_real_
      })
    }, numeric(1))
    data.frame(gene = gene_names[k], m_g = m_g, study = seq_len(S), Q = Q,
               threshold = threshold,
               p_value = stats::pchisq(Q, df = m_g, lower.tail = FALSE),
               pass = Q >= threshold, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  verdict <- data.frame(gene = gene_names,
                        kept = vapply(gene_names, function(x) all(out$pass[out$gene == x]), logical(1)),
                        stringsAsFactors = FALSE)
  rownames(verdict) <- NULL
  attr(out, "verdict") <- verdict
  out
}
