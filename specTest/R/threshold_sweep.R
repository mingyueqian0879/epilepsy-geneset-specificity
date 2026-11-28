#' Sweep the differential-expression threshold within one dataset
#'
#' Holds the cohort, sample size, expression strata and gene sets fixed and
#' varies only the threshold that defines differential expression. At each
#' target background rate the top \code{pi * N} genes by p-value are declared
#' differentially expressed, and every gene set is tested against the exact
#' stratified null (hypergeometric mean and variance within expression strata).
#' The function is the analytic counterpart of \code{matched_null()}: it lets a
#' user see how the number, the identity and the sign of the reported sets
#' depend on an analyst choice that is usually not reported.
#'
#' @param deg A data.frame of differential-expression results, one row per gene.
#' @param sets A named list of gene sets (character vectors of gene symbols).
#' @param pi_grid Numeric vector of target background rates in (0, 1).
#' @param n_strata Number of expression strata (default 20).
#' @param min_genes Minimum number of set genes in the analysed universe
#'   (default 5).
#' @param symbol_col,p_col,expr_col Column names for the gene symbol, the
#'   p-value and the mean expression (defaults \code{"symbol"},
#'   \code{"pvalue"}, \code{"baseMean"}).
#' @param log2_expr Logical; log2-transform the expression column before
#'   building strata (default \code{TRUE}, appropriate for \code{baseMean}).
#' @return A data.frame with one row per (target rate, gene set) and columns
#'   \code{pi_target}, \code{pi_real}, \code{set}, \code{n}, \code{obs},
#'   \code{exp}, \code{Z}, \code{P} and \code{FDR}. \code{FDR} is the
#'   Benjamini-Hochberg adjustment within each target rate.
#' @examples
#' set.seed(1)
#' deg <- data.frame(
#'   symbol = paste0("G", 1:2000),
#'   pvalue = c(runif(200, 0, 0.01), runif(1800, 0.01, 1)),
#'   baseMean = exp(rnorm(2000, 4, 1.5))
#' )
#' sets <- list(up = paste0("G", 1:100), null = paste0("G", 1901:2000))
#' head(threshold_sweep(deg, sets, pi_grid = c(0.01, 0.05, 0.3)))
#' @export
threshold_sweep <- function(deg, sets, pi_grid = c(0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.45, 0.55),
                            n_strata = 20, min_genes = 5,
                            symbol_col = "symbol", p_col = "pvalue",
                            expr_col = "baseMean", log2_expr = TRUE) {
  if (!is.data.frame(deg)) stop("deg must be a data.frame")
  if (!is.list(sets) || is.null(names(sets))) stop("sets must be a named list")
  for (cl in c(symbol_col, p_col, expr_col)) {
    if (!cl %in% names(deg)) stop("column not found: ", cl)
  }
  if (any(pi_grid <= 0 | pi_grid >= 1)) stop("pi_grid must be in (0, 1)")

  tt <- deg[!is.na(deg[[symbol_col]]) & !is.na(deg[[p_col]]), , drop = FALSE]
  tt <- tt[order(tt[[p_col]]), , drop = FALSE]
  sym <- toupper(as.character(tt[[symbol_col]]))
  tt <- tt[!duplicated(sym), , drop = FALSE]
  sym <- toupper(as.character(tt[[symbol_col]]))

  ave <- if (log2_expr) log2(as.numeric(tt[[expr_col]]) + 1) else as.numeric(tt[[expr_col]])
  br <- unique(stats::quantile(ave, probs = seq(0, 1, length.out = n_strata + 1), na.rm = TRUE))
  if (length(br) < 3) br <- unique(stats::quantile(ave, probs = c(0, 0.5, 1), na.rm = TRUE))
  st <- cut(ave, breaks = br, include.lowest = TRUE, labels = FALSE)
  st[is.na(st)] <- 1L
  n_bins <- max(st)
  N <- length(st)
  Ns <- tabulate(st, nbins = n_bins)

  hits <- lapply(sets, function(g) sym %in% toupper(unique(as.character(g))))
  rank_p <- rank(tt[[p_col]], ties.method = "first")

  out <- vector("list", length(pi_grid))
  for (j in seq_along(pi_grid)) {
    pi_t <- pi_grid[j]
    K <- max(1L, as.integer(round(pi_t * N)))
    is_deg <- rank_p <= K
    Ds <- tabulate(st[is_deg], nbins = n_bins)
    ps <- Ds / Ns

    rows <- vector("list", length(hits))
    for (s in seq_along(hits)) {
      hit <- hits[[s]]
      ns <- tabulate(st[hit], nbins = n_bins)
      n_set <- sum(ns)
      if (n_set < min_genes) next
      obs <- sum(is_deg[hit])
      mu <- sum(ns * ps)
      vr <- sum(ns * ps * (1 - ps) * ifelse(Ns > 1, (Ns - ns) / (Ns - 1), 1))
      z <- if (vr > 0) (obs - mu) / sqrt(vr) else NA_real_
      rows[[s]] <- data.frame(
        pi_target = pi_t, pi_real = K / N, set = names(hits)[s],
        n = n_set, obs = obs, exp = mu, Z = z,
        P = 2 * stats::pnorm(-abs(z)), stringsAsFactors = FALSE
      )
    }
    R <- do.call(rbind, rows)
    if (!is.null(R)) {
      R$FDR <- stats::p.adjust(R$P, method = "BH")
      out[[j]] <- R
    }
  }
  res <- do.call(rbind, out)
  if (is.null(res)) stop("no gene set had at least min_genes in the universe")
  rownames(res) <- NULL
  res
}
