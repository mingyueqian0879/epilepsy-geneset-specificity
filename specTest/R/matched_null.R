#' Expression-matched permutation test for a gene set
#'
#' Genes are stratified by expression (default 20 quantile strata). For each
#' stratum, the same number of genes as the set contributes to that stratum is
#' drawn at random; the total number of DE genes across strata is one null
#' replicate. The Z score is (observed - mean(null)) / sd(null).
#'
#' @param set Character vector of gene identifiers in the set.
#' @param is_deg Named logical (or 0/1) vector: is the gene DE?
#' @param expr Named numeric vector: expression value used for stratification
#'   (e.g. AveExpr or log2(baseMean + 1)).
#' @param n_perm Number of permutations (default 2000).
#' @param n_strata Number of expression strata (default 20).
#' @param seed Optional integer seed.
#' @return A list with observed, expected, sd, Z, p_emp, p_norm, n_set, n_perm.
#' @examples
#' set.seed(1)
#' g <- paste0("g", 1:2000)
#' expr <- stats::rnorm(2000); names(expr) <- g
#' is_deg <- stats::rbinom(2000, 1, 0.2); names(is_deg) <- g
#' matched_null(g[1:100], is_deg, expr, n_perm = 200, seed = 1)
#' @export
matched_null <- function(set, is_deg, expr, n_perm = 2000L, n_strata = 20L,
                         seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (is.null(names(is_deg)) || is.null(names(expr))) {
    stop("is_deg and expr must be named vectors")
  }
  common <- intersect(names(is_deg), names(expr))
  if (!length(common)) stop("is_deg and expr share no gene names")
  is_deg <- is_deg[common]
  expr <- expr[common]
  set <- intersect(set, common)
  k <- length(set)
  if (k < 5L) stop("set has fewer than 5 genes in the analysed universe")
  br <- unique(stats::quantile(expr, probs = seq(0, 1, length.out = n_strata + 1),
                               na.rm = TRUE))
  if (length(br) < 3L) br <- unique(stats::quantile(expr, probs = c(0, 0.5, 1),
                                                    na.rm = TRUE))
  st <- cut(expr, breaks = br, include.lowest = TRUE, labels = FALSE)
  st[is.na(st)] <- 1L
  names(st) <- names(expr)
  n_bins <- max(st)
  need <- tabulate(st[set], nbins = n_bins)
  pools <- split(seq_along(st), st)
  obs <- sum(is_deg[set])
  sims <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    tot <- 0L
    for (s in seq_len(n_bins)) {
      m <- need[s]
      if (m == 0L) next
      pool <- pools[[as.character(s)]]
      if (is.null(pool) || !length(pool)) next
      sel <- if (length(pool) <= m) pool else sample(pool, m)
      tot <- tot + sum(is_deg[sel])
    }
    sims[i] <- tot
  }
  sd_null <- stats::sd(sims)
  z <- if (is.na(sd_null) || sd_null == 0) NA_real_ else (obs - mean(sims)) / sd_null
  list(
    observed = obs, expected = mean(sims), sd = sd_null, Z = z,
    p_emp = (sum(sims >= obs) + 1) / (n_perm + 1),
    p_norm = if (is.na(z)) NA_real_ else 2 * stats::pnorm(-abs(z)),
    n_set = k, n_perm = n_perm
  )
}
