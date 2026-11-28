#' One-call specificity report for a gene set
#'
#' Runs the expression-matched test and adds the background DE rate, the MDE at
#' the requested power, and a verdict that separates an informative negative
#' result from an uninformative one.
#'
#' @param set Character vector of genes in the set.
#' @param is_deg Named logical/0-1 vector of DE status.
#' @param expr Named numeric vector used for expression stratification.
#' @param alpha Error rate (default 0.05).
#' @param n_tests Number of gene sets tested (default 248).
#' @param power Power for the MDE (default 0.8).
#' @param ... Passed to [matched_null()].
#' @return A list with the matched_null fields plus pi, mde_abs, mde_rel,
#'   z_alpha and verdict.
#' @examples
#' set.seed(1)
#' g <- paste0("g", 1:2000)
#' expr <- stats::rnorm(2000); names(expr) <- g
#' is_deg <- stats::rbinom(2000, 1, 0.2); names(is_deg) <- g
#' spec_report(g[1:100], is_deg, expr, n_perm = 200, seed = 1)$verdict
#' @export
spec_report <- function(set, is_deg, expr, alpha = 0.05, n_tests = 248,
                        power = 0.8, ...) {
  mn <- matched_null(set, is_deg, expr, ...)
  pi <- mean(is_deg, na.rm = TRUE)
  md <- tryCatch(
    mde(pi, mn$n_set, alpha = alpha, n_tests = n_tests, power = power),
    error = function(e) data.frame(mde_abs = NA_real_, mde_rel = NA_real_,
                                   z_alpha = NA_real_)
  )
  excess <- (mn$observed - mn$expected) / mn$n_set
  verdict <- if (!is.na(mn$Z) && !is.na(md$z_alpha) && mn$Z >= md$z_alpha) {
    "enriched"
  } else if (is.na(mn$Z) || is.na(md$mde_abs) || excess < md$mde_abs) {
    "uninformative: MDE exceeds the observed excess"
  } else {
    "no enrichment at the stated power"
  }
  c(mn, list(pi = pi, mde_abs = md$mde_abs, mde_rel = md$mde_rel,
             z_alpha = md$z_alpha, excess = excess, verdict = verdict))
}
