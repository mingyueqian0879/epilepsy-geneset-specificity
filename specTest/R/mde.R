#' Minimum detectable enrichment for a competitive gene-set test
#'
#' The test compares the number of differentially expressed (DE) genes in a set
#' with the number expected from an expression-matched null. When the null rate
#' is pi and the set has k genes, the standardised effect is
#' Z = (observed - k*pi) / sqrt(k*pi*(1-pi)). The minimum detectable absolute
#' enrichment (as a proportion of the set, i.e. percentage points / 100) is
#' (z_alpha + z_power) * sqrt(pi*(1-pi)/k).
#'
#' @param pi Background DE rate (0 < pi < 1).
#' @param k Gene-set size (number of genes tested).
#' @param alpha Family-wise / per-test error rate (default 0.05).
#' @param n_tests Number of gene sets tested; the rank-1 Benjamini-Hochberg
#'   threshold is alpha/n_tests. Default 1 (Bonferroni-equivalent single test).
#' @param power Desired power (default 0.8).
#' @param two_sided Logical; two-sided test (default TRUE).
#' @return A data.frame with pi, k, alpha, n_tests, power, z_alpha,
#'   mde_abs (absolute, in proportion units) and mde_rel (relative to pi).
#' @examples
#' mde(0.6, 100, alpha = 0.05, n_tests = 248, power = 0.5)
#' mde(0.015, 100, alpha = 0.05, n_tests = 248, power = 0.8)
#' @export
mde <- function(pi, k, alpha = 0.05, n_tests = 1, power = 0.8,
                two_sided = TRUE) {
  if (length(pi) != 1L || length(k) != 1L) stop("pi and k must be scalars")
  if (!is.finite(pi) || pi <= 0 || pi >= 1) stop("pi must be in (0, 1)")
  if (!is.finite(k) || k < 2) stop("k must be >= 2")
  if (alpha <= 0 || alpha >= 1) stop("alpha must be in (0, 1)")
  if (power <= 0 || power >= 1) stop("power must be in (0, 1)")
  z_alpha <- if (two_sided) {
    stats::qnorm(1 - alpha / (2 * n_tests))
  } else {
    stats::qnorm(1 - alpha / n_tests)
  }
  z_power <- stats::qnorm(power)
  mde_abs <- (z_alpha + z_power) * sqrt(pi * (1 - pi) / k)
  data.frame(
    pi = pi, k = k, alpha = alpha, n_tests = n_tests, power = power,
    z_alpha = z_alpha, mde_abs = mde_abs, mde_rel = mde_abs / pi,
    row.names = NULL
  )
}
