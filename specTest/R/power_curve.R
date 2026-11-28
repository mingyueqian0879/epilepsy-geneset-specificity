#' Analytic power curve for a competitive gene-set test
#'
#' Power is 1 - Phi(z_alpha - eps * sqrt(k) / sqrt(pi*(1-pi))), where eps is the
#' absolute excess of DE genes in the set (proportion units).
#'
#' @param pi Background DE rate.
#' @param k Gene-set size.
#' @param eps Numeric vector of absolute excess values (default 0 to 0.30).
#' @param alpha Error rate.
#' @param n_tests Number of tests (BH rank-1 threshold = alpha/n_tests).
#' @param two_sided Logical.
#' @return A data.frame with pi, k, eps and power.
#' @examples
#' head(power_curve(0.6, 100, n_tests = 248))
#' @export
power_curve <- function(pi, k, eps = seq(0, 0.30, by = 0.01),
                        alpha = 0.05, n_tests = 1, two_sided = TRUE) {
  if (!is.finite(pi) || pi <= 0 || pi >= 1) stop("pi must be in (0, 1)")
  if (!is.finite(k) || k < 2) stop("k must be >= 2")
  z_alpha <- if (two_sided) {
    stats::qnorm(1 - alpha / (2 * n_tests))
  } else {
    stats::qnorm(1 - alpha / n_tests)
  }
  p <- 1 - stats::pnorm(z_alpha - eps * sqrt(k) / sqrt(pi * (1 - pi)))
  data.frame(pi = pi, k = k, eps = eps, power = p, row.names = NULL)
}
