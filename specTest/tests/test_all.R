# base-R tests (no testthat dependency)
library(specTest)

## 1. MDE formula matches the closed form
m <- mde(0.1, 100, alpha = 0.05 / 248, power = 0.5)
expected <- stats::qnorm(1 - (0.05 / 248) / 2) * sqrt(0.1 * 0.9 / 100)
stopifnot(abs(m$mde_abs - expected) < 1e-10)
stopifnot(abs(m$mde_rel - expected / 0.1) < 1e-10)

## 2. MDE is maximal near pi = 0.5
pis <- seq(0.01, 0.9, by = 0.01)
mm <- vapply(pis, function(p) mde(p, 100, n_tests = 248)$mde_abs, numeric(1))
stopifnot(which.max(mm) %in% c(49, 50, 51))

## 3. Null calibration: a random set has Z near 0
set.seed(1)
g <- paste0("g", 1:2000)
expr <- stats::rnorm(2000); names(expr) <- g
is_deg <- stats::rbinom(2000, 1, 0.2); names(is_deg) <- g
r0 <- matched_null(sample(g, 100), is_deg, expr, n_perm = 500, seed = 1)
stopifnot(abs(r0$Z) < 4)

## 4. An enriched set is detected
r1 <- matched_null(g[is_deg == 1][1:100], is_deg, expr, n_perm = 500, seed = 1)
stopifnot(r1$Z > 3)

## 5. spec_report returns a verdict and MDE
rep <- spec_report(g[1:100], is_deg, expr, n_perm = 200, seed = 1)
stopifnot(is.character(rep$verdict), length(rep$verdict) == 1L)
stopifnot(is.finite(rep$mde_abs), rep$mde_abs > 0)

## 6. power_curve is monotone in eps
pc <- power_curve(0.3, 100, eps = seq(0, 0.3, by = 0.01), n_tests = 248)
stopifnot(all(diff(pc$power) >= -1e-12))
stopifnot(pc$power[1] < 0.01, pc$power[length(pc$power)] > 0.99)

cat("all specTest tests passed\n")
