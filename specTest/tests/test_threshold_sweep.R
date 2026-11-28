# tests for threshold_sweep(): base R only
library(specTest)

set.seed(11)
n <- 4000
deg <- data.frame(
  symbol = paste0("G", seq_len(n)),
  pvalue = c(stats::runif(300, 0, 1e-3), stats::runif(n - 300, 0, 1)),
  baseMean = exp(stats::rnorm(n, 4, 1.5)),
  stringsAsFactors = FALSE
)
sets <- list(
  enriched = paste0("G", 1:100),
  depleted = paste0("G", 301:600),
  null     = paste0("G", 3901:4000),
  tiny     = paste0("G", 1:3)
)

res <- threshold_sweep(deg, sets, pi_grid = c(0.01, 0.05, 0.3))

## 1. shape and required columns
stopifnot(is.data.frame(res))
stopifnot(all(c("pi_target", "pi_real", "set", "n", "obs", "exp", "Z", "P", "FDR") %in% names(res)))
stopifnot(nrow(res) == 3 * 3)                 # three rates, three sets above min_genes
stopifnot(!"tiny" %in% res$set)               # below min_genes

## 2. realised rate tracks the target
for (p in unique(res$pi_target)) {
  stopifnot(abs(unique(res$pi_real[res$pi_target == p]) - p) < 0.01)
}

## 3. direction: the enriched set is positive, the depleted set negative
z_enr <- res$Z[res$set == "enriched" & res$pi_target == 0.05]
z_dep <- res$Z[res$set == "depleted" & res$pi_target == 0.05]
stopifnot(z_enr > 3, z_dep < -3)

## 4. the null set stays within a plausible range of the null
stopifnot(all(abs(res$Z[res$set == "null"]) < 3))

## 5. FDR is a valid probability
stopifnot(all(res$FDR >= 0 & res$FDR <= 1))

## 6. the function is deterministic
res2 <- threshold_sweep(deg, sets, pi_grid = c(0.01, 0.05, 0.3))
stopifnot(isTRUE(all.equal(res, res2)))
