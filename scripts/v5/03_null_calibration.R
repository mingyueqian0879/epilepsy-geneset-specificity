# ============================================================
# Route A / P1-1 (calibration)
# Size of the expression-matched test on real strata:
#   - 10,000 random 100-gene sets (analytic hypergeometric Z)
#   - 300 random sets with the actual 500-permutation test
# Outputs: out/null_calibration.csv
# ============================================================
suppressMessages({library(data.table)})
set.seed(20261127)
BASE <- "D:/Deepseek/BIB_submission_20260923/10_RouteA_20261127"
OUT  <- file.path(BASE, "out")

null_moments <- function(k_s, N_s, D_s) {
  p <- D_s / N_s
  list(mean = sum(k_s * p),
       var  = sum(k_s * p * (1 - p) * (N_s - k_s) / pmax(N_s - 1, 1)))
}

prep <- function(file) {
  tt <- readRDS(file)
  pcol <- intersect(c("padj", "P.Value", "pvalue"), names(tt))[1]
  tt <- tt[!is.na(tt[[pcol]]), ]
  ave <- if ("AveExpr" %in% names(tt)) tt$AveExpr else log2(tt$baseMean + 1)
  br <- unique(quantile(ave, probs = seq(0, 1, 0.05)))
  strata <- as.integer(cut(ave, breaks = br, include.lowest = TRUE, labels = FALSE))
  N_s <- tabulate(strata, nbins = max(strata))
  list(tt = tt, strata = strata, N_s = N_s, M = length(strata), pcol = pcol)
}

analytic_z <- function(obj, k = 100) {
  idx <- sample.int(obj$M, k)
  k_s <- tabulate(obj$strata[idx], nbins = length(obj$N_s))
  m <- null_moments(k_s, obj$N_s, obj$D_s)
  obs <- 0L
  # hypergeometric draw per stratum
  for (s in seq_along(k_s)) {
    if (k_s[s] == 0) next
    obs <- obs + rhyper(1, obj$D_s[s], obj$N_s[s] - obj$D_s[s], k_s[s])
  }
  (obs - m$mean) / sqrt(m$var)
}

perm_z <- function(obj, k = 100, n_perm = 500) {
  idx <- sample.int(obj$M, k)
  k_s <- tabulate(obj$strata[idx], nbins = length(obj$N_s))
  m <- null_moments(k_s, obj$N_s, obj$D_s)
  obs <- 0L
  for (s in seq_along(k_s)) {
    if (k_s[s] == 0) next
    obs <- obs + rhyper(1, obj$D_s[s], obj$N_s[s] - obj$D_s[s], k_s[s])
  }
  sims <- replicate(n_perm, {
    tot <- 0L
    for (s in seq_along(k_s)) {
      if (k_s[s] == 0) next
      tot <- tot + rhyper(1, obj$D_s[s], obj$N_s[s] - obj$D_s[s], k_s[s])
    }
    tot
  })
  (obs - mean(sims)) / sd(sims)
}

res <- list()
for (acc in c("GSE128300", "GSE213488")) {
  obj <- prep(file.path(OUT, "deg_vectors", paste0(acc, "_deseq2.rds")))
  # observed background rate from the DE vector at FDR<0.05
  obj$D_s <- tabulate(obj$strata[obj$tt$padj < 0.05], nbins = length(obj$N_s))
  z_an <- replicate(10000, analytic_z(obj))
  z_pm <- replicate(300, perm_z(obj))
  res[[acc]] <- data.frame(
    cohort = acc,
    method = c("analytic", "permutation"),
    n = c(length(z_an), length(z_pm)),
    mean_z = c(mean(z_an), mean(z_pm)),
    sd_z = c(sd(z_an), sd(z_pm)),
    p_two_5 = c(mean(abs(z_an) >= 1.96), mean(abs(z_pm) >= 1.96)),
    p_one_3_72 = c(mean(z_an >= 3.72), mean(z_pm >= 3.72))
  )
}
R <- rbindlist(res)
fwrite(R, file.path(OUT, "null_calibration.csv"))
print(R)
cat("\n[written] out/null_calibration.csv\n")
