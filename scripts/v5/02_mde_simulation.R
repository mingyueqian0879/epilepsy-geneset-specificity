# ============================================================
# Route A / P1-1
# Validate the MDE formula on real expression strata.
# For each background DEG rate pi, simulate a k-gene set drawn
# from the real expression strata, add an excess eps*k DEGs above
# the expression-matched expectation, and compute the stratified Z.
# Outputs: out/mde_simulation.csv, out/mde_simulation_summary.csv,
#          out/mde_sim_power.png/.pdf
# ============================================================
suppressMessages({library(data.table); library(ggplot2)})
set.seed(20261127)
BASE <- "D:/Deepseek/BIB_submission_20260923/10_RouteA_20261127"
OUT  <- file.path(BASE, "out")

null_moments <- function(k_s, N_s, D_s) {
  p <- D_s / N_s
  list(mean = sum(k_s * p),
       var  = sum(k_s * p * (1 - p) * (N_s - k_s) / pmax(N_s - 1, 1)))
}

sim_z <- function(strata, is_deg, N_s, D_s, k, eps, nsim = 500) {
  z <- numeric(nsim)
  for (i in seq_len(nsim)) {
    idx <- sample.int(length(strata), k)
    k_s <- tabulate(strata[idx], nbins = length(N_s))
    m <- null_moments(k_s, N_s, D_s)
    p_obs <- min(1, (m$mean + eps * k) / k)
    obs <- rbinom(1, k, p_obs)
    z[i] <- (obs - m$mean) / sqrt(m$var)
  }
  z
}

load_deg <- function(file, pi_levels) {
  tt <- readRDS(file)
  pcol <- intersect(c("padj", "P.Value", "pvalue"), names(tt))[1]
  tt <- tt[!is.na(tt[[pcol]]), ]
  tt <- tt[order(tt[[pcol]]), ]
  ave <- if ("AveExpr" %in% names(tt)) tt$AveExpr else log2(tt$baseMean + 1)
  br <- unique(quantile(ave, probs = seq(0, 1, 0.05)))
  strata <- as.integer(cut(ave, breaks = br, include.lowest = TRUE, labels = FALSE))
  N_s <- tabulate(strata, nbins = max(strata))
  list(tt = tt, strata = strata, N_s = N_s, M = length(strata), pi_levels = pi_levels)
}

run_grid <- function(obj, k = 100, eps = seq(0, 0.30, by = 0.02)) {
  res <- list()
  for (pi in obj$pi_levels) {
    n_deg <- round(pi * obj$M)
    is_deg <- seq_len(obj$M) <= n_deg
    D_s <- tabulate(obj$strata[is_deg], nbins = length(obj$N_s))
    for (e in eps) {
      z <- sim_z(obj$strata, is_deg, obj$N_s, D_s, k, e, nsim = 500)
      res[[length(res) + 1]] <- data.frame(
        pi = pi, eps = e, k = k,
        power = mean(z >= 3.72), mean_z = mean(z), sd_z = sd(z))
    }
  }
  do.call(rbind, res)
}

o1 <- load_deg(file.path(OUT, "deg_vectors/GSE128300_deseq2.rds"),
               pi_levels = c(0.02, 0.05, 0.10, 0.20, 0.30, 0.45, 0.60))
cat("GSE128300 M =", o1$M, "\n")
r1 <- run_grid(o1); r1$cohort <- "GSE128300"

o2 <- load_deg(file.path(OUT, "deg_vectors/GSE213488_deseq2.rds"),
               pi_levels = c(0.02, 0.05, 0.10, 0.20, 0.30))
cat("GSE213488 M =", o2$M, "\n")
r2 <- run_grid(o2); r2$cohort <- "GSE213488"

R <- as.data.table(rbind(r1, r2))
fwrite(R, file.path(OUT, "mde_simulation.csv"))

mde <- R[, .(mde_pp = if (any(power >= 0.8)) min(eps[power >= 0.8]) * 100 else NA_real_),
         by = .(cohort, pi)]
fwrite(mde, file.path(OUT, "mde_simulation_summary.csv"))
print(mde)

R$pi_lab <- factor(sprintf("%.0f%%", 100 * R$pi),
                   levels = sprintf("%.0f%%", 100 * sort(unique(R$pi))))
p <- ggplot(R, aes(eps * 100, power, colour = pi_lab)) +
  geom_line(linewidth = 0.9) +
  geom_hline(yintercept = 0.8, linetype = "dotted", colour = "grey40") +
  facet_wrap(~cohort, nrow = 1) +
  scale_y_continuous(limits = c(0, 1.02)) +
  labs(x = "Excess of DEGs above the expression-matched expectation (pp)",
       y = "Power (Z >= 3.72)", colour = "Background\nDEG rate") +
  theme_bw(base_size = 8) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(OUT, "mde_sim_power.png"), p, width = 6.7, height = 3.4, dpi = 300)
ggsave(file.path(OUT, "mde_sim_power.pdf"), p, width = 6.7, height = 3.4)
cat("\n[written]\n")
