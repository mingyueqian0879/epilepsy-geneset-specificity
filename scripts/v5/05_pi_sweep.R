# ============================================================
# Within-cohort background-rate (pi) sweep
#   Fixed cohort, fixed sample size, fixed DE method, fixed gene sets.
#   Only the analyst's DE threshold varies -> pi is manipulated,
#   not merely observed across cohorts.
#
# Null model: 20 expression strata (quantile of mean expression);
# Z from the exact stratified hypergeometric mean and variance.
# At the observed pi this reproduces the permutation Z stored in
# out/geneset_primary.csv (checked in validate mode).
# ============================================================
suppressMessages({library(data.table)})
set.seed(20261128)

BASE <- "D:/Claude work/BIB_submission_20260923/10_RouteA_20261127"
MVP  <- "D:/Deepseek/临时文件夹/epilepsy_MVP"
OUT  <- "D:/Claude work/BIB_submission_20260923/11_Reassessment_20261128/out"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

read_gmt <- function(f) {
  out <- list()
  for (l in readLines(f)) {
    p <- strsplit(l, "\t")[[1]]
    if (length(p) >= 3) out[[p[1]]] <- unique(p[-c(1, 2)])
  }
  out
}

MS <- file.path(MVP, "data/msigdb")
GS <- list(
  HALLMARK = read_gmt(file.path(MS, "h.all.v2024.1.Hs.symbols.gmt")),
  KEGG     = read_gmt(file.path(MS, "c2.cp.kegg_legacy.v2024.1.Hs.symbols.gmt"))
)

HOT <- list(
  Lactylation_LRG332 = readLines(file.path(MVP, "out/LRG_final_symbols.txt")),
  Ferroptosis_core = c("GPX4","ACSL4","SLC7A11","FTH1","FTL","NCOA4","TFRC","ALOX15","SAT1",
    "GCLC","GCLM","SLC3A2","PCBP1","PCBP2","HMOX1","NFE2L2","KEAP1","ATF4","DDIT3","CHAC1",
    "SLC40A1","STEAP3","CISD1","FANCD2","PROM2","ABCC1","LPCAT3","ALOX12","ALOX5","POR",
    "CYBB","NOS2","NOX1","NOX4","VDAC2","VDAC3","G6PD","SLC1A5","GLS2","PHKG2"),
  Cuproptosis_core = c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB","MTF1","GLS",
    "CDKN2A","SLC31A1","ATP7A","ATP7B","DLST","GCSH","PDHX","LIPT2","TIMM8B","NDUFA13","SDHB"),
  Disulfidptosis_core = c("SLC7A11","SLC3A2","SLC7A9","GYS1","RPN1","NCKAP1","OXSM","NCKAP1L",
    "ACTN4","ACTB","ACTN1","ACTN2","MYH9","MYH10","MYL6","FLNA","FLNB","TLN1","CAPZB","CD2AP",
    "INF2","DSTN","PGM1","G6PD","TKT","RPN2","SLC7A5","SLC7A8"),
  Pyroptosis_core = c("NLRP3","CASP1","CASP4","CASP5","CASP8","GSDMD","GSDME","IL1B","IL18",
    "AIM2","NLRC4","PYCARD","NLRP1","NLRP6","NLRP9","NLRC5","MEFV","GSDMA","GSDMB","GSDMC"),
  m6A_regulators = c("METTL3","METTL14","METTL16","WTAP","VIRMA","ZC3H13","RBM15","RBM15B",
    "YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2","FTO","ALKBH5","HNRNPA2B1","HNRNPC",
    "IGF2BP1","IGF2BP2","IGF2BP3","ELAVL1","LRPPRC","FMR1","PRRC2A"),
  Autophagy_core = c("ATG3","ATG4A","ATG4B","ATG4C","ATG4D","ATG5","ATG7","ATG9A","ATG9B",
    "ATG10","ATG12","ATG13","ATG14","ATG16L1","ATG16L2","BECN1","MAP1LC3A","MAP1LC3B",
    "MAP1LC3C","SQSTM1","ULK1","ULK2","ULK3","ULK4","PIK3C3","LAMP1","LAMP2","TFEB","MTOR","AMBRA1"),
  Glycolysis_core = c("HK1","HK2","HK3","GPI","PFKL","PFKM","PFKP","ALDOA","ALDOB","ALDOC",
    "TPI1","GAPDH","PGK1","PGAM1","PGAM2","ENO1","ENO2","ENO3","PKM","PKLR","LDHA","LDHB","LDHC")
)
PROBES <- list(
  POS_Astrocyte = c("GFAP","AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","S100B","ALDOC","GLUL","SOX9","NFIA","NFIB","CD44","VIM"),
  POS_Microglia = c("TMEM119","P2RY12","CX3CR1","AIF1","CD68","CSF1R","TREM2","TYROBP","C1QA","C1QB","C1QC","ITGAM","SPI1","CD14"),
  POS_Neuron    = c("RBFOX3","SYP","SNAP25","NEFL","NEFM","MAP2","TUBB3","GRIN1","SLC17A7","GAD1","GAD2","SYT1","NEFH","STMN2","UCHL1"),
  POS_Oligodendrocyte = c("MBP","PLP1","MOG","MAG","CNP","MOBP","CLDN11","SOX10","OLIG1","OLIG2")
)
GS[["CANDIDATE"]] <- HOT
GS[["PROBE"]]     <- PROBES

prep_deg <- function(file, pcol = "padj", avecol = "baseMean") {
  tt <- as.data.frame(readRDS(file))
  keep <- !is.na(tt$symbol) & !is.na(tt$pvalue)
  tt <- tt[keep, ]
  tt <- tt[order(tt$pvalue), ]
  tt <- tt[!duplicated(tt$symbol), ]
  tt$ave <- if (avecol == "AveExpr") tt$AveExpr else log2(tt$baseMean + 1)
  tt
}

# exact stratified hypergeometric mean / variance for one set
strat_z <- function(is_deg, st, Ns, Ds, hit) {
  ns <- tabulate(st[hit], nbins = length(Ns))
  if (sum(ns) < 5) return(c(n = sum(ns), obs = NA, exp = NA, Z = NA))
  obs <- sum(is_deg[hit])
  ps  <- Ds / Ns
  mu  <- sum(ns * ps)
  vr  <- sum(ns * ps * (1 - ps) * ifelse(Ns > 1, (Ns - ns) / (Ns - 1), 1))
  z   <- if (vr > 0) (obs - mu) / sqrt(vr) else NA
  c(n = sum(ns), obs = obs, exp = mu, Z = z)
}

sweep_one <- function(tt, tag, grid) {
  br <- unique(quantile(tt$ave, probs = seq(0, 1, 0.05), na.rm = TRUE))
  if (length(br) < 3) br <- unique(quantile(tt$ave, probs = c(0, 0.5, 1), na.rm = TRUE))
  st <- cut(tt$ave, breaks = br, include.lowest = TRUE, labels = FALSE)
  st[is.na(st)] <- 1L
  N  <- length(st)
  Ns <- tabulate(st)
  rank_p <- rank(tt$pvalue, ties.method = "first")
  res <- list()
  for (pi_t in grid) {
    K <- max(1L, round(pi_t * N))
    is_deg <- rank_p <= K
    Ds <- tabulate(st[is_deg], nbins = length(Ns))
    rows <- list()
    for (fam in names(GS)) for (gn in names(GS[[fam]])) {
      g <- toupper(unique(GS[[fam]][[gn]]))
      hit <- toupper(tt$symbol) %in% g
      r <- strat_z(is_deg, st, Ns, Ds, hit)
      if (is.na(r["Z"])) next
      rows[[length(rows) + 1]] <- data.table(
        cohort = tag, pi_target = pi_t, pi_real = K / N,
        family = fam, gene_set = gn, n = r["n"], obs = r["obs"],
        exp = r["exp"], Z = r["Z"], P = 2 * pnorm(-abs(r["Z"])))
    }
    R <- rbindlist(rows)
    R[, FDR := p.adjust(P, "BH")]
    res[[as.character(pi_t)]] <- R
  }
  rbindlist(res)
}

configs <- list(
  list(tag = "GSE213488", file = "GSE213488_deseq2.rds", pcol = "padj", ave = "baseMean"),
  list(tag = "GSE128300", file = "GSE128300_deseq2.rds", pcol = "padj", ave = "baseMean"),
  list(tag = "GSE272142", file = "GSE272142_deseq2.rds", pcol = "padj", ave = "baseMean")
)

grid <- c(0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.18, 0.25, 0.35, 0.45, 0.55)

allres <- list(); sums <- list()
for (cfg in configs) {
  tt <- prep_deg(file.path(BASE, "out/deg_vectors", cfg$file), cfg$pcol, cfg$ave)
  cat("\n==", cfg$tag, "genes:", nrow(tt), "\n")
  R <- sweep_one(tt, cfg$tag, grid)
  allres[[cfg$tag]] <- R
  S <- R[, .(n_sets = sum(!is.na(Z)), n_sig = sum(FDR < 0.05, na.rm = TRUE),
             max_Z = max(Z, na.rm = TRUE)), by = .(cohort, pi_target, pi_real)]
  sums[[cfg$tag]] <- S
  print(S)
}
SWEEP <- rbindlist(allres)
SUM   <- rbindlist(sums)
fwrite(SWEEP, file.path(OUT, "pi_sweep_all_sets.csv"))
fwrite(SUM,   file.path(OUT, "pi_sweep_summary.csv"))

# ---- validation against the permutation pipeline at the observed pi ----
prim <- fread(file.path(BASE, "out/geneset_primary.csv"))
chk <- merge(
  SWEEP[cohort == "GSE213488" & pi_target == 0.03, .(gene_set, Z_analytic = Z)],
  prim[cohort == "GSE213488", .(gene_set, Z_perm = Z)], by = "gene_set")
cat("\nvalidation GSE213488 pi~3%: n =", nrow(chk),
    " cor =", round(cor(chk$Z_analytic, chk$Z_perm), 4),
    " mean|diff| =", round(mean(abs(chk$Z_analytic - chk$Z_perm)), 4), "\n")
fwrite(chk, file.path(OUT, "pi_sweep_validation.csv"))

# ---- per-set trajectories for probes and candidates ----
traj <- SWEEP[family %in% c("PROBE", "CANDIDATE")]
fwrite(traj, file.path(OUT, "pi_sweep_probe_candidate.csv"))
cat("\n[written] pi_sweep_all_sets.csv / pi_sweep_summary.csv / pi_sweep_probe_candidate.csv\n")
