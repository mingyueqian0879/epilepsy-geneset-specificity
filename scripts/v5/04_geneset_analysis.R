# ============================================================
# Route A / stage 2 — gene-set analysis under the primary DE method
#   GSE213488 / GSE128300 / GSE272142 : DESeq2
#   GSE256068                          : limma on log2 (M1)
# plus a limma-vs-DESeq2 sensitivity comparison for the three
# cohorts with raw counts.
# Outputs:
#   out/geneset_primary.csv
#   out/geneset_summary.csv
#   out/geneset_candidates.csv
#   out/geneset_sensitivity.csv
# ============================================================
suppressMessages({library(data.table)})
set.seed(20261128)

BASE <- "D:/Deepseek/BIB_submission_20260923/10_RouteA_20261127"
MVP  <- "D:/Deepseek/临时文件夹/epilepsy_MVP"
OUT  <- file.path(BASE, "out")
NPERM <- 2000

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
GS[["PROBE"]] <- PROBES
cat("gene sets: HM", length(GS$HALLMARK), "KEGG", length(GS$KEGG),
    "candidate", length(GS$CANDIDATE), "probe", length(GS$PROBE),
    "total", sum(sapply(GS, length)), "\n")

matched_test <- function(is_deg, ave, hit, nperm = NPERM) {
  k <- sum(hit)
  if (k < 5) return(c(n = k, obs = NA, exp = NA, Z = NA, P = NA))
  obs <- sum(is_deg[hit])
  br <- unique(quantile(ave, probs = seq(0, 1, 0.05), na.rm = TRUE))
  if (length(br) < 3) br <- unique(quantile(ave, probs = c(0, 0.5, 1), na.rm = TRUE))
  st <- cut(ave, breaks = br, include.lowest = TRUE, labels = FALSE)
  st[is.na(st)] <- 1L
  need <- tabulate(st[hit], nbins = max(st))
  pools <- split(seq_along(st), st)
  sims <- numeric(nperm)
  for (i in seq_len(nperm)) {
    tot <- 0L
    for (s in seq_along(need)) {
      m <- need[s]; if (m == 0) next
      pool <- pools[[as.character(s)]]
      if (is.null(pool) || !length(pool)) next
      sel <- if (length(pool) <= m) pool else sample(pool, m)
      tot <- tot + sum(is_deg[sel])
    }
    sims[i] <- tot
  }
  c(n = k, obs = obs, exp = mean(sims), Z = (obs - mean(sims)) / sd(sims),
    P = 2 * pnorm(-abs((obs - mean(sims)) / sd(sims))))
}

prep_deg <- function(file, pcol, ave = c("AveExpr", "baseMean")) {
  tt <- as.data.frame(readRDS(file))
  ave <- match.arg(ave)
  tt <- tt[!is.na(tt$symbol) & !is.na(tt[[pcol]]), ]
  tt <- tt[order(tt[[pcol]]), ]
  tt <- tt[!duplicated(tt$symbol), ]
  tt$ave <- if (ave == "AveExpr") tt$AveExpr else log2(tt$baseMean + 1)
  list(tt = tt, is_deg = tt[[pcol]] < 0.05, ave = tt$ave)
}

run_one <- function(obj, tag) {
  rows <- list()
  for (fam in names(GS)) {
    for (gn in names(GS[[fam]])) {
      g <- toupper(unique(GS[[fam]][[gn]]))
      hit <- toupper(obj$tt$symbol) %in% g
      r <- matched_test(obj$is_deg, obj$ave, hit)
      rows[[length(rows) + 1]] <- data.frame(
        cohort = tag, family = fam, gene_set = gn,
        n = r["n"], obs = r["obs"], exp = round(r["exp"], 2),
        Z = round(r["Z"], 3), P = signif(r["P"], 3))
    }
  }
  R <- do.call(rbind, rows)
  R$FDR <- p.adjust(R$P, "BH")
  R
}

configs <- list(
  list(tag = "GSE213488", file = "GSE213488_deseq2.rds", pcol = "padj", ave = "baseMean", method = "DESeq2"),
  list(tag = "GSE128300", file = "GSE128300_deseq2.rds", pcol = "padj", ave = "baseMean", method = "DESeq2"),
  list(tag = "GSE272142", file = "GSE272142_deseq2.rds", pcol = "padj", ave = "baseMean", method = "DESeq2"),
  list(tag = "GSE256068", file = "GSE256068_M1_all_noCov_limma.rds", pcol = "adj.P.Val", ave = "AveExpr", method = "limma-log2")
)
sens <- list(
  list(tag = "GSE213488", file = "GSE213488_limma.rds", pcol = "adj.P.Val", ave = "AveExpr", method = "limma-voom"),
  list(tag = "GSE128300", file = "GSE128300_limma.rds", pcol = "adj.P.Val", ave = "AveExpr", method = "limma-voom"),
  list(tag = "GSE272142", file = "GSE272142_limma.rds", pcol = "adj.P.Val", ave = "AveExpr", method = "limma-voom")
)

allR <- list(); sumR <- list(); candR <- list()
for (cfg in configs) {
  obj <- prep_deg(file.path(OUT, "deg_vectors", cfg$file), cfg$pcol, cfg$ave)
  cat("\n==", cfg$tag, cfg$method, " genes:", nrow(obj$tt), " pi:", round(100*mean(obj$is_deg), 2), "%\n")
  R <- run_one(obj, cfg$tag); R$method <- cfg$method
  allR[[cfg$tag]] <- R
  sig <- sum(R$FDR < 0.05, na.rm = TRUE)
  pi <- mean(obj$is_deg)
  mde_abs <- (qnorm(1 - 0.05/(2*nrow(R))) + qnorm(0.8)) * sqrt(pi*(1-pi)/100)
  sumR[[cfg$tag]] <- data.frame(
    cohort = cfg$tag, method = cfg$method, genes = nrow(obj$tt),
    pi = round(100*pi, 2), n_sets = nrow(R), n_sig = sig,
    max_Z = round(max(R$Z, na.rm = TRUE), 2),
    mde_abs_pp = round(100*mde_abs, 2), mde_rel_pct = round(100*mde_abs/pi, 0))
  cand <- R[R$family %in% c("CANDIDATE","PROBE"), ]
  candR[[cfg$tag]] <- cand
}
PRIMARY <- rbindlist(allR)
SUMMARY <- rbindlist(sumR)
CAND <- rbindlist(candR)
fwrite(PRIMARY, file.path(OUT, "geneset_primary.csv"))
fwrite(SUMMARY, file.path(OUT, "geneset_summary.csv"))
fwrite(CAND, file.path(OUT, "geneset_candidates.csv"))
cat("\n=== SUMMARY ===\n"); print(SUMMARY)

# sensitivity: limma vs DESeq2
sensR <- list()
for (cfg in sens) {
  obj <- prep_deg(file.path(OUT, "deg_vectors", cfg$file), cfg$pcol, cfg$ave)
  R <- run_one(obj, cfg$tag); R$method <- cfg$method
  sensR[[cfg$tag]] <- R
}
SENS <- rbindlist(sensR)
# compare Z per set between methods
cmp <- merge(PRIMARY[family != "PROBE"][, .(cohort, gene_set, Z_primary = Z)],
             SENS[family != "PROBE"][, .(cohort, gene_set, Z_limma = Z)],
             by = c("cohort", "gene_set"))
rho_tab <- cmp[is.finite(Z_primary) & is.finite(Z_limma), .(rho = cor(Z_primary, Z_limma, method = "spearman"), n_pairs = .N), by = cohort]
print(rho_tab)
# primary FDR not carried into cmp; recompute counts from PRIMARY/SENS
cnt <- rbind(
  PRIMARY[, .(n_sig = sum(FDR < 0.05, na.rm = TRUE)), by = .(cohort, method)],
  SENS[, .(n_sig = sum(FDR < 0.05, na.rm = TRUE)), by = .(cohort, method)]
)
cnt <- unique(cnt)
fwrite(cmp[, .(cohort, gene_set, Z_primary, Z_limma)], file.path(OUT, "geneset_sensitivity.csv"))
fwrite(SENS, file.path(OUT, "geneset_limma_sensitivity.csv"))
SENS_SUM <- SENS[, .(n_sig = sum(FDR < 0.05, na.rm = TRUE), max_Z = max(Z, na.rm = TRUE)), by = .(cohort, method)]
fwrite(SENS_SUM, file.path(OUT, "geneset_limma_summary.csv"))
cat("\n=== sensitivity (number of FDR<0.05 sets) ===\n"); print(cnt)
cat("\n[written] geneset_primary.csv / geneset_summary.csv / geneset_candidates.csv / geneset_sensitivity.csv\n")
