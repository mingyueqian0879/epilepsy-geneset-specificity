# Re-derive the GSE256068 model ladder and export the residual (tissue + composition
# adjusted) gene lists for the Molecular Neurobiology version.
suppressMessages({library(limma); library(edgeR)})
set.seed(20260922)

MVP <- "D:/Deepseek/临时文件夹/epilepsy_MVP"
OUT <- "D:/Claude work/BIB_submission_20260923/11_Reassessment_20261128/v6/analysis"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MOUT <- file.path(MVP, "out", "multi")

mapdf <- read.csv(file.path(MOUT, "ensg2symbol_gencode.csv"), stringsAsFactors = FALSE)
E2S <- setNames(mapdf$symbol, mapdf$ensg)

MARK <- list(
  astro = c("GFAP","AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","S100B","ALDOC","GLUL","SOX9",
            "NFIA","NFIB","CD44","VIM"),
  micro = c("TMEM119","P2RY12","CX3CR1","AIF1","CD68","CSF1R","TREM2","TYROBP","C1QA","C1QB",
            "C1QC","ITGAM","SPI1","CD14"),
  oligo = c("MBP","PLP1","MOG","MAG","CNP","MOBP","CLDN11","SOX10","OLIG1","OLIG2"),
  neuro = c("RBFOX3","SYP","SNAP25","NEFL","NEFM","MAP2","TUBB3","GRIN1","SLC17A7","GAD1",
            "GAD2","SYT1","NEFH","STMN2","UCHL1"),
  endo  = c("CLDN5","PECAM1","VWF","CDH5","FLT1","KDR","TEK","ENG","ESAM"),
  immune = c("CD3D","CD3E","CD2","CD8A","CD4","MS4A1","CD79A","CD79B","IGHM","CD37","SELPLG",
             "IKZF1","WAS","MNDA","PYCARD"))

E <- as.matrix(read.delim(file.path(MOUT, "GSE256068_expr.tsv"), row.names = 1, check.names = FALSE))
dd <- read.csv(file.path(MOUT, "GSE256068_design.csv"), encoding = "UTF-8", stringsAsFactors = FALSE)
dd <- dd[dd$sample %in% colnames(E), ]
E <- E[, dd$sample, drop = FALSE]
is_counts <- max(E, na.rm = TRUE) > 100
if (is_counts) {
  keep <- rowSums(E >= 5) >= max(3, 0.2 * ncol(E)); E <- E[keep, , drop = FALSE]
  dge <- DGEList(counts = round(E)); dge <- calcNormFactors(dge)
} else {
  E <- E[rowSums(is.finite(E)) == ncol(E), , drop = FALSE]
}
cat("genes:", nrow(E), "samples:", ncol(E), "counts:", is_counts, "\n")

Z <- t(scale(t(E)))
sc <- data.frame(row.names = colnames(E))
for (nm in names(MARK)) {
  idx <- which(toupper(E2S[sub("\\..*$", "", rownames(E))]) %in% MARK[[nm]])
  if (length(idx) < 3) next
  sc[[nm]] <- colMeans(Z[idx, , drop = FALSE], na.rm = TRUE)
}

run <- function(sel, form, tag) {
  ee <- E[, sel, drop = FALSE]; mm <- dd[sel, ]
  mm$grp <- factor(mm$group, levels = c("Control", "Case"))
  mm <- cbind(mm, sc[sel, , drop = FALSE])
  design <- model.matrix(as.formula(form), data = mm)
  if (is_counts) {
    fit <- eBayes(lmFit(voom(dge[, sel, drop = FALSE], design, plot = FALSE), design),
                  trend = TRUE, robust = TRUE)
  } else {
    fit <- eBayes(lmFit(ee, design), trend = TRUE, robust = TRUE)
  }
  tt <- topTable(fit, coef = "grpCase", number = Inf, sort.by = "P")
  tt$symbol <- E2S[sub("\\..*$", "", rownames(tt))]
  cat(sprintf("%-45s DEG=%5d / %5d = %6.2f%%\n", tag, sum(tt$adj.P.Val < 0.05, na.rm = TRUE),
              nrow(tt), 100 * sum(tt$adj.P.Val < 0.05, na.rm = TRUE) / nrow(tt)))
  tt
}

ALL <- dd$detail %in% c("TLE-HS", "ControlCortex", "ControlHippocampus")
CC  <- dd$detail %in% c("TLE-HS", "ControlCortex")

cat("=== all controls ===\n")
run(ALL, "~ grp", "M1 group")
run(ALL, "~ grp + factor(tissue)", "M2 + tissue")
run(ALL, "~ grp + astro+micro+oligo+neuro+endo+immune", "M3 + cell scores")
t4a <- run(ALL, "~ grp + factor(tissue) + astro+micro+oligo+neuro+endo+immune", "M4 + tissue + cell scores")

cat("=== cortex controls ===\n")
run(CC, "~ grp", "M1 group")
run(CC, "~ grp + factor(tissue)", "M2 + tissue")
run(CC, "~ grp + astro+micro+oligo+neuro+endo+immune", "M3 + cell scores")
t4b <- run(CC, "~ grp + factor(tissue) + astro+micro+oligo+neuro+endo+immune", "M4 + tissue + cell scores")

write.csv(t4a, file.path(OUT, "GSE256068_M4_all_controls.csv"), row.names = FALSE)
write.csv(t4b, file.path(OUT, "GSE256068_M4_cortex_controls.csv"), row.names = FALSE)
sig_a <- subset(t4a, adj.P.Val < 0.05)[, c("symbol","logFC","AveExpr","t","P.Value","adj.P.Val")]
sig_b <- subset(t4b, adj.P.Val < 0.05)[, c("symbol","logFC","AveExpr","t","P.Value","adj.P.Val")]
write.csv(sig_a, file.path(OUT, "residual_genes_all_controls.csv"), row.names = FALSE)
write.csv(sig_b, file.path(OUT, "residual_genes_cortex_controls.csv"), row.names = FALSE)
cat("\nresidual all:", nrow(sig_a), " cortex:", nrow(sig_b), "\n")
cat("top 15 (all controls):\n"); print(head(sig_a, 15))
