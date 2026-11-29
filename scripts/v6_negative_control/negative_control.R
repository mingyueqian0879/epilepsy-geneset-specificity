#!/usr/bin/env Rscript
# Negative-control analysis for the GSE256068 composition model ladder.
#
# The manuscript's ladder is reproduced only when gene-wise z-scores are
# computed within the analysed subset (all 91 samples, or the 78 cortex
# samples), not across all 162 samples. This script follows that convention:
# every score, including the random-panel scores and the principal components,
# is computed inside the subset being fitted.
#
# Controls
#   1. Six random gene sets matched to the marker panels in size and in the
#      decile of mean expression, six scores per draw, B permutations.
#   2. Six expression principal components.
#
# Usage:
#   Rscript negative_control.R <matrix.csv.gz> <gsm.txt> <ref_m4.csv> <outdir> [B] [symbol_map.csv]

suppressMessages({
  library(limma)
  library(parallel)
})

args <- commandArgs(trailingOnly = TRUE)
EXPR <- args[[1]]
META <- args[[2]]
REF  <- args[[3]]
OUT  <- args[[4]]
B    <- if (length(args) >= 5) as.integer(args[[5]]) else 200
MAPFILE <- if (length(args) >= 6) args[[6]] else NA
set.seed(20261129)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## ---- matrix ---------------------------------------------------------------
cat("== reading matrix\n")
con <- gzfile(EXPR, "rt"); hd <- readLines(con, n = 2); close(con)
split1 <- function(x) gsub('"', "", strsplit(trimws(x), "[[:space:],\t]+")[[1]])
hdr <- split1(hd[1]); row1 <- split1(hd[2])
sep <- if (grepl("\t", hd[1])) "\t" else if (grepl(",", hd[1])) "," else ""
coln <- if (length(hdr) == length(row1) - 1) c("gene", hdr) else hdr
TAB <- read.table(gzfile(EXPR), header = FALSE, skip = 1, sep = sep,
                  quote = "\"", comment.char = "", col.names = coln,
                  check.names = FALSE)
genes <- as.character(TAB[[1]])
E <- as.matrix(TAB[, -1, drop = FALSE]); storage.mode(E) <- "double"
rownames(E) <- sub("\\..*$", "", genes)
rm(TAB)
cat("   dim:", paste(dim(E), collapse = " x "),
    "| range:", paste(round(range(E, na.rm = TRUE), 2), collapse = " to "), "\n")

## ---- metadata -------------------------------------------------------------
txt <- readLines(META, warn = FALSE)
st  <- grep("^\\^SAMPLE", txt)
en  <- c(st[-1] - 1, length(txt))
field <- function(block, key) {
  m <- grep(paste0("^!", key, " = "), block, value = TRUE)
  if (!length(m)) return(NA_character_)
  trimws(sub(paste0("^!", key, " = "), "", m[1]))
}
charval <- function(block, key) {
  m <- grep("^!Sample_characteristics_ch1 = ", block, value = TRUE)
  m <- trimws(sub("^!Sample_characteristics_ch1 = ", "", m))
  hit <- m[grepl(paste0("^", key, ": "), m)]
  if (!length(hit)) return(NA_character_)
  trimws(sub(paste0("^", key, ": "), "", hit[1]))
}
meta <- do.call(rbind, lapply(seq_along(st), function(k) {
  b <- txt[st[k]:en[k]]
  data.frame(
    gsm = field(b, "Sample_geo_accession"),
    sample = field(b, "Sample_title"),
    matrix_col = field(b, "Sample_description"),
    tissue = charval(b, "tissue"),
    disease = charval(b, "disease state"),
    stringsAsFactors = FALSE)
}))
meta$group  <- ifelse(meta$disease == "TLE-HS", "Case", "Control")
meta$detail <- meta$disease

cn <- colnames(E)
if (all(cn %in% meta$matrix_col)) {
  meta <- meta[match(cn, meta$matrix_col), ]
} else if (all(cn %in% meta$gsm)) {
  meta <- meta[match(cn, meta$gsm), ]
} else if (all(cn %in% meta$sample)) {
  meta <- meta[match(cn, meta$sample), ]
} else stop("cannot match matrix columns to GSM metadata")
stopifnot(nrow(meta) == ncol(E), !anyNA(meta$tissue))
cat("   samples:", nrow(meta), "\n"); print(table(meta$detail, meta$tissue))

## ---- symbols --------------------------------------------------------------
E <- E[rowSums(is.finite(E)) == ncol(E), , drop = FALSE]
ids <- rownames(E)
if (!is.na(MAPFILE)) {
  mp <- read.csv(MAPFILE, stringsAsFactors = FALSE)
  sym <- mp$symbol[match(ids, mp$ensg)]
  sym[is.na(sym)] <- ids[is.na(sym)]
} else {
  suppressMessages(library(org.Hs.eg.db))
  sym <- mapIds(org.Hs.eg.db, keys = ids, column = "SYMBOL",
                keytype = "ENSEMBL", multiVals = "first")
  sym[is.na(sym)] <- ids[is.na(sym)]
}
cat("   genes analysed:", nrow(E), "\n")

MARK <- list(
  astro  = c("GFAP","AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","S100B","ALDOC",
             "GLUL","SOX9","NFIA","NFIB","CD44","VIM"),
  micro  = c("TMEM119","P2RY12","CX3CR1","AIF1","CD68","CSF1R","TREM2","TYROBP",
             "C1QA","C1QB","C1QC","ITGAM","SPI1","CD14"),
  oligo  = c("MBP","PLP1","MOG","MAG","CNP","MOBP","CLDN11","SOX10","OLIG1","OLIG2"),
  neuro  = c("RBFOX3","SYP","SNAP25","NEFL","NEFM","MAP2","TUBB3","GRIN1",
             "SLC17A7","GAD1","GAD2","SYT1","NEFH","STMN2","UCHL1"),
  endo   = c("CLDN5","PECAM1","VWF","CDH5","FLT1","KDR","TEK","ENG","ESAM"),
  immune = c("CD3D","CD3E","CD2","CD8A","CD4","MS4A1","CD79A","CD79B","IGHM",
             "CD37","SELPLG","IKZF1","WAS","MNDA","PYCARD"))
panel_idx <- lapply(MARK, function(g) which(sym %in% g))
cat("   panel sizes:", sapply(panel_idx, length), "\n")

## scores computed inside the analysed subset (this is what reproduces Table 2)
scores_in <- function(idx_list, sel) {
  Zs <- t(scale(t(E[, sel, drop = FALSE])))
  out <- sapply(idx_list, function(i) colMeans(Zs[i, , drop = FALSE], na.rm = TRUE))
  as.data.frame(out)
}

fit_count <- function(sel, rhs, idx_list = NULL, extra = NULL) {
  mm <- meta[sel, , drop = FALSE]
  mm$grp <- factor(mm$group, levels = c("Control", "Case"))
  if (!is.null(idx_list)) {
    sc <- scores_in(idx_list, sel)
    names(sc) <- paste0("s_", names(idx_list))
    mm <- cbind(mm, sc)
  }
  if (!is.null(extra)) mm <- cbind(mm, extra)
  des <- model.matrix(as.formula(paste("~ grp", rhs)), data = mm)
  fit <- eBayes(lmFit(E[, sel, drop = FALSE], des), trend = TRUE, robust = TRUE)
  tt <- topTable(fit, coef = "grpCase", number = Inf, sort.by = "P")
  sum(tt$adj.P.Val < 0.05, na.rm = TRUE)
}

ALL <- which(meta$detail %in% c("TLE-HS", "ControlCortex", "ControlHippocampus"))
CC  <- which(meta$detail %in% c("TLE-HS", "ControlCortex"))
SF  <- " + s_astro + s_micro + s_oligo + s_neuro + s_endo + s_immune"

cat("\n== observed ladder (validation)\n")
obs <- data.frame()
for (tag in c("all", "cortex")) {
  sel <- if (tag == "all") ALL else CC
  n1 <- fit_count(sel, "")
  n2 <- fit_count(sel, " + factor(tissue)")
  n3 <- fit_count(sel, SF, panel_idx)
  n4 <- fit_count(sel, paste0(" + factor(tissue)", SF), panel_idx)
  obs <- rbind(obs, data.frame(set = tag, model = c("M1","M2","M3","M4"),
                               nDE = c(n1, n2, n3, n4)))
  cat(sprintf("   %-6s %6d %6d %6d %6d\n", tag, n1, n2, n3, n4))
}
write.csv(obs, file.path(OUT, "observed_ladder.csv"), row.names = FALSE)

## ---- control 1 ------------------------------------------------------------
mu  <- rowMeans(E, na.rm = TRUE)
brk <- unique(quantile(mu, 0:10 / 10))
dec <- cut(mu, breaks = brk, include.lowest = TRUE, labels = FALSE)
marker_genes <- unique(unlist(MARK))
pool <- setdiff(seq_along(sym), which(sym %in% marker_genes))

make_draw <- function() {
  used <- integer(0); out <- vector("list", length(panel_idx)); names(out) <- names(panel_idx)
  for (nm in names(panel_idx)) {
    ii <- panel_idx[[nm]]; dd <- dec[ii]; picked <- integer(0)
    for (d in unique(dd)) {
      need <- sum(dd == d)
      cand <- pool[dec[pool] == d & !(pool %in% used)]
      if (length(cand) < need) cand <- pool[!(pool %in% used)]
      take <- sample(cand, need); picked <- c(picked, take); used <- c(used, take)
    }
    out[[nm]] <- picked
  }
  out
}

cat("\n== control 1: ", B, " random panel draws\n", sep = "")
draws <- lapply(seq_len(B), function(i) make_draw())
PERMFILE <- file.path(OUT, "permutation_results.csv")
if (file.exists(PERMFILE) && nrow(read.csv(PERMFILE)) >= B) {
  perm <- read.csv(PERMFILE)
  cat("   reusing", nrow(perm), "saved draws\n")
} else {
  cl <- makeCluster(max(1, min(4, detectCores() - 1)))
  clusterExport(cl, c("E", "meta", "ALL", "CC", "fit_count", "scores_in", "draws", "SF"),
                envir = environment())
  clusterEvalQ(cl, suppressMessages(library(limma)))
  t0 <- Sys.time()
  res <- parLapply(cl, seq_len(B), function(i) {
    c(M3_all = fit_count(ALL, SF, draws[[i]]),
      M4_all = fit_count(ALL, paste0(" + factor(tissue)", SF), draws[[i]]),
      M3_cc  = fit_count(CC,  SF, draws[[i]]),
      M4_cc  = fit_count(CC,  paste0(" + factor(tissue)", SF), draws[[i]]))
  })
  stopCluster(cl)
  cat("   elapsed:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
  perm <- as.data.frame(do.call(rbind, res)); perm$draw <- seq_len(B)
  write.csv(perm, PERMFILE, row.names = FALSE)
}

## ---- control 2 ------------------------------------------------------------
cat("\n== control 2: six principal components\n")
pc_res <- data.frame()
for (tag in c("all", "cortex")) {
  sel <- if (tag == "all") ALL else CC
  Zs <- t(scale(t(E[, sel, drop = FALSE])))
  pcs <- as.data.frame(prcomp(t(Zs), center = TRUE, scale. = FALSE)$x[, 1:6])
  n3 <- fit_count(sel, " + PC1 + PC2 + PC3 + PC4 + PC5 + PC6", extra = pcs)
  n4 <- fit_count(sel, " + factor(tissue) + PC1 + PC2 + PC3 + PC4 + PC5 + PC6", extra = pcs)
  pc_res <- rbind(pc_res, data.frame(set = tag, model = c("M3","M4"), nDE = c(n3, n4)))
  cat(sprintf("   %-6s PC M3=%d M4=%d\n", tag, n3, n4))
}
write.csv(pc_res, file.path(OUT, "pc_control.csv"), row.names = FALSE)

## ---- variance explained ----------------------------------------------------
mean_r2 <- function(sel, covs = NULL) {
  Y <- t(E[, sel, drop = FALSE])
  mm <- meta[sel, , drop = FALSE]
  mm$grp <- factor(mm$group, levels = c("Control", "Case"))
  X <- model.matrix(~ grp, data = mm)
  if (!is.null(covs)) X <- cbind(X, as.matrix(covs))
  Bm <- solve(crossprod(X), crossprod(X, Y))
  R <- Y - X %*% Bm
  rss <- colSums(R^2); tss <- colSums((Y - rep(colMeans(Y), each = nrow(Y)))^2)
  mean(1 - rss / tss, na.rm = TRUE)
}

Sel <- ALL
sc_real <- scores_in(panel_idx, Sel); names(sc_real) <- paste0("s_", names(panel_idx))
rnd1 <- scores_in(draws[[1]], Sel); names(rnd1) <- paste0("s_", names(draws[[1]]))
Zs <- t(scale(t(E[, Sel, drop = FALSE])))
pcs1 <- as.data.frame(prcomp(t(Zs), center = TRUE, scale. = FALSE)$x[, 1:6])
r2tab <- data.frame(
  covariate = c("group only", "group + tissue", "group + cell scores",
                "group + tissue + cell scores", "group + six random scores",
                "group + six principal components"),
  mean_R2 = c(mean_r2(Sel),
              mean_r2(Sel, model.matrix(~ factor(meta$tissue[Sel]))[, -1, drop = FALSE]),
              mean_r2(Sel, sc_real),
              mean_r2(Sel, cbind(model.matrix(~ factor(meta$tissue[Sel]))[, -1, drop = FALSE], sc_real)),
              mean_r2(Sel, rnd1),
              mean_r2(Sel, pcs1)))
write.csv(r2tab, file.path(OUT, "variance_explained.csv"), row.names = FALSE)
print(r2tab)

## ---- summary ---------------------------------------------------------------
summ <- data.frame()
for (tag in c("all", "cortex")) {
  for (m in c("M3", "M4")) {
    col <- paste0(m, "_", ifelse(tag == "all", "all", "cc"))
    o <- obs$nDE[obs$set == tag & obs$model == m]
    v <- perm[[col]]
    summ <- rbind(summ, data.frame(
      set = tag, model = m, observed = o,
      null_median = median(v), null_q025 = quantile(v, .025),
      null_q975 = quantile(v, .975), null_min = min(v),
      n_le = sum(v <= o),
      p_lower = (1 + sum(v <= o)) / (B + 1)))
  }
}
write.csv(summ, file.path(OUT, "summary.csv"), row.names = FALSE)
cat("\n== summary\n"); print(summ)
cat("\ndone\n")
