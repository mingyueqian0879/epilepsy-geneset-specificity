#!/usr/bin/env Rscript
# Region-matched sensitivity analysis for GSE256068.
# Cases are all temporal; 4 of the 14 cortex controls are temporal. This script
# fits M1 and M3 on that truly region-matched subset, and repeats the matched
# random-panel control there.
suppressMessages({library(limma); library(parallel)})
args <- commandArgs(TRUE)
EXPR <- args[[1]]; META <- args[[2]]; MAP <- args[[3]]; OUT <- args[[4]]
B <- if (length(args) >= 5) as.integer(args[[5]]) else 200
set.seed(20261129)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

con <- gzfile(EXPR, "rt"); hd <- readLines(con, n = 2); close(con)
s1 <- function(x) gsub('"', "", strsplit(trimws(x), "[[:space:],\t]+")[[1]])
coln <- c("gene", s1(hd[1]))
TAB <- read.table(gzfile(EXPR), header = FALSE, skip = 1, sep = "", quote = '"',
                  comment.char = "", col.names = coln, check.names = FALSE)
genes <- as.character(TAB[[1]])
E <- as.matrix(TAB[, -1, drop = FALSE]); storage.mode(E) <- "double"
rownames(E) <- sub("\\..*$", "", genes); rm(TAB)
E <- E[rowSums(is.finite(E)) == ncol(E), , drop = FALSE]

txt <- readLines(META, warn = FALSE)
st <- grep("^\\^SAMPLE", txt); en <- c(st[-1] - 1, length(txt))
getf <- function(b, key) { m <- grep(paste0("^!", key, " = "), b, value = TRUE)
  if (!length(m)) return(NA_character_); trimws(sub(paste0("^!", key, " = "), "", m[1])) }
charv <- function(b, key) { m <- grep("^!Sample_characteristics_ch1 = ", b, value = TRUE)
  m <- trimws(sub("^!Sample_characteristics_ch1 = ", "", m)); h <- m[grepl(paste0("^", key, ": "), m)]
  if (!length(h)) return(NA_character_); trimws(sub(paste0("^", key, ": "), "", h[1])) }
meta <- do.call(rbind, lapply(seq_along(st), function(k) {
  b <- txt[st[k]:en[k]]
  data.frame(col = getf(b, "Sample_description"), disease = charv(b, "disease state"),
             tissue = charv(b, "tissue"), stringsAsFactors = FALSE)
}))
meta <- meta[match(colnames(E), meta$col), ]
meta$group <- ifelse(meta$disease == "TLE-HS", "Case", "Control")

mp <- read.csv(MAP, stringsAsFactors = FALSE)
sym <- mp$symbol[match(rownames(E), mp$ensg)]; sym[is.na(sym)] <- rownames(E)[is.na(sym)]

MARK <- list(
 astro = c("GFAP","AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","S100B","ALDOC","GLUL","SOX9","NFIA","NFIB","CD44","VIM"),
 micro = c("TMEM119","P2RY12","CX3CR1","AIF1","CD68","CSF1R","TREM2","TYROBP","C1QA","C1QB","C1QC","ITGAM","SPI1","CD14"),
 oligo = c("MBP","PLP1","MOG","MAG","CNP","MOBP","CLDN11","SOX10","OLIG1","OLIG2"),
 neuro = c("RBFOX3","SYP","SNAP25","NEFL","NEFM","MAP2","TUBB3","GRIN1","SLC17A7","GAD1","GAD2","SYT1","NEFH","STMN2","UCHL1"),
 endo  = c("CLDN5","PECAM1","VWF","CDH5","FLT1","KDR","TEK","ENG","ESAM"),
 immune= c("CD3D","CD3E","CD2","CD8A","CD4","MS4A1","CD79A","CD79B","IGHM","CD37","SELPLG","IKZF1","WAS","MNDA","PYCARD"))
panel_idx <- lapply(MARK, function(g) which(sym %in% g))

scores_in <- function(idx_list, sel) {
  Zs <- t(scale(t(E[, sel, drop = FALSE])))
  as.data.frame(sapply(idx_list, function(i) colMeans(Zs[i, , drop = FALSE], na.rm = TRUE)))
}
fit_count <- function(sel, rhs, idx_list = NULL) {
  mm <- meta[sel, , drop = FALSE]
  mm$grp <- factor(mm$group, levels = c("Control", "Case"))
  if (!is.null(idx_list)) { sc <- scores_in(idx_list, sel); names(sc) <- paste0("s_", names(idx_list)); mm <- cbind(mm, sc) }
  des <- model.matrix(as.formula(paste("~ grp", rhs)), data = mm)
  fit <- eBayes(lmFit(E[, sel, drop = FALSE], des), trend = TRUE, robust = TRUE)
  tt <- topTable(fit, coef = "grpCase", number = Inf, sort.by = "P")
  sum(tt$adj.P.Val < 0.05, na.rm = TRUE)
}

temporal <- which(meta$tissue == "Temporal")
cases <- which(meta$disease == "TLE-HS")
ctrl_cortex <- which(meta$disease == "ControlCortex")
ctrl_temp <- intersect(ctrl_cortex, temporal)
sel <- c(cases, ctrl_temp)
cat("cases:", length(cases), "temporal controls:", length(ctrl_temp), "total:", length(sel), "\n")

SF <- " + s_astro + s_micro + s_oligo + s_neuro + s_endo + s_immune"
n1 <- fit_count(sel, "")
n3 <- fit_count(sel, SF, panel_idx)

# random-panel null for M3 on the same subset
mu <- rowMeans(E, na.rm = TRUE); brk <- unique(quantile(mu, 0:10 / 10))
dec <- cut(mu, breaks = brk, include.lowest = TRUE, labels = FALSE)
pool <- setdiff(seq_along(sym), which(sym %in% unique(unlist(MARK))))
make_draw <- function() {
  used <- integer(0); out <- vector("list", length(panel_idx)); names(out) <- names(panel_idx)
  for (nm in names(panel_idx)) {
    ii <- panel_idx[[nm]]; dd <- dec[ii]; picked <- integer(0)
    for (d in unique(dd)) {
      need <- sum(dd == d); cand <- pool[dec[pool] == d & !(pool %in% used)]
      if (length(cand) < need) cand <- pool[!(pool %in% used)]
      take <- sample(cand, need); picked <- c(picked, take); used <- c(used, take)
    }
    out[[nm]] <- picked
  }
  out
}
draws <- lapply(seq_len(B), function(i) make_draw())
cl <- makeCluster(max(1, min(4, detectCores() - 1)))
clusterExport(cl, c("E","meta","fit_count","scores_in","draws","sel","SF"), envir = environment())
clusterEvalQ(cl, suppressMessages(library(limma)))
null <- unlist(parLapply(cl, seq_len(B), function(i) fit_count(sel, SF, draws[[i]])))
stopCluster(cl)

res <- data.frame(
  analysis = c("region-matched subset (64 cases, 4 temporal controls)"),
  n_cases = length(cases), n_controls = length(ctrl_temp),
  M1 = n1, M3 = n3,
  null_median = median(null), null_q025 = quantile(null, .025), null_q975 = quantile(null, .975),
  p = (1 + sum(null <= n3)) / (B + 1))
write.csv(res, file.path(OUT, "region_sensitivity.csv"), row.names = FALSE)
write.csv(data.frame(draw = seq_len(B), nDE = null), file.path(OUT, "region_null.csv"), row.names = FALSE)
print(res)
