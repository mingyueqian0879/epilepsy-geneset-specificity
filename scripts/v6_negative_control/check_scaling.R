#!/usr/bin/env Rscript
# Does the M3/M4 discrepancy come from where the z-scoring is done?
# Convention A: z-score across all 162 samples, then subset (repo script 115).
# Convention B: subset first, then z-score within the analysed samples.
suppressMessages(library(limma))

EXPR <- commandArgs(TRUE)[1]
META <- commandArgs(TRUE)[2]
MAP  <- commandArgs(TRUE)[3]

con <- gzfile(EXPR, "rt"); hd <- readLines(con, n = 2); close(con)
s1 <- function(x) gsub('"', "", strsplit(trimws(x), "[[:space:],\t]+")[[1]])
coln <- c("gene", s1(hd[1]))
TAB <- read.table(gzfile(EXPR), header = FALSE, skip = 1, sep = "", quote = '"',
                  comment.char = "", col.names = coln, check.names = FALSE)
genes <- as.character(TAB[[1]])
E <- as.matrix(TAB[, -1, drop = FALSE]); storage.mode(E) <- "double"
rownames(E) <- sub("\\..*$", "", genes); rm(TAB)

txt <- readLines(META, warn = FALSE)
st <- grep("^\\^SAMPLE", txt); en <- c(st[-1] - 1, length(txt))
getf <- function(b, key) { m <- grep(paste0("^!", key, " = "), b, value = TRUE)
  if (!length(m)) return(NA_character_); trimws(sub(paste0("^!", key, " = "), "", m[1])) }
meta <- do.call(rbind, lapply(seq_along(st), function(k) {
  b <- txt[st[k]:en[k]]
  data.frame(col = getf(b, "Sample_description"),
             disease = trimws(sub("^.*disease state: ", "", grep("disease state: ", b, value = TRUE)[1])),
             tissue = trimws(sub("^.*tissue: ", "", grep("tissue: ", b, value = TRUE)[1])),
             stringsAsFactors = FALSE)
}))
meta <- meta[match(colnames(E), meta$col), ]
meta$group <- ifelse(meta$disease == "TLE-HS", "Case", "Control")

mp <- read.csv(MAP, stringsAsFactors = FALSE)
sy <- mp$symbol[match(rownames(E), mp$ensg)]
sy[is.na(sy)] <- rownames(E)[is.na(sy)]

MARK <- list(
 astro = c("GFAP","AQP4","SLC1A2","SLC1A3","ALDH1L1","GJA1","S100B","ALDOC","GLUL","SOX9","NFIA","NFIB","CD44","VIM"),
 micro = c("TMEM119","P2RY12","CX3CR1","AIF1","CD68","CSF1R","TREM2","TYROBP","C1QA","C1QB","C1QC","ITGAM","SPI1","CD14"),
 oligo = c("MBP","PLP1","MOG","MAG","CNP","MOBP","CLDN11","SOX10","OLIG1","OLIG2"),
 neuro = c("RBFOX3","SYP","SNAP25","NEFL","NEFM","MAP2","TUBB3","GRIN1","SLC17A7","GAD1","GAD2","SYT1","NEFH","STMN2","UCHL1"),
 endo  = c("CLDN5","PECAM1","VWF","CDH5","FLT1","KDR","TEK","ENG","ESAM"),
 immune= c("CD3D","CD3E","CD2","CD8A","CD4","MS4A1","CD79A","CD79B","IGHM","CD37","SELPLG","IKZF1","WAS","MNDA","PYCARD"))

scores <- function(Z) {
  out <- data.frame(row.names = colnames(Z))
  for (nm in names(MARK)) {
    idx <- which(toupper(sy) %in% MARK[[nm]])
    out[[nm]] <- colMeans(Z[idx, , drop = FALSE], na.rm = TRUE)
  }
  out
}

run <- function(sel, rhs, extra = NULL) {
  mm <- meta[sel, , drop = FALSE]
  cat("   [dbg] sel=", length(sel), " mm=", nrow(mm), " E=", ncol(E[, sel, drop=FALSE]),
      " grp NA=", sum(is.na(mm$group)), "
")
  mm$grp <- factor(mm$group, levels = c("Control", "Case"))
  if (!is.null(extra)) {
    ex <- if (nrow(extra) == length(sel)) extra else extra[sel, , drop = FALSE]
    mm <- cbind(mm, ex)
  }
  des <- model.matrix(as.formula(paste("~ grp", rhs)), data = mm)
  fit <- eBayes(lmFit(E[, sel, drop = FALSE], des), trend = TRUE, robust = TRUE)
  tt <- topTable(fit, coef = "grpCase", number = Inf, sort.by = "P")
  sum(tt$adj.P.Val < 0.05, na.rm = TRUE)
}

ALL <- which(meta$disease %in% c("TLE-HS", "ControlCortex", "ControlHippocampus"))
CC  <- which(meta$disease %in% c("TLE-HS", "ControlCortex"))
SF  <- paste0(" + ", paste(names(MARK), collapse = " + "))

cat("dim E", dim(E), "| meta", nrow(meta), "
"); print(table(meta$disease, useNA="ifany"))
cat("ALL", length(ALL), "CC", length(CC), "
")
Zall <- t(scale(t(E)))
scA  <- scores(Zall)
cat("A (z across 162)  all:", run(ALL, ""), run(ALL, " + factor(tissue)"),
    run(ALL, SF, scA), run(ALL, paste0(" + factor(tissue)", SF), scA), "\n")
cat("A (z across 162)  ctx:", run(CC, ""), run(CC, " + factor(tissue)"),
    run(CC, SF, scA), run(CC, paste0(" + factor(tissue)", SF), scA), "\n")

Zall <- t(scale(t(E[, ALL])));  scB_all <- scores(Zall)
cat("B (z within 91)   all:", run(ALL, ""), run(ALL, " + factor(tissue)"),
    run(ALL, SF, scB_all), run(ALL, paste0(" + factor(tissue)", SF), scB_all), "\n")

Zcc <- t(scale(t(E[, CC])));    scB_cc <- scores(Zcc)
cat("B (z within 78)   ctx:", run(CC, ""), run(CC, " + factor(tissue)"),
    run(CC, SF, scB_cc), run(CC, paste0(" + factor(tissue)", SF), scB_cc), "\n")

# difference that collapses to the same subspace? count panel sizes
cat("panel sizes:", sapply(MARK, function(g) sum(toupper(sy) %in% g)), "\n")
