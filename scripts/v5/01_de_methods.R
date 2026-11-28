# ============================================================
# Route A / P0-1 + P0-3
# Four epilepsy cohorts x three DE methods (limma-voom, edgeR-QL, DESeq2)
# plus GSE256068 region-matched sensitivity models.
# Outputs: out/de_method_sensitivity.csv, out/deg_vectors/*.rds
# ============================================================
suppressMessages({
  library(limma); library(edgeR); library(DESeq2); library(data.table)
})
set.seed(20261127)

BASE <- "D:/Deepseek/BIB_submission_20260923/10_RouteA_20261127"
MVP  <- "D:/Deepseek/临时文件夹/epilepsy_MVP"
source(file.path(BASE, "scripts/read_mat.R"))
OUT  <- file.path(BASE, "out"); dir.create(OUT, showWarnings = FALSE)
VEC  <- file.path(OUT, "deg_vectors"); dir.create(VEC, showWarnings = FALSE)

MAP <- fread(file.path(MVP, "out/multi/ensg2symbol_gencode.csv"))
setkey(MAP, ensg)

read_design <- function(acc) {
  d <- fread(file.path(MVP, "out/multi", paste0(acc, "_design.csv")))
  d[, sample := as.character(sample)]
  d
}

map_symbol <- function(ensg) {
  e <- sub("\\..*$", "", ensg)
  MAP[.(e), on = "ensg", symbol]
}

# ---- generic runners ---------------------------------------
run_limma_log2 <- function(e, grp, covar = NULL) {
  design <- model.matrix(~ grp)
  if (!is.null(covar)) design <- model.matrix(~ grp + covar)
  fit <- eBayes(lmFit(e, design), trend = TRUE, robust = TRUE)
  tt <- topTable(fit, coef = "grpCase", number = Inf, sort.by = "P")
  list(tt = tt, n = sum(tt$adj.P.Val < 0.05), tested = nrow(tt))
}

run_limma_voom <- function(cnt, grp, covar = NULL) {
  keep <- filterByExpr(cnt, group = grp)
  dge <- DGEList(counts = cnt[keep, , drop = FALSE], group = grp)
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~ grp)
  if (!is.null(covar)) design <- model.matrix(~ grp + covar)
  vm <- voom(dge, design, plot = FALSE)
  fit <- eBayes(lmFit(vm, design), trend = TRUE, robust = TRUE)
  tt <- topTable(fit, coef = "grpCase", number = Inf, sort.by = "P")
  list(tt = tt, n = sum(tt$adj.P.Val < 0.05), tested = nrow(tt))
}

run_edger_ql <- function(cnt, grp, covar = NULL) {
  keep <- filterByExpr(cnt, group = grp)
  dge <- DGEList(counts = cnt[keep, , drop = FALSE], group = grp)
  dge <- calcNormFactors(dge, method = "TMM")
  design <- model.matrix(~ grp)
  if (!is.null(covar)) design <- model.matrix(~ grp + covar)
  fit <- glmQLFit(dge, design, robust = TRUE)
  tt <- topTags(glmQLFTest(fit, coef = "grpCase"), n = Inf)$table
  list(tt = tt, n = sum(tt$FDR < 0.05), tested = nrow(tt))
}

run_deseq2 <- function(cnt, grp, covar = NULL) {
  keep <- filterByExpr(cnt, group = grp)
  cnt <- cnt[keep, , drop = FALSE]
  coldata <- data.frame(grp = grp)
  if (!is.null(covar)) coldata$covar <- covar
  formula <- if (is.null(covar)) ~ grp else ~ grp + covar
  dds <- DESeqDataSetFromMatrix(cnt, coldata, formula)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, alpha = 0.05)
  list(tt = as.data.frame(res), n = sum(res$padj < 0.05, na.rm = TRUE),
       tested = sum(!is.na(res$padj)))
}

save_vec <- function(tt, tag, id_col = "ensg") {
  tt <- as.data.frame(tt)
  tt$ensg <- sub("\\..*$", "", rownames(tt))
  tt$symbol <- map_symbol(tt$ensg)
  saveRDS(tt, file.path(VEC, paste0(tag, ".rds")))
}

records <- list()
add <- function(acc, model, method, res, n_case, n_ctrl, note = "") {
  records[[length(records) + 1]] <<- data.frame(
    cohort = acc, model = model, method = method,
    n_case = n_case, n_ctrl = n_ctrl, genes_tested = res$tested,
    deg = res$n, deg_rate = round(100 * res$n / res$tested, 2), note = note)
}

# ============================================================
# GSE213488 (grey matter, raw counts, 13 vs 4)
# ============================================================
acc <- "GSE213488"
d <- read_design(acc)
cnt <- read_mat(file.path(MVP, "data/multi/GSE213488_grey_matter_count.csv.gz"))
storage.mode(cnt) <- "double"
d <- d[sample %in% colnames(cnt)]
cnt <- cnt[, d$sample, drop = FALSE]
grp <- factor(d$group, levels = c("Control", "Case"))
cat("\n== GSE213488 ==", dim(cnt), " cases", sum(grp == "Case"), "ctrl", sum(grp == "Control"), "\n")
r1 <- run_limma_voom(cnt, grp); add(acc, "primary", "limma-voom", r1, sum(grp=="Case"), sum(grp=="Control"))
r2 <- run_edger_ql(cnt, grp);  add(acc, "primary", "edgeR-QL", r2, sum(grp=="Case"), sum(grp=="Control"))
r3 <- run_deseq2(cnt, grp);    add(acc, "primary", "DESeq2", r3, sum(grp=="Case"), sum(grp=="Control"))
save_vec(r1$tt, "GSE213488_limma"); save_vec(r2$tt, "GSE213488_edger"); save_vec(r3$tt, "GSE213488_deseq2")

# ============================================================
# GSE128300 (raw counts, 20 vs 8)
# ============================================================
acc <- "GSE128300"
d <- read_design(acc)
cnt <- read_mat(file.path(MVP, "data/multi/GSE128300_RNAstrandedRev_simp_2019.mx.txt.gz"))
storage.mode(cnt) <- "double"
d <- d[sample %in% colnames(cnt)]
cnt <- cnt[, d$sample, drop = FALSE]
grp <- factor(d$group, levels = c("Control", "Case"))
cat("\n== GSE128300 ==", dim(cnt), " cases", sum(grp == "Case"), "ctrl", sum(grp == "Control"), "\n")
r1 <- run_limma_voom(cnt, grp); add(acc, "primary", "limma-voom", r1, sum(grp=="Case"), sum(grp=="Control"))
r2 <- run_edger_ql(cnt, grp);  add(acc, "primary", "edgeR-QL", r2, sum(grp=="Case"), sum(grp=="Control"))
r3 <- run_deseq2(cnt, grp);    add(acc, "primary", "DESeq2", r3, sum(grp=="Case"), sum(grp=="Control"))
save_vec(r1$tt, "GSE128300_limma"); save_vec(r2$tt, "GSE128300_edger"); save_vec(r3$tt, "GSE128300_deseq2")

# ============================================================
# GSE272142 (raw counts, 6 vs 6)
# ============================================================
acc <- "GSE272142"
d <- read_design(acc)
x <- as.data.frame(readxl::read_excel(file.path(MVP, "data/multi/GSE272142_genes.rawcount.anno.xlsx")))
rownames(x) <- x[[1]]
cnt <- as.matrix(x[, d$sample]); storage.mode(cnt) <- "double"
grp <- factor(d$group, levels = c("Control", "Case"))
cat("\n== GSE272142 ==", dim(cnt), " cases", sum(grp == "Case"), "ctrl", sum(grp == "Control"), "\n")
r1 <- run_limma_voom(cnt, grp); add(acc, "primary", "limma-voom", r1, sum(grp=="Case"), sum(grp=="Control"))
r2 <- run_edger_ql(cnt, grp);  add(acc, "primary", "edgeR-QL", r2, sum(grp=="Case"), sum(grp=="Control"))
r3 <- run_deseq2(cnt, grp);    add(acc, "primary", "DESeq2", r3, sum(grp=="Case"), sum(grp=="Control"))
save_vec(r1$tt, "GSE272142_limma"); save_vec(r2$tt, "GSE272142_edger"); save_vec(r3$tt, "GSE272142_deseq2")

# ============================================================
# GSE256068 — log2 matrix for limma, all region models
# ============================================================
acc <- "GSE256068"
d <- read_design(acc)
e <- read_mat(file.path(MVP, "out/multi/GSE256068_expr.tsv"))
e <- e[, d$sample, drop = FALSE]
e <- e[rowSums(is.finite(e)) == ncol(e), , drop = FALSE]
cat("\n== GSE256068 log2 ==", dim(e), "\n")

models <- list(
  M1_all_noCov   = list(sub = d$detail %in% c("TLE-HS","ControlCortex","ControlHippocampus"), cov = NULL),
  M2_all_tissue  = list(sub = d$detail %in% c("TLE-HS","ControlCortex","ControlHippocampus"), cov = "tissue"),
  M3_cortex_noCov= list(sub = d$detail %in% c("TLE-HS","ControlCortex"), cov = NULL),
  M4_cortex_tissue=list(sub = d$detail %in% c("TLE-HS","ControlCortex"), cov = "tissue"),
  M5_temporalOnly= list(sub = d$detail %in% c("TLE-HS","ControlCortex") & d$tissue == "Temporal", cov = NULL)
)
for (mn in names(models)) {
  m <- models[[mn]]
  dd <- d[m$sub]
  grp <- factor(dd$group, levels = c("Control","Case"))
  covar <- if (is.null(m$cov)) NULL else factor(dd[[m$cov]])
  if (!is.null(covar) && nlevels(covar) < 2) covar <- NULL
  r <- tryCatch(run_limma_log2(e[, dd$sample, drop = FALSE], grp, covar),
                error = function(err) NULL)
  if (is.null(r)) { cat("  ", mn, "FAILED\n"); next }
  cat(sprintf("  %-16s n=%d/%d tested=%d DEG=%d (%.2f%%)\n", mn,
              sum(grp=="Case"), sum(grp=="Control"), r$tested, r$n, 100*r$n/r$tested))
  add(acc, mn, "limma-log2", r, sum(grp=="Case"), sum(grp=="Control"),
      note = if (is.null(covar)) "no covariate" else paste("covar:", m$cov))
  save_vec(r$tt, paste0("GSE256068_", mn, "_limma"))
}

# ============================================================
# GSE256068 — raw counts, if assembled download exists
# NOTE (2026-11-27): GEO deposits only log2 values under both
# `GSE256068_processed_data.csv.gz` and `GSE256068_raw_data.csv.gz`
# (first rows are 5.48 / -1.14, not counts). Count-based methods
# are therefore NOT applicable to this cohort; see
# DATA_NOTE_GSE256068.md. This block is kept for the case where a
# genuine count matrix is supplied by the authors.
# ============================================================
raw_path <- file.path(BASE, "data/GSE256068_raw_ncbi.csv.gz")
if (file.exists(raw_path) && file.info(raw_path)$size > 30e6) {
  cat("\n== GSE256068 raw counts ==\n")
  cn <- fread(raw_path, nrows = 1, header = FALSE)
  rc <- fread(raw_path, header = FALSE, skip = 1)
  # first column is quoted gene id; fread strips quotes
  genes <- rc[[1]]
  rc <- as.matrix(rc[, -1]); storage.mode(rc) <- "double"
  colnames(rc) <- as.character(cn)
  rownames(rc) <- genes
  rc <- rc[, d$sample, drop = FALSE]
  for (mn in names(models)) {
    m <- models[[mn]]; dd <- d[m$sub]
    grp <- factor(dd$group, levels = c("Control","Case"))
    covar <- if (is.null(m$cov)) NULL else factor(dd[[m$cov]])
    if (!is.null(covar) && nlevels(covar) < 2) covar <- NULL
    rr <- rc[, dd$sample, drop = FALSE]
    r2 <- tryCatch(run_edger_ql(rr, grp, covar), error = function(e) NULL)
    r3 <- tryCatch(run_deseq2(rr, grp, covar), error = function(e) NULL)
    if (!is.null(r2)) { cat(sprintf("  %-16s edgeR-QL DEG=%d\n", mn, r2$n))
      add(acc, mn, "edgeR-QL", r2, sum(grp=="Case"), sum(grp=="Control")) ; save_vec(r2$tt, paste0("GSE256068_", mn, "_edger")) }
    if (!is.null(r3)) { cat(sprintf("  %-16s DESeq2  DEG=%d\n", mn, r3$n))
      add(acc, mn, "DESeq2", r3, sum(grp=="Case"), sum(grp=="Control")); save_vec(r3$tt, paste0("GSE256068_", mn, "_deseq2")) }
  }
} else {
  cat("\n[GSE256068: GEO deposits only log2 values (processed and raw files); DESeq2/edgeR not applicable]\n")
}

# ---- write summary -----------------------------------------
S <- do.call(rbind, records)
write.csv(S, file.path(OUT, "de_method_sensitivity.csv"), row.names = FALSE)
cat("\n================ SUMMARY ================\n")
print(S, row.names = FALSE)
