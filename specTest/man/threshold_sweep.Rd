\name{threshold_sweep}
\alias{threshold_sweep}
\title{Sweep the differential-expression threshold within one dataset}
\description{
Holds the cohort, sample size, expression strata and gene sets fixed and
varies only the threshold that defines differential expression. At each target
background rate the top \code{pi * N} genes by p-value are declared
differentially expressed, and every gene set is tested against the exact
stratified null (hypergeometric mean and variance within expression strata).
}
\usage{
threshold_sweep(deg, sets, pi_grid = c(0.01, 0.02, 0.05, 0.1, 0.2, 0.3,
  0.45, 0.55), n_strata = 20, min_genes = 5, symbol_col = "symbol",
  p_col = "pvalue", expr_col = "baseMean", log2_expr = TRUE)
}
\arguments{
\item{deg}{A data.frame of differential-expression results, one row per gene.}
\item{sets}{A named list of gene sets (character vectors of gene symbols).}
\item{pi_grid}{Numeric vector of target background rates in (0, 1).}
\item{n_strata}{Number of expression strata (default 20).}
\item{min_genes}{Minimum number of set genes in the analysed universe
(default 5).}
\item{symbol_col, p_col, expr_col}{Column names for the gene symbol, the
p-value and the mean expression.}
\item{log2_expr}{Logical; log2-transform the expression column before
building strata (default \code{TRUE}).}
}
\value{
A data.frame with one row per (target rate, gene set) and columns
\code{pi_target}, \code{pi_real}, \code{set}, \code{n}, \code{obs},
\code{exp}, \code{Z}, \code{P} and \code{FDR}. \code{FDR} is the
Benjamini-Hochberg adjustment within each target rate.
}
\examples{
set.seed(1)
deg <- data.frame(
  symbol = paste0("G", 1:2000),
  pvalue = c(runif(200, 0, 0.01), runif(1800, 0.01, 1)),
  baseMean = exp(rnorm(2000, 4, 1.5))
)
sets <- list(up = paste0("G", 1:100), null = paste0("G", 1901:2000))
head(threshold_sweep(deg, sets, pi_grid = c(0.01, 0.05, 0.3)))
}
