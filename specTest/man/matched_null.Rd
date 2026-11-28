\name{matched_null}
\alias{matched_null}
\title{Expression-matched permutation test for a gene set}
\description{
Stratifies genes by expression and draws, for each stratum, the same number of
genes as the set contributes to that stratum. The total number of DE genes
across strata forms one null replicate. The Z score is
(observed - mean(null)) / sd(null).
}
\usage{
matched_null(set, is_deg, expr, n_perm = 2000L, n_strata = 20L, seed = NULL)
}
\arguments{
\item{set}{Character vector of gene identifiers in the set.}
\item{is_deg}{Named logical or 0/1 vector of DE status.}
\item{expr}{Named numeric vector used for expression stratification.}
\item{n_perm}{Number of permutations (default 2000).}
\item{n_strata}{Number of expression strata (default 20).}
\item{seed}{Optional integer seed.}
}
\value{
A list with \code{observed}, \code{expected}, \code{sd}, \code{Z},
\code{p_emp}, \code{p_norm}, \code{n_set} and \code{n_perm}.
}
\examples{
set.seed(1)
g <- paste0("g", 1:2000)
expr <- stats::rnorm(2000); names(expr) <- g
is_deg <- stats::rbinom(2000, 1, 0.2); names(is_deg) <- g
matched_null(g[1:100], is_deg, expr, n_perm = 200, seed = 1)
}
