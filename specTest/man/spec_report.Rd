\name{spec_report}
\alias{spec_report}
\title{One-call specificity report for a gene set}
\description{
Runs the expression-matched test and adds the background DE rate, the minimum
detectable enrichment at the requested power, and a verdict that distinguishes
an informative negative result from an uninformative one.
}
\usage{
spec_report(set, is_deg, expr, alpha = 0.05, n_tests = 248, power = 0.8, ...)
}
\arguments{
\item{set}{Character vector of genes in the set.}
\item{is_deg}{Named logical or 0/1 vector of DE status.}
\item{expr}{Named numeric vector used for expression stratification.}
\item{alpha}{Error rate (default 0.05).}
\item{n_tests}{Number of gene sets tested (default 248).}
\item{power}{Power for the MDE (default 0.8).}
\item{...}{Passed to \code{\link{matched_null}}.}
}
\value{
A list with the \code{matched_null} fields plus \code{pi}, \code{mde_abs},
\code{mde_rel}, \code{z_alpha}, \code{excess} and \code{verdict}.
}
\examples{
set.seed(1)
g <- paste0("g", 1:2000)
expr <- stats::rnorm(2000); names(expr) <- g
is_deg <- stats::rbinom(2000, 1, 0.2); names(is_deg) <- g
spec_report(g[1:100], is_deg, expr, n_perm = 200, seed = 1)$verdict
}
