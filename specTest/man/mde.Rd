\name{mde}
\alias{mde}
\title{Minimum detectable enrichment for a competitive gene-set test}
\description{
Computes the minimum detectable absolute enrichment (as a proportion of the
set) for a competitive gene-set test, given the background differential
expression rate \code{pi}, set size \code{k}, error rate and desired power.
}
\usage{
mde(pi, k, alpha = 0.05, n_tests = 1, power = 0.8, two_sided = TRUE)
}
\arguments{
\item{pi}{Background DE rate, in (0, 1).}
\item{k}{Gene-set size.}
\item{alpha}{Error rate (default 0.05).}
\item{n_tests}{Number of gene sets tested; the rank-1 Benjamini-Hochberg
threshold is \code{alpha / n_tests}.}
\item{power}{Desired power (default 0.8).}
\item{two_sided}{Logical; two-sided test (default \code{TRUE}).}
}
\value{
A data.frame with \code{pi}, \code{k}, \code{alpha}, \code{n_tests},
\code{power}, \code{z_alpha}, \code{mde_abs} (absolute, proportion units)
and \code{mde_rel} (relative to \code{pi}).
}
\examples{
mde(0.6, 100, alpha = 0.05, n_tests = 248, power = 0.5)
mde(0.015, 100, alpha = 0.05, n_tests = 248, power = 0.8)
}
