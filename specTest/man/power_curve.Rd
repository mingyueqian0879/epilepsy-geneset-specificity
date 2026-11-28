\name{power_curve}
\alias{power_curve}
\title{Analytic power curve for a competitive gene-set test}
\description{
Power is \code{1 - pnorm(z_alpha - eps * sqrt(k) / sqrt(pi * (1 - pi)))},
where \code{eps} is the absolute excess of DE genes in the set.
}
\usage{
power_curve(pi, k, eps = seq(0, 0.30, by = 0.01), alpha = 0.05,
  n_tests = 1, two_sided = TRUE)
}
\arguments{
\item{pi}{Background DE rate.}
\item{k}{Gene-set size.}
\item{eps}{Numeric vector of absolute excess values.}
\item{alpha}{Error rate.}
\item{n_tests}{Number of tests.}
\item{two_sided}{Logical.}
}
\value{
A data.frame with \code{pi}, \code{k}, \code{eps} and \code{power}.
}
\examples{
head(power_curve(0.6, 100, n_tests = 248))
}
