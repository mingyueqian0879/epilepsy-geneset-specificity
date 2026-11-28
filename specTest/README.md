# specTest

`specTest` is a small, dependency-light R package for **specificity testing of
gene-set associations** and for reporting the **minimum detectable enrichment
(MDE)** a design could have resolved.

It implements the framework described in *Global expression shifts collapse the
power of competitive gene-set tests* (in preparation):

- `mde()` — closed-form minimum detectable enrichment for a competitive
  gene-set test, as a function of the background DE rate `pi`, set size `k`,
  error rate and power.
- `matched_null()` — expression-stratified permutation test: draws, in each
  expression stratum, the same number of genes as the set contributes to that
  stratum, and returns an enrichment Z score.
- `power_curve()` — analytic power as a function of absolute enrichment.
- `spec_report()` — one call that returns the test, the background DE rate, the
  MDE and a verdict separating an informative negative result from an
  uninformative one.

## Install

```r
# from a local source directory
install.packages("specTest", repos = NULL, type = "source")
```

or, during development:

```r
# R CMD build specTest && R CMD INSTALL specTest_0.1.0.tar.gz
```

## Quick start

```r
library(specTest)

# 1. What could a 100-gene set have detected?
mde(pi = 0.60, k = 100, alpha = 0.05, n_tests = 248, power = 0.8)
#> mde_abs ~ 0.224 (22.4 percentage points), mde_rel ~ 0.37

# 2. Test a set against an expression-matched null
set.seed(1)
g <- paste0("g", 1:2000)
expr <- rnorm(2000); names(expr) <- g
is_deg <- rbinom(2000, 1, 0.2); names(is_deg) <- g

spec_report(g[1:100], is_deg, expr, n_perm = 2000, n_tests = 248)
```

## Design notes

- The test is **competitive**: the null is built from genes matched to the set
  on expression, not from the sign of the genome-wide shift.
- The MDE is reported in **absolute percentage points** and **relative to
  `pi`**; the absolute value is maximal near `pi = 0.5`, which is why the test
  is least informative exactly where the disease signal is strongest.
- `spec_report()` never calls a non-significant result "negative"; it returns
  `uninformative` when the observed excess is below the MDE.

## Status

v0.1.0 — reference implementation for the manuscript. API may change.
