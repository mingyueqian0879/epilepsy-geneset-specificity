# Mapping from the v5 manuscript to code and result tables

Manuscript: *Detection limits of competitive gene-set tests: background
differential-expression rate, threshold choice, and a minimum reporting standard*
(Bioinformatics, Original Paper). Release v1.1.0, 28 November 2026.

All scripts are in `scripts/v5/` and were run with R 4.6.1 and Python 3.12.
Each script sets its input and output paths in a block at the top; edit those
two lines before running on another machine. Random seeds are 20261127
(simulation) and 20261128 (gene-set analysis and threshold sweep).

| Manuscript section | Script | Result table |
|---|---|---|
| 2.5, 2.7; Table 2 | `01_de_methods.R` | `results/v5/de_method_sensitivity.csv`, `Table_de_methods.csv` |
| 2.2; Figure 2 | `specTest::power_curve()` | analytic; no table |
| 2.3; Figure 3; Table S1 | `02_mde_simulation.R` | `results/v5/mde_simulation_summary.csv` |
| 2.3 (null calibration) | `03_null_calibration.R` | printed to log |
| 2.5, 2.6; Table 1; Figures 5–6 | `04_geneset_analysis.R` | `results/v5/geneset_primary.csv`, `geneset_summary.csv`, `geneset_candidates.csv` |
| 2.4; Figure 4 | `05_pi_sweep.R` | `results/v5/pi_sweep_summary.csv`, `pi_sweep_all_sets.csv.gz` |
| 2.8; Table 3; Figure 8; Table S4 | `04_geneset_analysis.R` + audit table | `results/v5/P1-2_full_audit.csv` |
| Table S2 | `01_de_methods.R` | `results/v5/Table_region_models.csv` |
| S3/S4 workbook | `06_build_supplementary.py` | builds the supplementary xlsx from the tables above |

## Notes on the threshold sweep

`05_pi_sweep.R` ranks genes by the DESeq2 p-value, declares the top
`round(pi * N)` genes differentially expressed at each target rate, and tests
every gene set against the exact stratified hypergeometric null. At the
pre-specified rate this reproduces the 2,000-replicate permutation Z with
Spearman rho = 0.97 (mean absolute difference 0.18). The same calculation is
available as `specTest::threshold_sweep()`.

## Package

`specTest/` is the source of specTest 0.1.1. `R CMD check --no-manual` returns
Status OK, including the tests in `specTest/tests/`.

## What is not here

Expression matrices are public and are downloaded by the scripts; no
restricted or patient-identifiable data are included. The earlier pipeline
under `scripts/` (01-120) belongs to the first submission and is kept for
provenance.
