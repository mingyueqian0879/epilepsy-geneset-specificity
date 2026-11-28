# Mapping for the Molecular Neurobiology version (v6)

Manuscript: *Cellular composition, not pathway activity, dominates the human
epilepsy bulk transcriptome*. Release v1.2.0, 28 November 2026.

The v6 manuscript reuses the differential-expression, gene-set and threshold-sweep
outputs of release v1.1.0 (`scripts/v5/`, `results/v5/`) and adds one analysis: the
nested adjustment for tissue source and cellular composition in GSE256068.

| Manuscript item | Script | Result |
|---|---|---|
| Results 1; Table 1 | `scripts/v5/01_de_methods.R` | `results/v5/de_method_sensitivity.csv` |
| Results 2; Fig. 1; Table 2 | `scripts/v6/01_recover_residual_genes.R` | `results/v6/` (four tables) |
| Results 3; Fig. 2; Tables 3, S1, S2 | `scripts/v6/01_recover_residual_genes.R` | `results/v6/residual_genes_*.csv` |
| Results 4; Fig. 3 | `scripts/v5/04_geneset_analysis.R` | `results/v5/geneset_candidates.csv` |
| Results 5; Fig. 4; Table 1 | `specTest::mde()` | analytic |
| Results 6; Fig. 5 | `scripts/v5/05_pi_sweep.R` | `results/v5/pi_sweep_*.csv` |
| Results 7; Fig. 6; Table S4 | audit table | `results/v5/P1-2_full_audit.csv` |
| Supplementary tables | `scripts/v6/02_build_supplementary.py` | builds the DOCX |

## The composition analysis

`01_recover_residual_genes.R` rebuilds the four nested models on the GSE256068
log2 matrix: group; group plus tissue source; group plus six marker-based
cell-type scores; group plus both. Cell-type scores are the mean z-scored
expression of marker panels. The script reproduces the archived counts exactly
(11,923 / 8,575 / 4,367 / 79 against all controls; 12,268 / 8,866 / 1,907 / 192
against cortex-matched controls) and writes the residual gene lists.

## What changed with this release

- added `scripts/v6/` and `results/v6/`
- no change to the v5 scripts or results, which remain the source for the
  differential-expression, gene-set and threshold-sweep numbers
