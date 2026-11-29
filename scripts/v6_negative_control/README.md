# Negative-control analysis for the composition ladder

These four scripts produce the model ladder, the matched negative control and Fig. S1 of
the manuscript. The result tables they generate are in `results/v6/negative_control/`.

## Order

1. `align_symbols.py <matrix.csv.gz> <GSE256068.gsm.txt> <M4_table.csv> <out.csv>`
   Recovers the Ensembl-to-symbol mapping used in the manuscript by matching limma
   `AveExpr` between the deposited matrix and the archived M4 table. Output feeds the R
   scripts as `symbol_map.csv`.

2. `negative_control.R <matrix.csv.gz> <gsm.txt> <M4_table.csv> <outdir> [B] [symbol_map.csv]`
   Fits M1 to M4, then repeats M3 and M4 with six random gene panels matched in size and
   in the decile of mean expression (default 200 draws), and with six principal
   components. Writes `observed_ladder.csv`, `permutation_results.csv`,
   `pc_control.csv`, `variance_explained.csv` and `summary.csv`.
   Gene-wise z-scores are computed within each compared subset. Seed 20261129.

3. `check_scaling.R <matrix.csv.gz> <gsm.txt> <symbol_map.csv>`
   Recomputes the ladder under two z-scoring conventions. Within-subset scoring gives
   4,367 and 79 (matching Table 2); scoring across all 162 samples gives 3,212 and 50.

4. `plot_negative_control.py <result_dir> <figure_out_dir>`
   Draws Fig. S1 from the tables written by step 2.

## Notes

- The deposited GSE256068 files contain log2 values, so limma on the deposited matrix is
  the only applicable differential-expression method for that cohort.
- Random panels exclude all marker genes and are drawn within mean-expression deciles, so
  they match the real panels in both size and expression level.
