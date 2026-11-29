# Strong expression axes in human epilepsy bulk transcriptomes

Analysis code, result tables and environment specifications for the manuscript
**"Strong expression axes absorb most differential expression in human epilepsy bulk
transcriptomes"** (Molecular Neurobiology, 2026; submitted).

The study asks how much of the differential expression between epileptogenic and control
brain tissue is carried by a few strong expression axes rather than by a coherent
pathway. It combines a four-model adjustment ladder in GSE256068 with a matched negative
control in which the six cell-type scores are replaced by random expression-matched
panels and by principal components.

## What this repository contains

| | |
|---|---|
| Contains | every analysis script (R and Python), the random seeds, permutation counts, gene-set definitions, and the result tables behind the manuscript's figures and supplementary tables |
| Does not contain | the expression data. All input data are public and downloaded by the scripts; nothing here is patient-identifiable or access-restricted |
| Not applicable | no new sequencing data were generated, so no data-use agreement applies |

## Data sources

| Resource | Accession / version | Used for |
|---|---|---|
| GSE256068 | GEO | temporal lobe epilepsy with hippocampal sclerosis vs non-epileptic controls (64/27) |
| GSE213488 | GEO | focal cortical dysplasia IIa/IIb vs autopsy controls (13/4) |
| GSE128300 | GEO | FCD / HS-epilepsy vs non-epilepsy (20/8) |
| GSE272142 | GEO | temporal lobe epilepsy vs controls (6/6) |
| MSigDB | v2024.1.Hs | 50 Hallmark sets, 186 KEGG legacy pathways |
| GENCODE | v44 | Ensembl to HGNC symbol mapping |

## Layout

```
scripts/                numbered analysis scripts (see docs/script_index.md)
scripts/v6_negative_control/   composition ladder, negative controls, symbol alignment
results/v6/             model ladder, residual gene lists, negative-control results
results/v5/             threshold sweep, method comparison, replication audit
specTest/               R package specTest 0.1.1 (minimum detectable enrichment)
docs/                   section-to-script maps (v5_map.md, v6_map.md)
```

## Reproducing the main results

1. Download the four GEO series and the MSigDB v2024.1.Hs collections.
2. `scripts/115_model_ladder.R` fits the four nested models in GSE256068.
3. `scripts/v6_negative_control/negative_control.R` refits M3 and M4 with random
   expression-matched panels (200 draws) and with six principal components, and reports
   mean per-gene R². Gene-wise z-scores are computed within each compared subset, which
   is the convention that reproduces the counts in Table 2 of the manuscript.
4. `scripts/v6_negative_control/check_scaling.R` reproduces the ladder under both
   z-scoring conventions (within subset, and across all 162 samples).
5. `scripts/v6_negative_control/plot_negative_control.py` draws Fig. S1.

Result tables for steps 3 to 5 are in `results/v6/negative_control/`.

## Environment

R 4.6.1 with limma, edgeR, org.Hs.eg.db; Python 3.12 with pandas, numpy, scipy,
matplotlib, python-docx. Fixed seed 20261129 for all random draws.

## Citation

If you use this code, please cite the manuscript and this release. Metadata are in
[`CITATION.cff`](CITATION.cff).

## License

MIT. See [`LICENSE`](LICENSE).
