# -*- coding: utf-8 -*-
"""Build the v6 supplementary material (gene lists, method sensitivity, audit)."""
import io
import pandas as pd

BASE = r'D:/Claude work/BIB_submission_20260923'
V6 = BASE + '/11_Reassessment_20261128/v6'
OUT = BASE + '/10_RouteA_20261127/out'

def tbl(df, cols, headers=None, fmt=None):
    headers = headers or cols
    lines = ['| ' + ' | '.join(headers) + ' |', '|' + '|'.join(['---'] * len(cols)) + '|']
    for _, r in df.iterrows():
        vals = []
        for c in cols:
            v = r[c]
            if fmt and c in fmt:
                v = fmt[c](v)
            vals.append(str(v))
        lines.append('| ' + ' | '.join(vals) + ' |')
    return '\n'.join(lines)

a = pd.read_csv(V6 + '/analysis/residual_genes_all_controls.csv')
b = pd.read_csv(V6 + '/analysis/residual_genes_cortex_controls.csv')
for d in (a, b):
    d['symbol'] = d['symbol'].fillna('')

s1 = tbl(a, ['symbol', 'logFC', 'AveExpr', 'P.Value', 'adj.P.Val'],
         ['Gene', 'log2 fold change', 'Mean expression', 'P', 'Adjusted P'],
         {'logFC': lambda x: f'{x:.2f}', 'AveExpr': lambda x: f'{x:.2f}',
          'P.Value': lambda x: f'{x:.1e}', 'adj.P.Val': lambda x: f'{x:.1e}'})
s2 = tbl(b, ['symbol', 'logFC', 'AveExpr', 'P.Value', 'adj.P.Val'],
         ['Gene', 'log2 fold change', 'Mean expression', 'P', 'Adjusted P'],
         {'logFC': lambda x: f'{x:.2f}', 'AveExpr': lambda x: f'{x:.2f}',
          'P.Value': lambda x: f'{x:.1e}', 'adj.P.Val': lambda x: f'{x:.1e}'})

sens = pd.read_csv(OUT + '/de_method_sensitivity.csv')
s3 = tbl(sens, ['cohort', 'method', 'genes_tested', 'deg', 'deg_rate'],
         ['Cohort', 'Method', 'Genes tested', 'DE genes', 'DE rate (%)'],
         {'deg_rate': lambda x: f'{x:.2f}'})

aud = pd.read_excel(BASE + '/11_Reassessment_20261128/v5/Supplementary_Tables_S1-S4_v5.xlsx', 'S4_audit')
aud = aud[aud.classification != 'not testable'].copy()
s4 = tbl(aud, ['paper_id', 'cohort', 'claim', 'claim_set', 'n', 'Z', 'FDR', 'mde_pp', 'classification'],
         ['ID', 'Cohort', 'Claim', 'Set used', 'n', 'Z', 'FDR', 'MDE (pp)', 'Classification'],
         {'Z': lambda x: f'{x:.2f}', 'FDR': lambda x: f'{x:.1e}' if x < 0.001 else f'{x:.3f}',
          'mde_pp': lambda x: f'{x:.1f}'})

md = f"""# Supplementary Material

**Manuscript:** Cellular composition, not pathway activity, dominates the human epilepsy bulk transcriptome

**Journal:** Molecular Neurobiology (Springer), Original Article

**Version:** v6, 28 November 2026

---

## Table S1 Genes surviving adjustment for tissue source and cellular composition (all 27 controls)

Seventy-nine genes at a Benjamini\u2013Hochberg false discovery rate below 0.05 in the M4 model of GSE256068 (group plus tissue source plus six cell-type scores). Seventy-one are up-regulated and eight down-regulated.

{s1}

## Table S2 Genes surviving adjustment (14 cortex-matched controls)

One hundred and ninety-two genes at a Benjamini\u2013Hochberg false discovery rate below 0.05 in the same model, restricted to the cortex-matched comparison.

{s2}

## Table S3 Differential-expression method sensitivity

Differentially expressed genes at a false discovery rate below 0.05 on identical counts and filtering, for three accepted methods.

{s3}

## Table S4 Replication audit, testable claims

Thirteen claims from 20 recent re-analyses of the same cohorts. `Set used` is the proxy or automatically matched set; `MDE` is the minimum detectable absolute enrichment at 80% power for that set size and background rate.

{s4}

---

## Data and code

- **GEO:** GSE256068, GSE213488, GSE128300, GSE272142.
- **Code and result tables:** https://github.com/mingyueqian0879/epilepsy-geneset-specificity, tag v1.1.0.
- **R package:** `specTest` v0.1.1 (MIT).
"""

io.open(V6 + '/Supplementary_Material_v6.md', 'w', encoding='utf-8').write(md)
print('written', len(md), 'chars; S1', len(a), 'S2', len(b), 'S4', len(aud))
