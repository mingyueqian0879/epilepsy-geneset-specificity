# -*- coding: utf-8 -*-
"""Build Supplementary Tables S3 and S4 for v5."""
import csv, math, io
import pandas as pd

OUT = r'D:/Claude work/BIB_submission_20260923/11_Reassessment_20261128/v5/Supplementary_Tables_S3-S4_v5.xlsx'
AUD = r'D:/Claude work/BIB_submission_20260923/10_RouteA_20261127/out/P1-2_full_audit.csv'

HOT = {
'Lactylation_LRG332': ["LRG list from LRG_final_symbols.txt (332 symbols)"],
}

SETS = {
'Ferroptosis_core': ["GPX4","ACSL4","SLC7A11","FTH1","FTL","NCOA4","TFRC","ALOX15","SAT1",
  "GCLC","GCLM","SLC3A2","PCBP1","PCBP2","HMOX1","NFE2L2","KEAP1","ATF4","DDIT3","CHAC1",
  "SLC40A1","STEAP3","CISD1","FANCD2","PROM2","ABCC1","LPCAT3","ALOX12","ALOX5","POR",
  "CYBB","NOS2","NOX1","NOX4","VDAC2","VDAC3","G6PD","SLC1A5","GLS2","PHKG2"],
'Cuproptosis_core': ["FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB","MTF1","GLS",
  "CDKN2A","SLC31A1","ATP7A","ATP7B","DLST","GCSH","PDHX","LIPT2","TIMM8B","NDUFA13","SDHB"],
'Disulfidptosis_core': ["SLC7A11","SLC3A2","SLC7A9","GYS1","RPN1","NCKAP1","OXSM","NCKAP1L",
  "ACTN4","ACTB","ACTN1","ACTN2","MYH9","MYH10","MYL6","FLNA","FLNB","TLN1","CAPZB","CD2AP",
  "INF2","DSTN","PGM1","G6PD","TKT","RPN2","SLC7A5","SLC7A8"],
'Pyroptosis_core': ["NLRP3","CASP1","CASP4","CASP5","CASP8","GSDMD","GSDME","IL1B","IL18",
  "AIM2","NLRC4","PYCARD","NLRP1","NLRP6","NLRP9","NLRC5","MEFV","GSDMA","GSDMB","GSDMC"],
'm6A_regulators': ["METTL3","METTL14","METTL16","WTAP","VIRMA","ZC3H13","RBM15","RBM15B",
  "YTHDF1","YTHDF2","YTHDF3","YTHDC1","YTHDC2","FTO","ALKBH5","HNRNPA2B1","HNRNPC",
  "IGF2BP1","IGF2BP2","IGF2BP3","ELAVL1","LRPPRC","FMR1","PRRC2A"],
'Autophagy_core': ["ATG3","ATG4A","ATG4B","ATG4C","ATG4D","ATG5","ATG7","ATG9A","ATG9B",
  "ATG10","ATG12","ATG13","ATG14","ATG16L1","ATG16L2","BECN1","MAP1LC3A","MAP1LC3B",
  "MAP1LC3C","SQSTM1","ULK1","ULK2","ULK3","ULK4","PIK3C3","LAMP1","LAMP2","TFEB","MTOR","AMBRA1"],
'Glycolysis_core': ["HK1","HK2","HK3","GPI","PFKL","PFKM","PFKP","ALDOA","ALDOB","ALDOC",
  "TPI1","GAPDH","PGK1","PGAM1","PGAM2","ENO1","ENO2","ENO3","PKM","PKLR","LDHA","LDHB","LDHC"],
}

# lactylation list read from the pipeline source, if available
try:
    lrg = [l.strip() for l in io.open(r'D:/Deepseek/临时文件夹/epilepsy_MVP/out/LRG_final_symbols.txt',
                                      encoding='utf-8', errors='ignore') if l.strip()]
except Exception:
    lrg = []
SETS['Lactylation_LRG332'] = lrg

PROV = {
'Lactylation_LRG332': 'Thematic list of lactylation-related genes assembled for this study; not a curated pathway. Full membership in sheet S3_genes.',
'Ferroptosis_core': 'Canonical ferroptosis regulators (GPX4/SLC7A11/ACSL4 axis, iron handling, lipid peroxidation). Hand-curated for this study.',
'Cuproptosis_core': 'Canonical copper-dependent cell death genes (FDX1/LIAS/lipoic-acid pathway). Hand-curated for this study.',
'Disulfidptosis_core': 'Canonical disulfidptosis genes (cystine transport and actin cytoskeleton). Hand-curated for this study.',
'Pyroptosis_core': 'Canonical inflammasome and pyroptosis effectors. Hand-curated for this study.',
'm6A_regulators': 'Writers, erasers and readers of N6-methyladenosine. Hand-curated for this study.',
'Autophagy_core': 'Core autophagy machinery (ATG, ULK, LC3, lysosomal). Hand-curated for this study.',
'Glycolysis_core': 'Glycolytic enzymes. Hand-curated for this study.',
}

rows = []
for s, genes in SETS.items():
    for g in genes:
        rows.append({'gene_set': s, 'gene': g.upper()})
genes_df = pd.DataFrame(rows).drop_duplicates()

prov_df = pd.DataFrame([
    {'gene_set': s, 'n_genes': len(SETS[s]), 'source': PROV[s]} for s in SETS
])

aud = pd.read_csv(AUD)
PI = {'GSE256068': 59.63, 'GSE213488': 2.82, 'GSE128300': 4.48}
Z = 3.719 + 0.8416
aud['pi_pct'] = aud['cohort'].map(PI)
aud['mde_pp'] = (Z * (aud['pi_pct'] / 100 * (1 - aud['pi_pct'] / 100) / aud['n']) ** 0.5 * 100).round(1)
aud['significant'] = aud['FDR'].apply(lambda x: 'yes' if pd.notna(x) and x < 0.05 else 'no')
aud['classification'] = [
    'not testable' if v == 'not testable' else
    ('supported (FDR<0.05)' if s == 'yes' else
     ('not significant, interpretable (MDE<=15 pp)' if m <= 15 else
      'not significant, uninformative (MDE>15 pp)'))
    for v, s, m in zip(aud['verdict'], aud['significant'], aud['mde_pp'])
]
aud_out = aud[['paper_id','pmid','doi','year','cohort','pi_pct','claim','claim_set','n','obs','exp','Z','FDR',
               'mde_pp','significant','classification','note']]

notes = pd.DataFrame({'item': [
 'pi_pct', 'mde_pp', 'classification', 'claim_set', 'proxy status'],
 'definition': [
 'Background DE rate of the cohort at the pre-specified threshold (Table 1).',
 'Minimum detectable absolute enrichment at 80% power for a set of this size at this background rate, computed from MDE = (z_alpha + z_0.8)*sqrt(pi(1-pi)/k) with z_alpha at the rank-1 BH threshold for 248 tests.',
 'not testable: no set-level claim or cohort not separable. supported: FDR<0.05 under the expression-matched null. not significant, interpretable: MDE<=15 percentage points, so the design could have detected a typical pathway effect. not significant, uninformative: MDE>15 points, so non-significance does not bear on the claim.',
 'All claims were tested with a proxy or automatically matched MSigDB/KEGG/candidate set. No author-supplied gene list was available in the source papers.',
 'The audit is claim-level and is reported to make the protocol explicit, not to estimate a survival rate.']
})

with pd.ExcelWriter(OUT, engine='openpyxl') as w:
    notes.to_excel(w, sheet_name='README', index=False)
    prov_df.to_excel(w, sheet_name='S3_provenance', index=False)
    genes_df.to_excel(w, sheet_name='S3_genes', index=False)
    aud_out.to_excel(w, sheet_name='S4_audit', index=False)

print(aud_out.groupby(['cohort','classification']).size())
print('written', OUT)
