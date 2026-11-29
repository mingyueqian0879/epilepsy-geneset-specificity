# -*- coding: utf-8 -*-
"""Recover the authors' Ensembl-to-symbol mapping by matching limma AveExpr.

The M4 result table carries one row per analysed gene with AveExpr = mean log2
expression over the samples used in the fit. Recomputing that mean from the
downloaded matrix gives a near-unique key, so the symbol column can be aligned
back to the matrix rows without needing GENCODE.
"""
import re
import gzip
import numpy as np
import pandas as pd

# Usage: python align_symbols.py <matrix.csv.gz> <GSE256068.gsm.txt> <M4_table.csv> <out.csv>
import sys
if len(sys.argv) != 5:
    sys.exit("usage: align_symbols.py <matrix.csv.gz> <gsm.txt> <M4_table.csv> <out.csv>")
EXPR, GSM, REF, OUT = sys.argv[1:5]

txt = open(GSM, encoding="utf-8", errors="replace").read()
blocks = txt.split("^SAMPLE")[1:]
meta = []
for b in blocks:
    desc = re.search(r"!Sample_description = (\S+)", b)
    dis = re.search(r"characteristics_ch1 = disease state: (.+)", b)
    if desc and dis:
        meta.append((desc.group(1), dis.group(1).strip()))
m = pd.DataFrame(meta, columns=["col", "disease"])
use = set(m.loc[m.disease.isin(["TLE-HS", "ControlCortex", "ControlHippocampus"]), "col"])
print("samples used:", len(use))

with gzip.open(EXPR, "rt") as fh:
    header = [x.strip('"') for x in fh.readline().split()]
    keep = [i for i, c in enumerate(header) if c in use]
    genes, means = [], []
    for line in fh:
        parts = line.split()
        genes.append(parts[0].strip('"').split(".")[0])
        v = np.array([float(parts[i + 1]) for i in keep])
        means.append(v.mean())
print("genes:", len(genes), "samples in matrix:", len(keep))

ref = pd.read_csv(REF)
print("ref rows:", len(ref))
df = pd.DataFrame({"ensg": genes, "ave": means})
df = df.sort_values("ave").reset_index(drop=True)
ref = ref.sort_values("AveExpr").reset_index(drop=True)
print("max |ave diff| if aligned by rank:",
      float(np.max(np.abs(df.ave.values - ref.AveExpr.values))))
df["symbol"] = ref.symbol.values
df.to_csv(OUT, index=False)
print("written", OUT)
print(df.head(3).to_string())
