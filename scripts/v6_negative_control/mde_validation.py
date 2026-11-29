# -*- coding: utf-8 -*-
"""Simulation check of the minimum detectable enrichment formula under
correlated gene-set membership.

The manuscript computes MDE = (z_alpha + z_beta) * sqrt(pi (1 - pi) / k) under an
independent-gene approximation. This script measures the power actually achieved at
that value when genes within a set share a latent factor (intraclass correlation on
the liability scale).
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import norm

BASE = r"D:/Claude work/BIB_submission_20260923/11_Reassessment_20261128"
OUT = os.path.join(BASE, "v6_review", "analysis", "mde")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261129)

K = 100
Z_A = norm.ppf(1 - 0.05 / (2 * 248))     # rank-1 BH threshold for 248 tests, two-sided
Z_B = norm.ppf(0.80)
PI = [0.05, 0.30, 0.60]
ICC = [0.0, 0.05, 0.10, 0.20, 0.30, 0.50]
NREP = 4000

rows = []
for pi in PI:
    delta = (Z_A + Z_B) * np.sqrt(pi * (1 - pi) / K)
    p_set = min(pi + delta, 0.995)
    thr_set = norm.ppf(1 - p_set)
    for rho in ICC:
        a, b = np.sqrt(rho), np.sqrt(1 - rho)
        u = rng.standard_normal((NREP, 1))
        e = rng.standard_normal((NREP, K))
        z = a * u + b * e
        obs = (z > thr_set).sum(axis=1)
        obs_null = (z > norm.ppf(1 - pi)).sum(axis=1)
        stat = (obs - K * pi) / np.sqrt(K * pi * (1 - pi))
        power = float((stat > Z_A).mean())
        infl = float(np.var(obs_null) / (K * pi * (1 - pi)))
        rows.append(dict(pi=pi, icc=rho, predicted_mde=delta * 100, power_at_predicted=power,
                         variance_inflation=infl, n_rep=NREP))

df = pd.DataFrame(rows)
df.to_csv(os.path.join(OUT, "mde_validation.csv"), index=False)
print(df.round(3).to_string(index=False))
