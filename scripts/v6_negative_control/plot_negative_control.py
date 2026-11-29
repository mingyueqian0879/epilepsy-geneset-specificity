# -*- coding: utf-8 -*-
"""Figure S1: negative controls for the composition model ladder.

A, B: observed ladder (M1-M4) against the null distribution obtained when the
six cell-type scores are replaced by six random, expression-matched panels
(200 draws). C: mean per-gene R2 for each covariate set.
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image

# Usage: python plot_negative_control.py <result_dir> <figure_out_dir>
RES = sys.argv[1] if len(sys.argv) > 1 else "results/v6/negative_control"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figures"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.labelsize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7.0, "axes.linewidth": 0.7,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "savefig.facecolor": "white",
})

obs = pd.read_csv(os.path.join(RES, "observed_ladder.csv"))
perm = pd.read_csv(os.path.join(RES, "permutation_results.csv"))
r2 = pd.read_csv(os.path.join(RES, "variance_explained.csv"))
summ = pd.read_csv(os.path.join(RES, "summary.csv"))

C_OBS = "#c0392b"
C_NULL = "#8d9aa5"

fig, ax = plt.subplots(1, 3, figsize=(170 / 25.4, 2.6),
                       gridspec_kw={"width_ratios": [1, 1, 1.1]})

MODELS = ["M1", "M2", "M3", "M4"]


def letter(a, s, x=-0.24):
    a.text(x, 1.05, s, transform=a.transAxes, fontweight="bold", fontsize=11,
           ha="right", va="bottom")


for j, (tag, suffix, title) in enumerate([("all", "all", "All 27 controls"),
                                          ("cortex", "cc", "14 cortex controls")]):
    a = ax[j]
    o = obs[obs.set == tag].reset_index(drop=True)
    x = np.arange(4)
    a.plot(x, o.nDE, "-", color="#c9c9c9", lw=0.9, zorder=1)
    a.scatter(x[:2], o.nDE[:2], s=26, color=C_OBS, zorder=4)
    for k, m in [(2, "M3"), (3, "M4")]:
        v = perm[f"{m}_{suffix}"].values
        parts = a.violinplot([v], positions=[k], widths=0.6, showextrema=False)
        for b in parts["bodies"]:
            b.set_facecolor(C_NULL); b.set_edgecolor("none"); b.set_alpha(0.45)
        a.scatter(np.random.normal(k, 0.045, len(v)), v, s=2.2, color="#39434c",
                  alpha=0.5, zorder=2, linewidths=0)
        a.scatter([k], [o.nDE[k]], s=36, color=C_OBS, marker="D", zorder=5)

    for k in range(4):
        if k < 2:
            dx, dy, ha = 0, 8, "center"
        elif k == 2:
            dx, dy, ha = -10, 0, "right"
        else:
            dx, dy, ha = 10, 0, "left"
        a.annotate(f"{int(o.nDE[k]):,}", (k, o.nDE[k]), textcoords="offset points",
                   xytext=(dx, dy), ha=ha, va="center", fontsize=6.6, color="#333333",
                   bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    a.set_yscale("log")
    a.set_ylim(45, 40000)
    a.set_xlim(-0.35, 3.55)
    a.set_xticks(x); a.set_xticklabels(MODELS, fontsize=7.6)
    p3 = summ[(summ.set == tag) & (summ.model == "M3")].p_lower.iloc[0]
    p4 = summ[(summ.set == tag) & (summ.model == "M4")].p_lower.iloc[0]
    txt = "M3 P = %.3f\nM4 P = %.3f" % (p3, p4)
    a.text(0.98, 0.97, txt, transform=a.transAxes, ha="right", va="top",
           fontsize=6.8, color="#222222", linespacing=1.3)
    a.set_xlabel("Model")
    a.set_ylabel("Differentially expressed genes")
    a.set_title(title, fontsize=8, pad=6)
    letter(a, "AB"[j])

a = ax[2]
labels = ["group", "+ tissue", "+ cell scores", "+ tissue,\ncell scores",
          "+ six random\nscores", "+ six PCs"]
vals = r2.mean_R2.values
order = np.arange(len(vals))[::-1]
cols = ["#8d9aa5"] * len(vals)
cols[2] = cols[3] = C_OBS
a.barh(order, vals * 100, color=cols, height=0.62)
for y, v in zip(order, vals):
    a.text(v * 100 + 0.8, y, f"{v*100:.1f}", va="center", fontsize=6.8)
a.set_yticks(order); a.set_yticklabels(labels, fontsize=6.8)
a.set_xlabel("Mean per-gene $R^2$ (%)")
a.set_xlim(0, 64)
letter(a, "C", x=-0.60)

plt.tight_layout(pad=0.4)
for ext, kw in [("pdf", {}), ("png", {"dpi": 300}),
                ("tif", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})]:
    fig.savefig(os.path.join(OUT, f"FigS1_negative_control.{ext}"),
                bbox_inches="tight", facecolor="white", **kw)
Image.open(os.path.join(OUT, "FigS1_negative_control.tif")).convert("RGB").save(
    os.path.join(OUT, "FigS1_negative_control.tif"), dpi=(600, 600),
    compression="tiff_lzw")
print("saved FigS1")
