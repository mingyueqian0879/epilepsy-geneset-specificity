# -*- coding: utf-8 -*-
"""Fig. S2: power at the formula-predicted MDE when genes within a set are correlated."""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

# Usage: python plot_mde_validation.py <mde_validation.csv> <figure_out_dir>
import sys
RES = sys.argv[1] if len(sys.argv) > 1 else "results/v6/negative_control/mde_validation.csv"
OUT = sys.argv[2] if len(sys.argv) > 2 else "figures"
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8,
                     "axes.labelsize": 8.5, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7.5, "legend.fontsize": 7,
                     "axes.linewidth": 0.7, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.facecolor": "white"})

d = pd.read_csv(RES)
fig, ax = plt.subplots(1, 2, figsize=(170 / 25.4, 2.4))
cols = {0.05: "#1b6ca8", 0.30: "#e67e22", 0.60: "#c0392b"}
for pi, g in d.groupby("pi"):
    ax[0].plot(g.icc, g.power_at_predicted, "o-", color=cols[pi], ms=3.5, lw=1.1,
               label="π = %.0f%%" % (pi * 100))
    ax[1].plot(g.icc, g.variance_inflation, "o-", color=cols[pi], ms=3.5, lw=1.1,
               label="π = %.0f%%" % (pi * 100))
ax[0].axhline(0.8, color="#666666", lw=0.6, ls=":")
ax[0].set_xlabel("Intraclass correlation within the set")
ax[0].set_ylabel("Power at the predicted MDE")
ax[0].set_ylim(0, 1.0)
ax[0].legend(frameon=False, loc="lower left")
ax[0].text(0.27, 0.83, "nominal 80%", fontsize=6.6, color="#555555")
ax[1].set_xlabel("Intraclass correlation within the set")
ax[1].set_ylabel("Null variance / independence value")
ax[1].legend(frameon=False, loc="upper left")
ax[0].text(-0.18, 1.06, "A", transform=ax[0].transAxes, fontweight="bold", fontsize=11)
ax[1].text(-0.18, 1.06, "B", transform=ax[1].transAxes, fontweight="bold", fontsize=11)
plt.tight_layout(pad=0.4)
for ext, kw in [("pdf", {}), ("png", {"dpi": 300}),
                ("tif", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}})]:
    fig.savefig(os.path.join(OUT, "FigS2_mde_validation." + ext), bbox_inches="tight",
                facecolor="white", **kw)
Image.open(os.path.join(OUT, "FigS2_mde_validation.tif")).convert("RGB").save(
    os.path.join(OUT, "FigS2_mde_validation.tif"), dpi=(600, 600), compression="tiff_lzw")
print("saved FigS2")
