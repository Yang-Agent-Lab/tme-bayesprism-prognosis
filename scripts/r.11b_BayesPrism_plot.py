

import math
import os
import sys
from collections import Counter
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["MPLBACKEND"] = "Agg"

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False,
})
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


if len(sys.argv) != 3:
    raise SystemExit("用法: python r.11b_BayesPrism_plot.py FROZEN_11_DIR OUTPUT_DIR")

source_dir = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
out_dir.mkdir(parents=True, exist_ok=True)

all_df = pd.read_csv(source_dir / "10.wilcoxon_all.csv", dtype=str, keep_default_na=False)
sel_df = pd.read_csv(source_dir / "11.wilcoxon_selected.csv", dtype=str, keep_default_na=False)
axis_df = pd.read_csv(source_dir / "13.sample_axis_groups.csv", dtype=str, keep_default_na=False)

assert len(axis_df) == 587 and axis_df["patient"].nunique() == 587
assert Counter(axis_df["group"]) == {"Low": 293, "High": 293, "NA": 1}
assert len(all_df) == 18434 and all_df["gene"].nunique() == 18434

sel_mask = all_df["selected"].str.upper() == "TRUE"
zero_mask = sel_mask & (all_df["single_group_zero"].str.upper() == "TRUE")
assert int(sel_mask.sum()) == 6155
assert int(zero_mask.sum()) == 4284
assert len(sel_df) == 6155
assert set(all_df.loc[sel_mask, "gene"]) == set(sel_df["gene"])


fc_vals = pd.to_numeric(all_df["log2FC"], errors="coerce")
p_vals = pd.to_numeric(all_df["p_value"], errors="coerce")
finite_mask = np.isfinite(fc_vals) & np.isfinite(p_vals) & (p_vals > 0) & (p_vals <= 1)
assert not (np.isfinite(fc_vals) & (p_vals == 0)).any()

plot_df = pd.DataFrame({
    "gene": all_df.loc[finite_mask, "gene"].astype(str).to_numpy(),
    "log2FC": fc_vals.loc[finite_mask].to_numpy(dtype=float),
    "p_value": p_vals.loc[finite_mask].to_numpy(dtype=float),
    "selected": sel_mask.loc[finite_mask].to_numpy(dtype=bool),
})
plot_df["neg_log10_p"] = -np.log10(plot_df["p_value"])
plot_df["direction"] = "NS"
plot_df.loc[plot_df["selected"] & (plot_df["log2FC"] > 0), "direction"] = "Up"
plot_df.loc[plot_df["selected"] & (plot_df["log2FC"] < 0), "direction"] = "Down"

n_up = int((plot_df["direction"] == "Up").sum())
n_down = int((plot_df["direction"] == "Down").sum())
n_ns = int((plot_df["direction"] == "NS").sum())
assert n_up + n_down == 1871 and n_up == 823 and n_down == 1048 and n_ns == 9929


top_up = (
    plot_df[plot_df["direction"] == "Up"]
    .sort_values(["log2FC", "p_value", "gene"], ascending=[False, True, True])
    .head(10)
    .copy()
)
top_down = (
    plot_df[plot_df["direction"] == "Down"]
    .sort_values(["log2FC", "p_value", "gene"], ascending=[True, True, True])
    .head(10)
    .copy()
)
assert len(top_up) == 10 and len(top_down) == 10


fig, ax = plt.subplots(figsize=(5.71, 4.30))
fig.subplots_adjust(left=0.115, right=0.975, bottom=0.135, top=0.915)

ns_df = plot_df[plot_df["direction"] == "NS"]
dn_df = plot_df[plot_df["direction"] == "Down"]
up_df = plot_df[plot_df["direction"] == "Up"]

ax.scatter(ns_df["log2FC"], ns_df["neg_log10_p"], s=5.5, c="#C8CDD3", alpha=0.55, edgecolors="none", zorder=1)
ax.scatter(dn_df["log2FC"], dn_df["neg_log10_p"], s=7.5, c="#2B5C8F", alpha=0.72, edgecolors="none", zorder=2)
ax.scatter(up_df["log2FC"], up_df["neg_log10_p"], s=7.5, c="#D55E00", alpha=0.72, edgecolors="none", zorder=3)

ax.scatter(top_down["log2FC"], top_down["neg_log10_p"], s=18, c="#2B5C8F", edgecolors="#1A2530", linewidths=0.5, zorder=5)
ax.scatter(top_up["log2FC"], top_up["neg_log10_p"], s=18, c="#D55E00", edgecolors="#1A2530", linewidths=0.5, zorder=5)

ax.axvline(-1.0, color="#666666", linestyle="--", linewidth=0.75, alpha=0.85, zorder=4)
ax.axvline(1.0, color="#666666", linestyle="--", linewidth=0.75, alpha=0.85, zorder=4)
ax.axhline(-math.log10(0.05), color="#666666", linestyle="--", linewidth=0.75, alpha=0.85, zorder=4)

ax.set_xlim(-18.8, 9.6)
ax.set_ylim(-0.6, 23.0)


top_down_ordered = top_down.sort_values(["log2FC", "neg_log10_p"], ascending=[False, False]).reset_index(drop=True)
down_y_slots = np.linspace(19.0, 3.6, 10)
for idx in range(10):
    row = top_down_ordered.iloc[idx]
    ax.annotate(
        str(row["gene"]),
        xy=(float(row["log2FC"]), float(row["neg_log10_p"])),
        xytext=(-13.2, float(down_y_slots[idx])),
        textcoords="data",
        ha="right",
        va="center",
        fontsize=8.5,
        color="#1B3D60",
        arrowprops={
            "arrowstyle": "-",
            "color": "#5A7D9F",
            "lw": 0.55,
            "shrinkA": 2.5,
            "shrinkB": 2.5,
            "relpos": (1.0, 0.5),
        },
        zorder=6,
    )


top_up_ordered = top_up.sort_values(["neg_log10_p", "log2FC"], ascending=[False, False]).reset_index(drop=True)
up_y_slots = np.linspace(17.8, 2.4, 10)
for idx in range(10):
    row = top_up_ordered.iloc[idx]
    ax.annotate(
        str(row["gene"]),
        xy=(float(row["log2FC"]), float(row["neg_log10_p"])),
        xytext=(5.1, float(up_y_slots[idx])),
        textcoords="data",
        ha="left",
        va="center",
        fontsize=8.5,
        color="#9B4200",
        arrowprops={
            "arrowstyle": "-",
            "color": "#C77D4A",
            "lw": 0.55,
            "shrinkA": 2.5,
            "shrinkB": 2.5,
            "relpos": (0.0, 0.5),
        },
        zorder=6,
    )

ax.set_xlabel("log2(High mean CPM / Low mean CPM)", fontsize=9.5, labelpad=5)
ax.set_ylabel("-log10(nominal P)", fontsize=9.5, labelpad=5)
ax.tick_params(axis="both", labelsize=8.5, width=0.8, length=3.5)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_linewidth(0.8)
ax.spines["bottom"].set_linewidth(0.8)

legend_handles = [
    Line2D([0], [0], marker="o", color="none", markerfacecolor="#D55E00", markeredgecolor="none", markersize=6.0, label=f"Up (n = {n_up})"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="#2B5C8F", markeredgecolor="none", markersize=6.0, label=f"Down (n = {n_down})"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="#C8CDD3", markeredgecolor="none", markersize=6.0, label=f"NS (n = {n_ns})"),
]
ax.legend(
    handles=legend_handles,
    loc="lower center",
    bbox_to_anchor=(0.50, 1.01),
    ncol=3,
    frameon=False,
    fontsize=8.5,
    handletextpad=0.35,
    columnspacing=1.2,
)


fig.savefig(out_dir / "Fig10a.png", dpi=600, facecolor="white")
fig.savefig(out_dir / "Fig10a.pdf", facecolor="white")
plt.close(fig)
print("PLOT_OK Fig10a", f"Up={n_up}", f"Down={n_down}", f"NS={n_ns}")
