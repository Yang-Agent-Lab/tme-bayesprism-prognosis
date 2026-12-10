

import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["MPLBACKEND"] = "Agg"

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

root_dir = Path(__file__).resolve().parent
out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(os.environ.get("OUTPUT_DIR", root_dir / "35_MSI_MANTIS"))
out_dir.mkdir(parents=True, exist_ok=True)
input_dir = Path(os.environ.get("INPUT_MANTIS_DIR", root_dir / "35_MSI_MANTIS"))
plt.rcParams.update({
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 9,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.linewidth": 0.7,
})

rng = np.random.default_rng(TME)
colors = ["#DF9B8B", "#69B8B8"]
m = pd.read_csv(input_dir / "patient_expression.csv")
mt = pd.read_csv(input_dir / "mantis_gene_tests.csv")


fig, aa = plt.subplots(1, 2, figsize=(5.71, 3.4))
fig.subplots_adjust(left=0.12, right=0.97, bottom=0.18, top=0.80, wspace=0.40)
for ax, gene in zip(aa, ["COLEC12", "GPX3"]):
    z = m[m["gene"] == gene]
    vals_arr = np.asarray(z["expression"])
    grp_arr = np.asarray(z["msi_class"])
    grp_order = sorted(set(grp_arr))
    for i, grp in enumerate(grp_order):
        v = vals_arr[grp_arr == grp]
        ax.scatter(i + 1 + rng.uniform(-0.17, 0.17, len(v)), v, s=3, color=colors[i], alpha=0.32, edgecolors="none", zorder=1)
        ax.boxplot(
            v,
            positions=[i + 1],
            widths=0.4,
            patch_artist=True,
            showfliers=False,
            manage_ticks=False,
            boxprops={"facecolor": "none", "edgecolor": colors[i], "linewidth": 1},
            medianprops={"color": colors[i], "linewidth": 1.2},
            whiskerprops={"color": colors[i]},
            capprops={"color": colors[i]},
        )
    p_val = float(mt.loc[mt["gene"] == gene, "group_BH"].iloc[0])
    stars = " ***" if p_val < 0.001 else " **" if p_val < 0.01 else " *" if p_val < 0.05 else ""
    ax.set_xticks([1, 2], ("≤ 0.4", "> 0.4"))
    ax.set_title(f"{gene}\nBH P = {p_val:.2g}{stars}", fontsize=8.5)
    ax.set_xlabel("MANTIS score group")
    ax.set_ylabel("Expression log2(TPM + 1)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(width=0.7, length=3)

fig.savefig(out_dir / "Fig25a.png", dpi=600, facecolor="white")
fig.savefig(out_dir / "Fig25a.pdf", facecolor="white")
plt.close(fig)


fig, aa = plt.subplots(1, 2, figsize=(5.71, 3.4))
fig.subplots_adjust(left=0.12, right=0.97, bottom=0.18, top=0.86, wspace=0.42)
for ax, gene in zip(aa, ["COLEC12", "GPX3"]):
    z = m[m["gene"] == gene]
    t_row = mt[mt["gene"] == gene].iloc[0]
    x_vals = z["msi_score"].to_numpy()
    y_vals = z["expression"].to_numpy()
    ax.scatter(x_vals, y_vals, s=5, alpha=0.35, color="#577DA2", edgecolors="none")
    slope, intercept = np.polyfit(x_vals, y_vals, 1)
    xx = np.array([float(np.min(x_vals)), float(np.max(x_vals))])
    ax.plot(xx, slope * xx + intercept, color="#D78B78", lw=1)
    p_val = float(t_row["correlation_BH"])
    stars = " ***" if p_val < 0.001 else " **" if p_val < 0.01 else " *" if p_val < 0.05 else ""
    ax.set_title(gene, fontsize=9)
    ax.text(0.04, 0.96, f"Spearman r = {float(t_row['rho']):.2f}\nBH P = {p_val:.2g}{stars}", transform=ax.transAxes, va="top", fontsize=8.5)
    ax.set_xlabel("MANTIS score")
    ax.set_ylabel("Expression log2(TPM + 1)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(width=0.7, length=3)

fig.savefig(out_dir / "Fig25b_MANTIS_spearman.png", dpi=600, facecolor="white")
fig.savefig(out_dir / "Fig25b_MANTIS_spearman.pdf", facecolor="white")
plt.close(fig)

print("POINT35B_PLOT_OK")
