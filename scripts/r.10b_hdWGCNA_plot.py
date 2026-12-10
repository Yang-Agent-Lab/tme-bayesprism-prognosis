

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
matplotlib.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
})
import matplotlib.pyplot as plt


if len(sys.argv) != 2:
    raise SystemExit("用法: python r.10b_hdWGCNA_plot.py NEW_OUTPUT_DIR")

out_dir = Path(sys.argv[1])
if out_dir.exists():
    raise SystemExit("输出目录已存在，拒绝覆盖")

root_dir = Path.cwd()
sc_out = out_dir / "SC"
sc_out.mkdir(parents=True)


kme_df = pd.read_csv(root_dir / "00_resources/sc_inputs/hdwgcna/module_membership_with_kME.csv")
modules = sorted(set(kme_df["module"]) - {"grey"})
assert len(modules) == 13

fig, axes = plt.subplots(5, 3, figsize=(5.71, 6.8))
fig.subplots_adjust(left=0.09, right=0.98, bottom=0.06, top=0.97, wspace=0.50, hspace=0.65)
for ax, mod in zip(axes.flat, modules):
    sub = kme_df[kme_df["module"] == mod].sort_values("own_kME", ascending=False)
    ax.plot(np.arange(len(sub)), sub["own_kME"], color="#447ca5", lw=0.8)
    ax.set_title(mod, fontsize=8.5)
    ax.tick_params(labelsize=8)
    ax.set_ylim(-0.15, 1.10)
    top5 = "\n".join(sub["gene_name"].head(5).astype(str))
    ax.text(
        0.98,
        0.97,
        top5,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.5,
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none", "pad": 0},
    )
for ax in axes.flat[13:]:
    ax.set_visible(False)

fig.savefig(sc_out / "Fig9c_PlotKMEs.png", dpi=300, facecolor="white")
fig.savefig(sc_out / "Fig9c_PlotKMEs.pdf", facecolor="white")
plt.close(fig)


corr_df = pd.read_csv(
    root_dir / "00_resources/sc_inputs/hdwgcna/module_correlations.csv"
).set_index("module")
corr_df = corr_df.loc[corr_df.index, corr_df.index]
corr_mat = corr_df.to_numpy(dtype=float)

fig, ax = plt.subplots(figsize=(5.71, 4.9))
fig.subplots_adjust(left=0.19, right=0.94, bottom=0.22, top=0.98)
im = ax.pcolormesh(
    np.arange(corr_mat.shape[1] + 1),
    np.arange(corr_mat.shape[0] + 1),
    corr_mat,
    cmap="RdBu_r",
    vmin=-1.0,
    vmax=1.0,
    edgecolors="face",
    linewidth=0.15,
    antialiased=False,
)
ax.invert_yaxis()
ax.set_xticks(np.arange(13) + 0.5, corr_df.columns, rotation=55, ha="right", fontsize=8)
ax.set_yticks(np.arange(13) + 0.5, corr_df.index, fontsize=8)
for i in range(13):
    for j in range(13):
        val = corr_df.iloc[i, j]
        ax.text(
            j + 0.5,
            i + 0.5,
            f"{val:.1f}",
            ha="center",
            va="center",
            fontsize=8,
            color="white" if abs(val) > 0.65 else "black",
        )
cb = fig.colorbar(im, ax=ax, shrink=0.65, pad=0.02)
cb.solids.set_rasterized(False)
cb.solids.set_edgecolor("face")
cb.solids.set_linewidth(0.3)
cb.solids.set_antialiased(False)
cb.ax.tick_params(labelsize=8)

fig.savefig(sc_out / "Fig9d_ModuleCorrelogram.png", dpi=300, facecolor="white")
fig.savefig(sc_out / "Fig9d_ModuleCorrelogram.pdf", facecolor="white")
plt.close(fig)


aucell_df = pd.read_csv(root_dir / "10_hdWGCNA/SC/subcluster_module_aucell.csv")
aucell_piv = aucell_df.pivot(index="module", columns="subcluster", values="mean_aucell")
aucell_mat = aucell_piv.to_numpy(dtype=float)

fig, ax = plt.subplots(figsize=(5.71, 4.5))
fig.subplots_adjust(left=0.20, right=0.95, bottom=0.15, top=0.98)
im = ax.pcolormesh(
    np.arange(aucell_mat.shape[1] + 1),
    np.arange(aucell_mat.shape[0] + 1),
    aucell_mat,
    cmap="Blues",
    edgecolors="face",
    linewidth=0.15,
    antialiased=False,
)
ax.invert_yaxis()
ax.set_xticks(np.arange(len(aucell_piv.columns)) + 0.5, aucell_piv.columns, fontsize=8)
ax.set_yticks(np.arange(len(aucell_piv.index)) + 0.5, aucell_piv.index, fontsize=8)
ax.set_xlabel("Subcluster")

cb = fig.colorbar(im, ax=ax, shrink=0.65, pad=0.02)
cb.solids.set_rasterized(False)
cb.solids.set_edgecolor("face")
cb.solids.set_linewidth(0.3)
cb.solids.set_antialiased(False)
cb.ax.tick_params(labelsize=8)

fig.savefig(sc_out / "subcluster_module_aucell.png", dpi=300, facecolor="white")
fig.savefig(sc_out / "subcluster_module_aucell.pdf", facecolor="white")
plt.close(fig)


ct_df = pd.read_csv(root_dir / "10_hdWGCNA/SC/module_celltype_correlations.csv")
rho_piv = ct_df.pivot(index="module", columns="celltype", values="rho")
q_piv = ct_df.pivot(index="module", columns="celltype", values="p_BH").reindex(
    index=rho_piv.index, columns=rho_piv.columns
)
rho_mat = rho_piv.to_numpy(dtype=float)

fig, ax = plt.subplots(figsize=(5.71, 4.3))
fig.subplots_adjust(left=0.20, right=0.95, bottom=0.25, top=0.98)
im = ax.pcolormesh(
    np.arange(rho_mat.shape[1] + 1),
    np.arange(rho_mat.shape[0] + 1),
    rho_mat,
    cmap="RdBu_r",
    vmin=-1.0,
    vmax=1.0,
    edgecolors="face",
    linewidth=0.15,
    antialiased=False,
)
ax.invert_yaxis()
ax.set_xticks(np.arange(len(rho_piv.columns)) + 0.5, rho_piv.columns, rotation=45, ha="right", fontsize=8)
ax.set_yticks(np.arange(len(rho_piv.index)) + 0.5, rho_piv.index, fontsize=8)

for i in range(len(rho_piv.index)):
    for j in range(len(rho_piv.columns)):
        qv = q_piv.iloc[i, j]
        stars = "***" if qv < 0.001 else ("**" if qv < 0.01 else ("*" if qv < 0.05 else ""))
        ax.text(j + 0.5, i + 0.5, stars, ha="center", va="center", fontsize=8)

cb = fig.colorbar(im, ax=ax, shrink=0.65, pad=0.02)
cb.solids.set_rasterized(False)
cb.solids.set_edgecolor("face")
cb.solids.set_linewidth(0.3)
cb.solids.set_antialiased(False)
cb.ax.tick_params(labelsize=8)

fig.savefig(sc_out / "module_celltype_correlations.png", dpi=300, facecolor="white")
fig.savefig(sc_out / "module_celltype_correlations.pdf", facecolor="white")
plt.close(fig)

print("PLOT_OK 10b ->", sc_out)
