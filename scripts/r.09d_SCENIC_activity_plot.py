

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


if len(sys.argv) != 6:
    raise SystemExit("用法: python r.09d_SCENIC_activity_plot.py patient_regulon_activity.csv all_tests.csv NEW_OUTPUT_DIR font.ttf smoke|full")

activity_path = Path(sys.argv[1])
tests_path = Path(sys.argv[2])
out_dir = Path(sys.argv[3])
mode = sys.argv[5]
if mode not in ("smoke", "full") or out_dir.exists():
    raise SystemExit("模式非法或输出目录已存在")

tests_df = pd.read_csv(tests_path)
activity_df = pd.read_csv(activity_path)

sig_regs = tests_df.loc[tests_df["p"] < 0.05].sort_values("p")["regulon"].tolist()
assert len(sig_regs) == 18
if mode == "smoke":
    sig_regs = sig_regs[:4]

patients = sorted(activity_df["patient"].unique())
assert len(patients) == 10


matrix_rows = []
for reg in sig_regs:
    sub = activity_df[activity_df["regulon"] == reg].set_index("patient").loc[patients]
    vals = sub[["normal_auc", "tumor_auc"]].to_numpy(dtype=float).flatten()
    if vals.max() > vals.min():
        scaled = (vals - vals.min()) / (vals.max() - vals.min())
    else:
        scaled = vals * 0.0
    matrix_rows.append(scaled)
mat = np.array(matrix_rows, dtype=float)


fig, ax = plt.subplots(figsize=(5.71, 4.8))
fig.subplots_adjust(left=0.34, right=0.94, bottom=0.16, top=0.98)

im = ax.pcolormesh(
    np.arange(mat.shape[1] + 1),
    np.arange(mat.shape[0] + 1),
    mat,
    cmap="Blues",
    vmin=0.0,
    vmax=1.0,
    edgecolors="face",
    linewidth=0.15,
    antialiased=False,
)
ax.invert_yaxis()
ax.set_yticks(np.arange(len(sig_regs)) + 0.5, sig_regs, fontsize=8)
ax.set_xticks(np.arange(20) + 0.5, ["N", "T"] * 10, fontsize=8)
ax.set_xlabel("Paired patients (normal / tumor)")

cb = fig.colorbar(im, ax=ax, shrink=0.65, pad=0.02)
cb.solids.set_rasterized(False)
cb.solids.set_edgecolor("face")
cb.solids.set_linewidth(0.3)
cb.solids.set_antialiased(False)
cb.ax.tick_params(labelsize=8)

out_dir.mkdir(parents=True)
fig.savefig(out_dir / "Fig8_paired_activity_top.png", dpi=300, facecolor="white")
fig.savefig(out_dir / "Fig8_paired_activity_top.pdf", facecolor="white")
plt.close(fig)
print("PLOT_OK 09d", mode, "regulons", len(sig_regs), "pairs", len(patients), "output", out_dir)
