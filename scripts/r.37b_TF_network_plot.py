

import os
import sys
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["MPLBACKEND"] = "Agg"

import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

if len(sys.argv) != 2:
    raise SystemExit("用法: python r.37b_TF_network_plot.py NEW_OUTPUT_DIR")

out_dir = Path(sys.argv[1])
if out_dir.exists():
    raise SystemExit("输出目录已存在，拒绝覆盖")
out_dir.mkdir(parents=True)

root_dir = Path.cwd()
plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42})

d = pd.read_csv(root_dir / "37_TF_network/05.scenic_predicted_edges.csv")
tfs = sorted(d["tf"].unique())
targets = sorted(d["target"].unique())

pos = {}
for i, t_name in enumerate(tfs):
    pos[t_name] = (0.18, 1.0 - (i + 1) / (len(tfs) + 1))
for i, g_name in enumerate(targets):
    pos[g_name] = (0.80, 1.0 - (i + 1) / (len(targets) + 1))

fig, ax = plt.subplots(figsize=(5.71, 4.6))
for r in d.itertuples():
    ax.add_patch(
        FancyArrowPatch(
            pos[r.tf],
            pos[r.target],
            arrowstyle="-|>",
            mutation_scale=12,
            color="#8a939d",
            shrinkA=23,
            shrinkB=23,
        )
    )
for name, (x_val, y_val) in pos.items():
    is_target = name in targets
    ax.scatter(
        x_val,
        y_val,
        s=1100 if is_target else 750,
        color="#d4a66b" if is_target else "#87abc8",
        edgecolor="#444",
        zorder=3,
    )
    ax.text(x_val, y_val, name, ha="center", va="center", fontsize=9, zorder=4)

ax.set(xlim=(-0.02, 1.02), ylim=(0, 1))
ax.axis("off")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(out_dir / f"Fig27a_SCENIC.{ext}", dpi=300)
plt.close(fig)

print("POINT37B_PLOT_OK")
