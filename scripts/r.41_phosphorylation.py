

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
from matplotlib.lines import Line2D

if len(sys.argv) != 2:
    raise SystemExit("用法: python r.41_phosphorylation.py NEW_OUTPUT_DIR")

out_dir = Path(sys.argv[1])
if out_dir.exists():
    raise SystemExit("输出目录已存在，拒绝覆盖")
out_dir.mkdir(parents=True)

base = Path(__file__).resolve().parent / "41_phosphorylation"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})

sites = pd.read_csv(base / "tables/phosphositeplus_sites_via_iptmnet.csv")
assert sites.groupby("gene").size().to_dict() == {"COLEC12": 10, "GPX3": 4}

colors = {"S": "#0072B2", "T": "#D55E00", "Y": "#7B3294"}
colec12_positions = {
    "Y16": (0, 1.57),
    "T69": (25, 1.12),
    "T74": (52, 1.57),
    "T78": (79, 1.12),
    "T104": (106, 1.57),
    "S106": (133, 1.12),
    "S109": (160, 1.57),
    "T110": (187, 1.12),
}

fig, axes = plt.subplots(2, 1, figsize=(5.71, 3.8))
for ax, (gene, accession, length) in zip(axes, [("COLEC12", "Q5KU26", 742), ("GPX3", "P22352", 226)]):
    sub = sites[sites["gene"].eq(gene)].sort_values("position")
    ax.hlines(0, 1, length, color="black", linewidth=1.4)
    for j, row in enumerate(sub.itertuples()):
        color = colors[row.residue]
        ax.vlines(row.position, 0, 0.62, color=color, linewidth=1)
        ax.plot(row.position, 0.62, "o", color=color, markersize=5)
        if gene == "COLEC12":
            label_x, label_y = colec12_positions.get(row.site, (row.position, 0.9 + (j % 3) * 0.28))
        else:
            label_x, label_y = (row.position, 0.9 + (j % 3) * 0.28)
        ax.annotate(
            row.site,
            (row.position, 0.62),
            xytext=(label_x, label_y),
            ha="center",
            va="bottom",
            fontsize=8,
            color=color,
            arrowprops={"arrowstyle": "-", "color": color, "lw": 0.6, "connectionstyle": "angle,angleA=90,angleB=0,rad=0"},
        )
    if gene == "GPX3":
        ax.plot(73, 0, marker="D", color="#555555", markersize=5)
        ax.annotate("Sec73", (73, 0), xytext=(73, -0.38), ha="center", fontsize=8, color="#555555")
    ax.set_title(f"{gene}  {accession}  ({length} aa)", loc="left", fontsize=11, pad=10)
    ax.set(xlim=(-length * 0.02, length * 1.02), ylim=(-0.55, 1.85), xlabel="Amino acid position", yticks=[])
    ax.spines[["top", "left", "right"]].set_visible(False)

handles = [Line2D([0], [0], marker="o", linestyle="", color=c, label=k) for k, c in colors.items()]
handles.append(Line2D([0], [0], marker="D", linestyle="", color="#555555", label="Sec73"))
fig.legend(handles=handles, loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.99))
fig.tight_layout(rect=(0, 0, 1, 0.91), h_pad=2)

for ext in ("png", "pdf"):
    fig.savefig(out_dir / f"Fig29a_phosphorylation_sites.{ext}", dpi=300)
plt.close(fig)

print("POINT41_PLOT_OK")
