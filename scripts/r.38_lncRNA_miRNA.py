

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
    raise SystemExit("用法: python r.38_lncRNA_miRNA.py NEW_OUTPUT_DIR")

out_dir = Path(sys.argv[1])
if out_dir.exists():
    raise SystemExit("输出目录已存在，拒绝覆盖")
out_dir.mkdir(parents=True)

base = Path(__file__).resolve().parent / "38_lncRNA_miRNA"
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})

nodes = pd.read_csv(base / "tables/Fig27b_cytoscape_nodes.tsv", sep="\t")
edges = pd.read_csv(base / "tables/Fig27b_cytoscape_edges.tsv", sep="\t")
assert len(nodes) == 20 and len(edges) == 26
assert (set(edges["source"]) | set(edges["target"])) == set(nodes["id"])

colors = {"mRNA": "#bd473f", "miRNA": "#8cb5d3", "lncRNA": "#e8c07d"}
pos = {}
for typ, x_val in [("lncRNA", 0), ("miRNA", 1), ("mRNA", 2)]:
    names = sorted(nodes.loc[nodes["type"].eq(typ), "id"])
    for i, name in enumerate(names):
        pos[name] = (x_val, (i + 1) / (len(names) + 1))

fig, ax = plt.subplots(figsize=(5.71, 4.8))
for row in edges.itertuples():
    a_pt, b_pt = pos[row.source], pos[row.target]
    ax.plot([a_pt[0], b_pt[0]], [a_pt[1], b_pt[1]], color="#aab0b6", lw=0.8, zorder=1)
for row in nodes.itertuples():
    x_val, y_val = pos[row.id]
    ax.scatter(x_val, y_val, s=230, c=colors[row.type], edgecolors="#555555", linewidths=0.6, zorder=3)
    dx = -0.045 if row.type == "lncRNA" else 0.045
    ax.text(
        x_val + dx,
        y_val,
        row.label,
        ha="right" if dx < 0 else "left",
        va="center",
        fontsize=9,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 1.2},
        zorder=4,
    )

handles = [Line2D([], [], marker="o", linestyle="", color=colors[t], label=t, markersize=9) for t in ("mRNA", "miRNA", "lncRNA")]
ax.legend(handles=handles, loc="upper left", frameon=False, ncol=3)
ax.set(xlim=(-0.55, 2.55), ylim=(-0.02, 1.08))
ax.axis("off")

for ext in ("png", "pdf"):
    fig.savefig(out_dir / f"Fig27b_lncRNA_miRNA.{ext}", dpi=300, facecolor="white")
plt.close(fig)

print("POINT38_PLOT_OK")
