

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


if len(sys.argv) != 5:
    raise SystemExit("用法: python r.09c_SCENIC_RSS_plot.py rss_all.csv NEW_OUTPUT_DIR font.ttf smoke|full")

source_path = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
mode = sys.argv[4]
if mode not in ("smoke", "full") or out_dir.exists():
    raise SystemExit("模式非法或输出目录已存在")

rss_df = pd.read_csv(source_path)
clusters = [f"Cluster_{i}" for i in range(10)]
assert len(rss_df) == 217 and rss_df["regulon"].nunique() == 217
assert set(rss_df.columns) == set(["regulon"] + clusters)
assert np.isfinite(rss_df[clusters].to_numpy(dtype=float)).all()
if mode == "smoke":
    rss_df = rss_df.head(20).copy()


fig, axes = plt.subplots(5, 2, figsize=(5.71, 6.5))
fig.subplots_adjust(left=0.12, right=0.98, bottom=0.07, top=0.97, wspace=0.42, hspace=0.65)

for idx, ax in enumerate(axes.flat):
    col = f"Cluster_{idx}"
    sub = rss_df.sort_values(col, ascending=False).reset_index(drop=True)
    ax.plot(np.arange(1, len(sub) + 1), sub[col], color="#356f9e", lw=1.0)
    ax.set_title(col, fontsize=8.5)
    ax.tick_params(labelsize=8)
    ax.set_xlabel("Rank" if idx >= 8 else "", fontsize=8)
    ax.set_ylabel("RSS", fontsize=8)
    top3_names = "\n".join(str(s).split(" (")[0] for s in sub["regulon"].head(3))
    ax.text(
        0.98,
        0.93,
        top3_names,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=8,
        bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none", "pad": 1},
    )


out_dir.mkdir(parents=True)
fig.savefig(out_dir / "Fig8_RSS.png", dpi=300, facecolor="white")
fig.savefig(out_dir / "Fig8_RSS.pdf", facecolor="white")
plt.close(fig)
print("PLOT_OK 09c", mode, "regulons", len(rss_df), "clusters", len(clusters), "output", out_dir)
