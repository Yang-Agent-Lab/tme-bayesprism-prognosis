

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
    "font.size": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False,
})
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


if len(sys.argv) != 6:
    raise SystemExit("用法: python r.14b_EMTAB_DEG_plot.py base_dir positions_dir NEW_OUTPUT_DIR font.ttf smoke|full")

base_dir = Path(sys.argv[1])
out_dir = Path(sys.argv[3])
mode = sys.argv[5]
if mode not in ("smoke", "full") or out_dir.exists():
    raise SystemExit("模式非法或输出目录已存在")

volcano_df = pd.read_csv(base_dir / "01.EMTAB_volcano_source.csv")
top_df = pd.read_csv(base_dir / "02.EMTAB_top10_each_direction.csv")
heat_df = pd.read_csv(base_dir / "04.EMTAB_heatmap_zscores.csv")
samples_df = pd.read_csv(base_dir / "05.EMTAB_heatmap_samples.csv")

assert len(top_df) == 20 and len(heat_df) == 20 and len(samples_df) == 240
if mode == "smoke":
    volcano_df = pd.concat(
        [volcano_df.head(1000), volcano_df[volcano_df["symbol"].isin(top_df["symbol"])]]
    ).drop_duplicates("symbol")

out_dir.mkdir(parents=True)


colors = {"Other": "#C8CDD3", "NS": "#C8CDD3", "Down": "#2B5C8F", "Up": "#D55E00"}
fig, ax = plt.subplots(figsize=(5.71, 4.3))
fig.subplots_adjust(left=0.13, right=0.97, bottom=0.14, top=0.96)

for direction in ["Other", "NS", "Down", "Up"]:
    sub = volcano_df[volcano_df["direction"] == direction]
    ax.scatter(
        sub["log2FC"],
        -np.log10(np.maximum(sub["padj"], 1e-300)),
        s=3,
        c=colors[direction],
        alpha=0.65,
        label=direction if len(sub) else None,
    )

for direction, xpos, align in [("Down", 0.02, "left"), ("Up", 0.98, "right")]:
    rows = top_df[top_df["direction"] == direction].sort_values("padj")
    for idx, (_, row) in enumerate(rows.iterrows()):
        ax.annotate(
            str(row["symbol"]),
            xy=(row["log2FC"], -np.log10(max(row["padj"], 1e-300))),
            xycoords="data",
            xytext=(xpos, 0.91 - idx * 0.092),
            textcoords="axes fraction",
            ha=align,
            va="center",
            fontsize=8,
            arrowprops={"arrowstyle": "-", "color": "#888888", "lw": 0.4},
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.7, "pad": 0.2},
        )

ax.set_xlabel("log2 fold change")
ax.set_ylabel("-log10 adjusted P")
ax.legend(loc="upper center", ncol=3, fontsize=8, frameon=True, markerscale=2)
fig.savefig(out_dir / "EMTAB_volcano.png", dpi=300, facecolor="white")
fig.savefig(out_dir / "EMTAB_volcano.pdf", facecolor="white")
plt.close(fig)


sample_names = samples_df["sample"].astype(str).tolist()
assert list(heat_df.columns[1:]) == sample_names
mat = heat_df.iloc[:, 1:].to_numpy(dtype=float)
assert np.isfinite(mat).all()
lim = max(abs(float(mat.min())), abs(float(mat.max())))

fig = plt.figure(figsize=(5.71, 5.1))
ax = fig.add_axes([0.24, 0.10, 0.60, 0.75])
bar = fig.add_axes([0.24, 0.855, 0.60, 0.035])
n_samples = len(samples_df)
conditions = samples_df["condition"].astype(str).tolist()
levels = list(dict.fromkeys(conditions))
pal = [{"Normal": "#2B5C8F", "Tumor": "#D55E00"}.get(x, "#999999") for x in levels]

start_idx = 0
for idx in range(1, n_samples + 1):
    if idx == n_samples or conditions[idx] != conditions[start_idx]:
        bar.add_patch(
            Rectangle(
                (start_idx, 0),
                idx - start_idx,
                1,
                facecolor=pal[levels.index(conditions[start_idx])],
                edgecolor="none",
                antialiased=False,
            )
        )
        start_idx = idx
bar.set_xlim(0, n_samples)
bar.set_ylim(0, 1)
bar.axis("off")

im = ax.pcolormesh(
    np.arange(n_samples + 1),
    np.arange(len(mat) + 1),
    mat,
    cmap="RdBu_r",
    vmin=-lim,
    vmax=lim,
    edgecolors="face",
    linewidth=0.35,
    antialiased=False,
)
ax.set_xlim(0, n_samples)
ax.set_ylim(len(mat), 0)
ax.set_xticks([])
ax.set_yticks(np.arange(len(mat)) + 0.5, heat_df.iloc[:, 0].astype(str), fontsize=8.5)
ax.tick_params(length=0)
ax.legend(
    handles=[Rectangle((0, 0), 1, 1, color=pal[i], label=lvl) for i, lvl in enumerate(levels)],
    loc="lower center",
    bbox_to_anchor=(0.5, 1.07),
    ncol=len(levels),
    frameon=False,
    fontsize=8.5,
)

cax = fig.add_axes([0.87, 0.24, 0.018, 0.45])
cb = fig.colorbar(im, cax=cax)
cb.set_label("Row Z", fontsize=8.5)
cb.ax.tick_params(labelsize=8.5)
cb.solids.set_edgecolor("face")
cb.solids.set_linewidth(0.35)
cb.solids.set_antialiased(False)
cb.solids.set_rasterized(False)

fig.savefig(out_dir / "EMTAB_heatmap.png", dpi=300, facecolor="white")
fig.savefig(out_dir / "EMTAB_heatmap.pdf", facecolor="white")
plt.close(fig)

print("PLOT_OK 14b EMTAB", mode, "output", out_dir)
