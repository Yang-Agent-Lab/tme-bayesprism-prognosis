

import os
import subprocess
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


if len(sys.argv) != 2:
    raise SystemExit("用法: python r.12b_sc_DEG_plot.py NEW_OUTPUT_DIR")

out_dir = Path(sys.argv[1])
if out_dir.exists():
    raise SystemExit("输出目录已存在，拒绝覆盖")

root_dir = Path.cwd()
sc_out = out_dir / "SC"
sc_out.mkdir(parents=True)


r_extract_code = (
    'suppressPackageStartupMessages({library(DESeq2); library(pheatmap)}); '
    'base <- "00_resources/sc_inputs/gse178341"; '
    'a <- read.csv(file.path(base, "results_with_mapping.csv")); '
    's <- read.csv(file.path(base, "compatible_strict.csv")); '
    'x <- a[!is.na(a$mapped_unique_agree) & a$mapped_unique_agree & !is.na(a$padj) & !is.na(a$log2FoldChange), ]; '
    'x$direction <- "Other"; '
    'x$direction[x$gene_id %in% s$gene_id & x$log2FoldChange > 0] <- "Up"; '
    'x$direction[x$gene_id %in% s$gene_id & x$log2FoldChange < 0] <- "Down"; '
    'stopifnot(setequal(x$gene_id[x$direction != "Other"], s$gene_id)); '
    'u <- x[x$direction == "Up", ]; d <- x[x$direction == "Down", ]; '
    'u <- u[order(-u$log2FoldChange, u$padj, u$gene_id), ]; '
    'd <- d[order(d$log2FoldChange, d$padj, d$gene_id), ]; '
    'f <- readRDS("00_resources/sc_inputs/gse178341/deseq2_fit.rds"); '
    'md <- as.data.frame(colData(f)); '
    'stopifnot(nrow(md) == 62, length(unique(md$patient)) == 31, all(table(md$patient, md$condition) == 1)); '
    'g <- rbind(head(u, 5), head(d, 5)); '
    'm <- log2(counts(f, normalized = TRUE)[g$gene_id, , drop = FALSE] + 1); '
    'rownames(m) <- g$mapped_gene; '
    'p <- pheatmap(m, scale = "row", cluster_cols = TRUE, silent = TRUE); '
    'z <- t(scale(t(m))); '
    'z <- z[p$tree_row$order, p$tree_col$order, drop = FALSE]; '
    'md <- md[p$tree_col$order, , drop = FALSE]; '
    'o <- Sys.getenv("POINT12B_WORK_DIR"); '
    'write.csv(x, file.path(o, "sc_volcano.csv"), row.names = FALSE); '
    'write.csv(rbind(head(u, 10), head(d, 10)), file.path(o, "sc_top.csv"), row.names = FALSE); '
    'write.csv(data.frame(gene = rownames(z), z, check.names = FALSE), file.path(o, "sc_heat.csv"), row.names = FALSE); '
    'write.csv(data.frame(sample = colnames(z), condition = as.character(md$condition)), file.path(o, "sc_samples.csv"), row.names = FALSE)'
)
env = os.environ.copy()
env["POINT12B_WORK_DIR"] = str(out_dir)
subprocess.run(
    ["/data/nas2/software/miniconda3/envs/R4.3.3/bin/Rscript", "--vanilla", "-e", r_extract_code],
    cwd=str(root_dir),
    env=env,
    check=True,
)

volcano_df = pd.read_csv(out_dir / "sc_volcano.csv").rename(
    columns={"mapped_gene": "symbol", "log2FoldChange": "log2FC"}
)
top_df = pd.read_csv(out_dir / "sc_top.csv").rename(columns={"log2FoldChange": "log2FC"})
top_df["symbol"] = top_df["mapped_gene"]
heat_df = pd.read_csv(out_dir / "sc_heat.csv")
samples_df = pd.read_csv(out_dir / "sc_samples.csv")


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
fig.savefig(sc_out / "fig10b.png", dpi=300, facecolor="white")
fig.savefig(sc_out / "fig10b.pdf", facecolor="white")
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

fig.savefig(sc_out / "fig10c.png", dpi=300, facecolor="white")
fig.savefig(sc_out / "fig10c.pdf", facecolor="white")
plt.close(fig)

print("PLOT_OK 12b ->", sc_out)
