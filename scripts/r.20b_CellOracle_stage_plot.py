

import csv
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
matplotlib.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42})
import matplotlib.pyplot as plt


if len(sys.argv) != 5:
    raise SystemExit("用法: python r.20b_CellOracle_stage_plot.py grid_dir NEW_OUTPUT_DIR font.ttf smoke|full")

grid_dir = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
mode = sys.argv[4]
if mode not in ("smoke", "full") or out_dir.exists():
    raise SystemExit("模式非法或输出目录已存在")

stage_ref = pd.read_csv(grid_dir / "17.stage_results.csv")
factors = ["ATF7", "ETV5", "KLF9", "MECP2", "MITF"]
stages = ["early", "middle", "late"]


fig, axes = plt.subplots(2, 3, figsize=(5.71, 4.2))
fig.subplots_adjust(left=0.155, right=0.975, top=0.91, bottom=0.11, wspace=0.46, hspace=0.52)
fig.text(0.032, 0.50, "Perturbation score", rotation=90, va="center", fontsize=8.5)

frozen_axis = None
for ax, factor in zip(axes.flat, factors):
    files = list(grid_dir.glob("*." + factor + "_grid.csv"))
    assert len(files) == 1
    with files[0].open(newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 1600 and len({r["grid_id"] for r in rows}) == 1600

    rows = [r for r in rows if r["eligible"].lower() == "true"]
    assert Counter(r["stage"] for r in rows) == {"early": 5, "middle": 13, "late": 11}

    cur_axis = sorted(
        (r["grid_id"], r["stage"], r["pseudotime"], r["n_cells"], r["n_donors"])
        for r in rows
    )
    if frozen_axis is None:
        frozen_axis = cur_axis
    else:
        assert frozen_axis == cur_axis
    assert all(math.isfinite(float(r["ps"])) for r in rows)

    groups = []
    for stage in stages:
        vals = [float(r["ps"]) for r in rows if r["stage"] == stage]
        ref_rows = stage_ref[(stage_ref["tf"] == factor) & (stage_ref["stage"] == stage)]
        assert len(ref_rows) >= 1
        assert abs(float(np.mean(vals)) - float(ref_rows["grid_mean_ps"].iloc[0])) < 1e-12
        assert abs(float(np.median(vals)) - float(ref_rows["grid_median_ps"].iloc[0])) < 1e-12
        groups.append(vals[:2] if mode == "smoke" else vals)

    ax.boxplot(
        groups,
        positions=[1, 2, 3],
        widths=0.48,
        showfliers=False,
        patch_artist=True,
        boxprops={"facecolor": "white", "edgecolor": "#4b9c9c"},
        medianprops={"color": "#4b9c9c", "linewidth": 1.2},
        whiskerprops={"color": "#4b9c9c"},
        capprops={"color": "#4b9c9c"},
    )

    for i, stage in enumerate(stages, 1):
        stage_pairs = [(int(r["grid_id"]), float(r["ps"])) for r in rows if r["stage"] == stage]
        stage_pairs.sort()
        if mode == "smoke":
            stage_pairs = stage_pairs[:2]
        for j, (_, ps_val) in enumerate(stage_pairs):
            jitter_x = i if len(stage_pairs) == 1 else i + (j / (len(stage_pairs) - 1) - 0.5) * 0.30
            ax.scatter(jitter_x, ps_val, s=10, c="#4b9c9c", alpha=0.70, linewidths=0)

    ax.axhline(0.0, color="#999999", linewidth=0.6, linestyle="--")
    ax.set_xticks([1, 2, 3])
    ax.set_xticklabels(stages, fontsize=8.5)
    ax.tick_params(axis="y", labelsize=8.5)
    ax.set_title(factor, fontsize=9.5, pad=5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

axes.flat[5].set_visible(False)


out_dir.mkdir(parents=True)
fig.savefig(out_dir / "Fig15d_stage_ps.png", dpi=300, facecolor="white")
fig.savefig(out_dir / "Fig15d_stage_ps.pdf", facecolor="white")
plt.close(fig)
print("PLOT_OK 20b", mode, "verified against 17.stage_results.csv ->", out_dir)
