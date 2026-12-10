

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
matplotlib.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42})
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator


if len(sys.argv) != 3:
    raise SystemExit("用法: python r.20c_CellOracle_panels_plot.py source_dir NEW_OUTPUT_DIR")

source_dir = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
if out_dir.exists():
    raise SystemExit("输出目录已存在，拒绝覆盖")
out_dir.mkdir(parents=True)


cells = pd.read_csv(source_dir / "18.celloracle_background_cells.csv")
assert len(cells) == 600
assert not cells["barcode"].duplicated().any()
assert np.isfinite(cells[["umap1", "umap2"]].to_numpy()).all()

tfs = ["ATF7", "ETV5", "KLF9", "MECP2", "MITF"]
cmap = plt.get_cmap("RdBu_r")


for idx, tf in enumerate(tfs):
    grid = pd.read_csv(source_dir / f"{idx * 3 + 3:02d}.{tf}_grid.csv")
    cell_ps = pd.read_csv(source_dir / f"{idx * 3 + 2:02d}.{tf}_cell_ps.csv")

    assert len(grid) == 1600
    assert len(cell_ps) == 432
    assert not grid["grid_id"].duplicated().any()
    assert cell_ps["barcode"].isin(cells["barcode"]).all()
    assert int(cell_ps["eligible"].sum()) == 97

    arrows = grid.loc[~grid["reference_mask"] & ~grid["simulation_mask"]].copy()
    eligible = grid.loc[grid["eligible"]].copy()
    assert len(arrows) == 980
    assert len(eligible) == 29
    assert np.isfinite(eligible[["x", "y", "ps", "pseudotime"]].to_numpy()).all()

    strength = np.hypot(arrows["perturb_x"], arrows["perturb_y"])
    scale = 0.5 / float(strength.max()) if float(strength.max()) > 0 else 1.0

    fig = plt.figure(figsize=(5.71, 2.05))
    ax_a = fig.add_axes([0.105, 0.24, 0.260, 0.44])
    ax_b = fig.add_axes([0.400, 0.24, 0.260, 0.44])
    ax_p = fig.add_axes([0.785, 0.24, 0.190, 0.44])

    for ax in (ax_a, ax_b):
        ax.scatter(
            cells["umap1"],
            cells["umap2"],
            s=2.2,
            c="#d4d4d4",
            edgecolors="none",
            rasterized=False,
        )
        ax.set_xlim(-8.6, 15.4)
        ax.set_ylim(-7.2, 7.2)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xticks([-5, 0, 5, 10, 15])
        ax.set_yticks([-6, 0, 6])
        ax.set_xlabel("UMAP 1", fontsize=8, labelpad=3)
        ax.tick_params(labelsize=8, pad=2, length=2.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    ax_a.set_ylabel("UMAP 2", fontsize=8, labelpad=3)
    ax_b.tick_params(axis="y", labelleft=False)

    
    ax_a.quiver(
        arrows["x"],
        arrows["y"],
        arrows["perturb_x"] * scale,
        arrows["perturb_y"] * scale,
        angles="xy",
        scale_units="xy",
        scale=1,
        color="#2c5d8a",
        width=0.0032,
        headwidth=3.2,
        headlength=4.2,
    )
    ax_a.set_title(tf, fontsize=9, fontweight="bold", pad=12)

    
    lo = float(eligible["ps"].min())
    hi = float(eligible["ps"].max())
    bound = max(abs(lo), abs(hi), 1e-12)
    norm = TwoSlopeNorm(vmin=-bound, vcenter=0.0, vmax=bound)
    ax_b.scatter(
        eligible["x"],
        eligible["y"],
        c=eligible["ps"],
        cmap=cmap,
        norm=norm,
        s=15,
        edgecolors="#333333",
        linewidths=0.25,
    )

    
    cax = fig.add_axes([0.435, 0.77, 0.210, 0.048])
    for k in range(128):
        color = cmap(k / 127.0)
        cax.add_patch(
            Rectangle(
                (k / 128.0, 0.0),
                1.0 / 128.0 + 0.001,
                1.0,
                facecolor=color,
                edgecolor=color,
                linewidth=0.05,
                antialiased=False,
            )
        )
    cax.set_xlim(0.0, 1.0)
    cax.set_ylim(0.0, 1.0)
    cax.set_yticks([])
    cax.set_xticks([0.0, 0.5, 1.0])
    cax.set_xticklabels([f"{-bound:.2g}", "0", f"{bound:.2g}"], fontsize=8)
    cax.xaxis.tick_top()
    cax.tick_params(axis="x", labelsize=8, pad=2, length=2)
    for spine in cax.spines.values():
        spine.set_linewidth(0.5)
    fig.text(0.420, 0.794, "PS", ha="right", va="center", fontsize=8)

    
    ax_p.scatter(
        eligible["pseudotime"],
        eligible["ps"],
        s=14,
        c="#447294",
        edgecolors="none",
    )
    ax_p.axhline(0.0, color="#888888", linestyle="--", linewidth=0.6)
    ax_p.set_xticks([4, 8, 12, 16])
    ax_p.yaxis.set_major_locator(MaxNLocator(4))
    ax_p.set_xlabel("Pseudotime", fontsize=8, labelpad=3)
    ax_p.set_ylabel("PS", fontsize=8, labelpad=3)
    ax_p.tick_params(labelsize=8, pad=2, length=2.5)
    ax_p.spines["top"].set_visible(False)
    ax_p.spines["right"].set_visible(False)

    fig.savefig(out_dir / f"{tf}_panels.png", dpi=300, facecolor="white")
    fig.savefig(out_dir / f"{tf}_panels.pdf", facecolor="white")
    plt.close(fig)

print("PLOT_OK 20c ->", out_dir)
