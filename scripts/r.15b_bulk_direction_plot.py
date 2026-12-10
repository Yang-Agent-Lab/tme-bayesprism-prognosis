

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
matplotlib.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False,
})
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


if len(sys.argv) != 3:
    raise SystemExit("用法: python r.15b_bulk_direction_plot.py FROZEN_15_BULK_DIR OUTPUT_DIR")

source_dir = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
out_dir.mkdir(parents=True, exist_ok=True)

up_df = pd.read_csv(source_dir / "03.Fig11e_Up_counts.csv")
down_df = pd.read_csv(source_dir / "06.Fig11e_Down_counts.csv")

assert list(up_df["region"]) == ["TCGA only", "Same direction", "E-MTAB only"]
assert list(down_df["region"]) == ["TCGA only", "Same direction", "E-MTAB only"]

up_vals = [int(v) for v in up_df["count"].tolist()]
down_vals = [int(v) for v in down_df["count"].tolist()]
assert up_vals == [1241, 957, 538]
assert down_vals == [1837, 2276, 459]
assert up_vals[1] + down_vals[1] == 3233


panels = [
    ("Up", up_vals, "TCGA (Up)", "E-MTAB-12862 (Up)"),
    ("Down", down_vals, "TCGA (Down)", "E-MTAB-12862 (Down)"),
]

for direction, vals, left_name, right_name in panels:
    n_left_only = vals[0]
    n_both = vals[1]
    n_right_only = vals[2]
    n_union = n_left_only + n_both + n_right_only
    n_left_total = n_left_only + n_both
    n_right_total = n_both + n_right_only

    p_left = round(100.0 * n_left_only / n_union, 1)
    p_both = round(100.0 * n_both / n_union, 1)
    p_right = round(100.0 * n_right_only / n_union, 1)
    assert abs((p_left + p_both + p_right) - 100.0) <= 0.11

    fig, ax = plt.subplots(figsize=(5.71, 3.85))
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.04, top=0.96)
    ax.set_aspect("equal")
    ax.set_xlim(-3.75, 3.75)
    ax.set_ylim(-2.25, 2.80)
    ax.axis("off")

    radius = 1.98
    cx_left = -1.20
    cx_right = 1.20
    cy = -0.10

    
    ax.add_patch(Circle((cx_left, cy), radius, facecolor="#5B8DBE", edgecolor="none", alpha=0.38, zorder=1))
    ax.add_patch(Circle((cx_right, cy), radius, facecolor="#E69F52", edgecolor="none", alpha=0.40, zorder=2))
    ax.add_patch(Circle((cx_left, cy), radius, facecolor="none", edgecolor="#2B5C8F", linewidth=1.4, zorder=3))
    ax.add_patch(Circle((cx_right, cy), radius, facecolor="none", edgecolor="#B86B19", linewidth=1.4, zorder=4))

    
    ax.text(
        -1.55,
        2.32,
        f"{left_name}\n(n = {n_left_total})",
        ha="center",
        va="center",
        fontsize=9.5,
        fontweight="bold",
        color="#1F4368",
        linespacing=1.25,
        zorder=5,
    )
    ax.text(
        1.55,
        2.32,
        f"{right_name}\n(n = {n_right_total})",
        ha="center",
        va="center",
        fontsize=9.5,
        fontweight="bold",
        color="#8F4E0E",
        linespacing=1.25,
        zorder=5,
    )

    
    ax.text(
        -2.02,
        cy,
        f"{n_left_only}\n({p_left:.1f}%)",
        ha="center",
        va="center",
        fontsize=9.5,
        fontweight="bold",
        color="#1A2530",
        linespacing=1.25,
        zorder=6,
    )
    ax.text(
        0.0,
        cy,
        f"{n_both}\n({p_both:.1f}%)",
        ha="center",
        va="center",
        fontsize=10.0,
        fontweight="bold",
        color="#111827",
        linespacing=1.25,
        zorder=6,
    )
    ax.text(
        2.02,
        cy,
        f"{n_right_only}\n({p_right:.1f}%)",
        ha="center",
        va="center",
        fontsize=9.5,
        fontweight="bold",
        color="#1A2530",
        linespacing=1.25,
        zorder=6,
    )

    fig.savefig(out_dir / f"Fig11e_{direction}.png", dpi=300, facecolor="white")
    fig.savefig(out_dir / f"Fig11e_{direction}.pdf", facecolor="white")
    plt.close(fig)
    print(f"PLOT_OK Fig11e_{direction}", f"union={n_union}", f"pct_sum={p_left + p_both + p_right:.1f}%")
