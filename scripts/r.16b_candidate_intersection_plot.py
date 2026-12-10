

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
    raise SystemExit("用法: python r.16b_candidate_intersection_plot.py PROJECT_ROOT OUTPUT_DIR")

project_root = Path(sys.argv[1])
out_dir = Path(sys.argv[2])
out_dir.mkdir(parents=True, exist_ok=True)

base_runs = project_root / "00_resources"
bulk = pd.read_csv(base_runs / "tcga_bulk" / "mapped_all_with_exclusion.csv", low_memory=False)
sc = pd.read_csv(base_runs / "sc_inputs" / "gse178341" / "compatible_strict.csv")
module = pd.read_csv(base_runs / "sc_inputs" / "hdwgcna" / "module_membership_with_kME.csv")
frozen_df = pd.read_csv(project_root / "16_candidate_intersection" / "03.candidate_genes.csv")
frozen_genes = set(frozen_df["symbol"].astype(str))

assert not bulk["symbol"].duplicated().any()
assert not sc["mapped_gene"].duplicated().any()

keep = (
    bulk["tcga_padj"].notna()
    & (bulk["tcga_padj"] < 0.05)
    & (bulk["tcga_log2FoldChange"].abs() > 1.0)
    & bulk["emt_paired_padj"].notna()
    & (bulk["emt_paired_padj"] < 0.05)
    & (bulk["emt_paired_log2FoldChange"].abs() > 1.0)
    & ((bulk["tcga_log2FoldChange"] * bulk["emt_paired_log2FoldChange"]) > 0.0)
)
set_bulk = set(bulk.loc[keep, "symbol"].astype(str))
set_sc = set(sc["mapped_gene"].astype(str))
set_mod = set(
    module.loc[
        module["module"].isin(["red", "pink"]) & module["own_kME"].notna() & (module["own_kME"] > 0.2),
        "gene_name",
    ].astype(str)
)


n_bulk = len(set_bulk)
n_sc = len(set_sc)
n_mod = len(set_mod)
inter_all = set_bulk & set_sc & set_mod

r_a = len(set_bulk - set_sc - set_mod)
r_b = len(set_sc - set_bulk - set_mod)
r_c = len(set_mod - set_bulk - set_sc)
r_ab = len((set_bulk & set_sc) - set_mod)
r_ac = len((set_bulk & set_mod) - set_sc)
r_bc = len((set_sc & set_mod) - set_bulk)
r_abc = len(inter_all)
n_union = r_a + r_b + r_c + r_ab + r_ac + r_bc + r_abc

assert n_bulk == 3233 and n_sc == 1186 and n_mod == 217
assert r_abc == 11 and inter_all == frozen_genes
assert n_union == len(set_bulk | set_sc | set_mod) == 4231
assert (r_a, r_b, r_c, r_ab, r_ac, r_bc, r_abc) == (2878, 813, 146, 323, 21, 39, 11)

p_a = round(100.0 * r_a / n_union, 1)
p_b = round(100.0 * r_b / n_union, 1)
p_c = round(100.0 * r_c / n_union, 1)
p_ab = round(100.0 * r_ab / n_union, 1)
p_ac = round(100.0 * r_ac / n_union, 1)
p_bc = round(100.0 * r_bc / n_union, 1)
p_abc = round(100.0 * r_abc / n_union, 1)
pct_sum = p_a + p_b + p_c + p_ab + p_ac + p_bc + p_abc
assert abs(pct_sum - 100.0) <= 0.11


fig, ax = plt.subplots(figsize=(5.71, 4.75))
fig.subplots_adjust(left=0.02, right=0.98, bottom=0.03, top=0.97)
ax.set_aspect("equal")
ax.set_xlim(-4.35, 4.35)
ax.set_ylim(-3.80, 3.45)
ax.axis("off")

radius = 2.05
c_a = (-1.02, 0.62)
c_b = (1.02, 0.62)
c_c = (0.00, -1.15)


ax.add_patch(Circle(c_a, radius, facecolor="#5B8DBE", edgecolor="none", alpha=0.36, zorder=1))
ax.add_patch(Circle(c_b, radius, facecolor="#E69F52", edgecolor="none", alpha=0.38, zorder=2))
ax.add_patch(Circle(c_c, radius, facecolor="#8E7CC3", edgecolor="none", alpha=0.36, zorder=3))

ax.add_patch(Circle(c_a, radius, facecolor="none", edgecolor="#2B5C8F", linewidth=1.4, zorder=4))
ax.add_patch(Circle(c_b, radius, facecolor="none", edgecolor="#B86B19", linewidth=1.4, zorder=5))
ax.add_patch(Circle(c_c, radius, facecolor="none", edgecolor="#5D4B94", linewidth=1.4, zorder=6))


ax.text(-2.15, 3.02, f"Bulk same direction\n(n = {n_bulk})", ha="center", va="center", fontsize=9.5, fontweight="bold", color="#1F4368", linespacing=1.22, zorder=7)
ax.text(2.15, 3.02, f"Single-cell DEGs\n(n = {n_sc})", ha="center", va="center", fontsize=9.5, fontweight="bold", color="#8F4E0E", linespacing=1.22, zorder=7)
ax.text(0.00, -3.52, f"Modules (n = {n_mod})", ha="center", va="center", fontsize=9.5, fontweight="bold", color="#433273", zorder=7)


region_specs = [
    (-1.82, 1.05, r_a, p_a, 9.0, "bold", "#1A2530"),
    (1.82, 1.05, r_b, p_b, 9.0, "bold", "#1A2530"),
    (0.00, -2.08, r_c, p_c, 9.0, "bold", "#1A2530"),
    (0.00, 1.48, r_ab, p_ab, 9.0, "bold", "#1A2530"),
    (-1.24, -0.70, r_ac, p_ac, 8.8, "bold", "#1A2530"),
    (1.24, -0.70, r_bc, p_bc, 8.8, "bold", "#1A2530"),
    (0.00, 0.03, r_abc, p_abc, 9.5, "bold", "#111827"),
]

for rx, ry, rcnt, rpct, fsize, fweight, fcol in region_specs:
    ax.text(
        rx,
        ry,
        f"{rcnt}\n({rpct:.1f}%)",
        ha="center",
        va="center",
        fontsize=fsize,
        fontweight=fweight,
        color=fcol,
        linespacing=1.18,
        zorder=8,
    )


fig.savefig(out_dir / "Fig11_candidate_intersection.png", dpi=300, facecolor="white")
fig.savefig(out_dir / "Fig11_candidate_intersection.pdf", facecolor="white")
plt.close(fig)
print("PLOT_OK Fig11_candidate_intersection", f"union={n_union}", f"center={r_abc}", f"pct_sum={pct_sum:.1f}%")
