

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
from matplotlib.patches import Rectangle

if len(sys.argv) != 2:
    raise SystemExit("用法: python r.42b_protein_mutation_domain_plot.py NEW_OUTPUT_DIR")

out_dir = Path(sys.argv[1])
if out_dir.exists():
    raise SystemExit("输出目录已存在，拒绝覆盖")
out_dir.mkdir(parents=True)

root_dir = Path.cwd()
src = root_dir / "42_protein_mutation_domain"
plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42})

for gene, length, prefix in [("COLEC12", 742, "03"), ("GPX3", 226, "04")]:
    d = pd.read_csv(src / f"{prefix}.{gene}_mutation_mapping.csv")
    d = d[d["mapping_status"].eq("verified_at_position")]
    counts = d["position_text"].value_counts().sort_index()
    dom_file = "05.COLEC12_domains.csv" if gene == "COLEC12" else "06.GPX3_domains.csv"
    dom = pd.read_csv(src / dom_file)
    dom_src = "UniProt" if gene == "COLEC12" else "InterPro Pfam"
    dom = dom[dom["source"].eq(dom_src)]

    fig, ax = plt.subplots(figsize=(5.71, 3.5))
    ax.axhline(0, color="#777", lw=0.7)
    for x_pos, n_ev in counts.items():
        ax.plot([x_pos, x_pos], [0, n_ev], color="#2675a6", lw=1)
        ax.scatter(x_pos, n_ev, s=22, color="#2675a6", zorder=3)
    for i, row in enumerate(dom.itertuples()):
        ax.add_patch(Rectangle((row.start, -0.38), row.end - row.start, 0.27, facecolor="#aec8dc", edgecolor="#426b8a", lw=0.5))
        ax.text((row.start + row.end) / 2, -0.25, str(i + 1), ha="center", va="center", fontsize=8)
    labels = [f"{i + 1}. {row.name} ({row.start}–{row.end})" for i, row in enumerate(dom.itertuples())]
    ax.text(0.01, 0.98, "\n".join(labels), transform=ax.transAxes, va="top", fontsize=8)
    y_max = int(counts.max()) if len(counts) else 1
    ax.set(
        xlim=(0, length),
        ylim=(-0.55, max(y_max, 1) + 2),
        xlabel="Canonical protein position (amino acids)",
        ylabel="Events at position",
        title=gene,
    )
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_dir / f"{gene}_protein_mutations.{ext}", dpi=300)
    plt.close(fig)

print("POINT42B_PLOT_OK")
