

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

if len(sys.argv) != 2:
    raise SystemExit("用法: python r.40_subcellular_localization_plot.py NEW_OUTPUT_DIR")

out_dir = Path(sys.argv[1])
if out_dir.exists():
    raise SystemExit("输出目录已存在，拒绝覆盖")
out_dir.mkdir(parents=True)

root_dir = Path.cwd()
plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "ps.fonttype": 42})

d = pd.read_csv(root_dir / "40_subcellular_localization/02.prediction.csv")
assert len(d) == 2 and d["gene"].tolist() == ["COLEC12", "GPX3"]

fig, ax = plt.subplots(figsize=(5.71, 2.8))
y_pos = list(range(len(d)))
ax.barh(y_pos, d["probability"], color=["#3975a8", "#bb804a"], height=0.45)
for i, row in d.iterrows():
    ax.text(float(row["probability"]) + 0.015, i, f"{row['predicted_location']}  {float(row['probability']):.6f}", va="center", fontsize=9)

ax.set_yticks(y_pos, d["gene"])
ax.invert_yaxis()
ax.set_xlim(0, 1.7)
ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
ax.set_xlabel("Predicted localization probability")
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout()

for ext in ("pdf", "png"):
    fig.savefig(out_dir / f"Fig28_iLoc.{ext}", dpi=300)
plt.close(fig)

print("POINT40_PLOT_OK")
