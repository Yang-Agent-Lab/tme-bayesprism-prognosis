from pathlib import Path
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
root = Path(__file__).resolve().parent
out = Path(sys.argv[1] if len(sys.argv) > 1 and sys.argv[1] else (os.environ.get("OUTPUT_DIR") or Path(__file__).resolve().parent / "27_cancer_immunity_cycle"))
s = pd.read_csv(root / "21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv", usecols=["patient_id", "sample_id", "risk_group", "rsf_score"])
d = pd.read_csv(root / "27_cancer_immunity_cycle/tables/patient_tip_scores.csv").drop(columns="group")
assert len(s) == 587 and s.patient_id.is_unique and s.risk_group.value_counts().to_dict() == {"Low":400,"High":187}
d = d.merge(s, on=["patient_id", "sample_id"], how="inner", validate="many_to_one")
assert len(d) == 587 * 23 and not d.duplicated(["patient_id", "step"]).any()
d.to_csv(out / "tables/patient_tip_scores.csv", index=False)
rows = []
for step, part in d.groupby("step", sort=False):
    high = part.loc[part.risk_group == "High", "score"].dropna()
    low = part.loc[part.risk_group == "Low", "score"].dropna()
    p = mannwhitneyu(high, low, alternative="two-sided", method="asymptotic").pvalue
    rows.append([step,len(high),len(low),high.median(),low.median(),p])
tests = pd.DataFrame(rows, columns=["step","high_n","low_n","high_median","low_median","p"])
tests["padj"] = multipletests(tests.p, method="fdr_bh")[1]
tests["significant"] = tests.padj < 0.05
tests.to_csv(out / "tables/step_wilcoxon_BH.csv", index=False)
plt.rcParams.update({"font.size":8,"pdf.fonttype":42})
fig, ax = plt.subplots(figsize=(6,7))
steps = tests.step.tolist()[::-1]
positions = np.arange(len(steps))
handles = []
for group, offset, color in [("Low",-0.18,"#376da5"),("High",0.18,"#b86b25")]:
    values = [d.loc[(d.step == step) & (d.risk_group == group),"score"].to_numpy() for step in steps]
    b = ax.boxplot(values, positions=positions+offset, widths=0.3, vert=False, patch_artist=True, showfliers=False)
    for box in b["boxes"]:
        box.set(facecolor=color, edgecolor="black", linewidth=0.5)
    handles.append(b["boxes"][0])
ax.set_yticks(positions, steps)
ax.set_xlabel("TIP normalized immune activity score")
ax.legend(handles,["Low","High"],title="Risk group",frameon=False)
ax.spines[["top","right"]].set_visible(False)
for i, step in enumerate(steps):
    p = tests.set_index("step").loc[step,"padj"]
    stars = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""
    ax.text(1.01,i,stars,transform=ax.get_yaxis_transform(),va="center",clip_on=False)
fig.tight_layout(rect=(0,0,0.97,1))
fig.savefig(out / "Fig20_TIP_cycle.png", dpi=600)
fig.savefig(out / "Fig20_TIP_cycle.pdf")
plt.close(fig)
