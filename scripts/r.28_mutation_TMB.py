from pathlib import Path
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
root = Path(__file__).resolve().parent
out = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("OUTPUT_DIR", str(root / "28_mutation_TMB")))
out.mkdir(parents=True, exist_ok=True)
s = pd.read_csv(root / "21_risk_model_TCGA/Bulk/01.TCGA_rsf_patient_scores.csv",usecols=["patient_id","sample_id","risk_group","rsf_score"])
assert len(s)==587 and s.patient_id.is_unique and s.risk_group.value_counts().to_dict()=={"Low":400,"High":187}
counts = pd.read_csv(root / "28_mutation_TMB/06.patient_mutation_counts.csv").drop(columns="risk_group").merge(s,on=["patient_id","sample_id"],validate="one_to_one")
tmb = pd.read_csv(root / "28_mutation_TMB/10.patient_tmb.csv").drop(columns="risk_group").merge(s,on=["patient_id","sample_id"],validate="one_to_one")
assert counts.patient_id.is_unique and tmb.patient_id.is_unique
counts.to_csv(out/"06.patient_mutation_counts.csv",index=False)
tmb.to_csv(out/"10.patient_tmb.csv",index=False)
for data, field, output, flow in [(counts,"qualifying_mutations","07.mutation_count_test.csv","08.cohort_flow.csv"),(tmb,"tmb_nonsynonymous_per_Mb","11.tmb_comparison.csv","12.cohort_flow.csv")]:
    h = data.loc[data.risk_group=="High",field].dropna()
    l = data.loc[data.risk_group=="Low",field].dropna()
    p = mannwhitneyu(h,l,alternative="two-sided",method="asymptotic").pvalue
    pd.DataFrame([{"high_n":len(h),"low_n":len(l),"high_median":h.median(),"low_median":l.median(),"p":p}]).to_csv(out/output,index=False)
    pd.DataFrame([{"risk_patients":len(s),"matched_patients":len(data),"unmatched_patients":len(s)-len(data),"high_n":len(h),"low_n":len(l)}]).to_csv(out/flow,index=False)
plt.rcParams.update({"font.size":9,"pdf.fonttype":42})
for data, field, name, ylabel in [(counts,"qualifying_mutations","Fig21a_GDC_counts","Qualifying mutations"),(tmb,"tmb_nonsynonymous_per_Mb","Fig21a_cBioPortal_TMB","TMB per Mb")]:
    vals = [data.loc[data.risk_group==g,field].dropna().to_numpy() for g in ["Low","High"]]
    fig,ax=plt.subplots(figsize=(5,5))
    b=ax.boxplot(vals,patch_artist=True,showfliers=False,widths=.5)
    for box,color in zip(b["boxes"],["#376da5","#b86b25"]): box.set(facecolor=color,edgecolor="black")
    ax.set_xticks([1,2],["Low","High"]); ax.set_ylabel(ylabel); ax.spines[["top","right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(out/(name+".png"),dpi=600); fig.savefig(out/(name+".pdf")); plt.close(fig)
m = pd.read_csv(root / "00_resources/bulk_inputs/qualifying_mutations.csv")
m = m.drop(columns="risk_group").merge(counts[["patient_id","risk_group"]],on="patient_id",validate="many_to_one")
classes = sorted(m.Variant_Classification.dropna().unique())
colors = ["#3b6fb6","#e29443","#8059a3","#8b6b43","#507a91","#a45064","#747474","#c09c51","#425b87","#9a6f9e","#708d68","#a67955"]
for group in ["High","Low"]:
    part=m.loc[m.risk_group==group].copy()
    freq=part.groupby("Hugo_Symbol").patient_id.nunique().sort_values(ascending=False,kind="stable").head(20)
    genes=freq.index.tolist()
    sub=part.loc[part.Hugo_Symbol.isin(genes)]
    tab=pd.crosstab(sub.Hugo_Symbol,sub.Variant_Classification).reindex(genes,fill_value=0)
    tab["total"]=tab.sum(axis=1); tab["MutatedSamples"]=freq; tab["AlteredSamples"]=freq
    tab.to_csv(out/("04.top20_high.csv" if group=="High" else "05.top20_low.csv"),index_label="Hugo_Symbol")
    patients=counts.loc[counts.risk_group==group,"patient_id"].tolist()
    sub=sub.sort_values(["patient_id","Hugo_Symbol","Variant_Classification"]).drop_duplicates(["patient_id","Hugo_Symbol"])
    matrix=np.zeros((len(genes),len(patients)),dtype=int)
    gene_i={v:i for i,v in enumerate(genes)}; pat_i={v:i for i,v in enumerate(patients)}; class_i={v:i+1 for i,v in enumerate(classes)}
    for gene,patient,variant in sub[["Hugo_Symbol","patient_id","Variant_Classification"]].itertuples(index=False,name=None): matrix[gene_i[gene],pat_i[patient]]=class_i[variant]
    fig,ax=plt.subplots(figsize=(10,6))
    ax.pcolormesh(np.arange(len(patients)+1),np.arange(len(genes)+1),matrix,cmap=ListedColormap(["#eeeeee"]+colors[:len(classes)]),vmin=-0.5,vmax=len(classes)+0.5,shading="flat",rasterized=False)
    ax.invert_yaxis()
    ax.set_yticks(np.arange(len(genes))+0.5,[f"{g} ({freq[g]}/{len(patients)})" for g in genes]); ax.set_xticks([]); ax.set_xlabel("Patients")
    ax.legend(handles=[Patch(color=colors[i],label=v) for i,v in enumerate(classes)],bbox_to_anchor=(1.01,1),loc="upper left",fontsize=7,frameon=False)
    fig.tight_layout(); name="Fig21a_oncoplot_"+group.lower(); fig.savefig(out/(name+".png"),dpi=600); fig.savefig(out/(name+".pdf")); plt.close(fig)
