import sys
from pathlib import Path
base = Path(__file__).resolve().parent / '44_ADMET'
out = Path(sys.argv[1]) if len(sys.argv)>1 else base
out.mkdir(parents=True, exist_ok=True)
from pathlib import Path
import pandas as pd

root = base
lip = pd.read_csv(root / 'tables/lipinski_properties.csv')
tox = pd.read_csv(root / 'tables/admetlab3_toxicity.csv')
assert lip.molecule.is_unique and tox.molecule.is_unique
df = lip.merge(tox, on=['molecule', 'chembl_id', 'gene'], validate='one_to_one')
assert len(df) == len(lip) == len(tox) == 5
prob_cols = [c for c in tox.columns if c.endswith('_prob')]
for col in prob_cols:
    values = df[col]
    if ((values.dropna() < 0) | (values.dropna() > 1)).any():
        raise ValueError(col)
    grades = pd.cut(values, bins=[0, .1, .3, .5, .7, .9, float('inf')], right=False,
                    labels=['---', '--', '-', '+', '++', '+++'])
    df[col.removesuffix('_prob') + '_symbol'] = grades.astype(object).fillna('NA')
df['Lipinski_individual_criteria_pass'] = (df.MW_used.le(500) & df.HBA_used.le(10) & df.HBD_used.le(5) & df.LogP_used.le(5) & df.Lipinski_violations_used.le(1))
df['Lipinski_violations_le_1'] = df.Lipinski_violations_used.le(1)
endpoints = ['hERG_blockers_prob', 'human_hepatotoxicity_HHT_prob', 'eye_corrosion_EC_prob', 'respiratory_toxicity_prob', 'rat_oral_acute_toxicity_ROA_prob']
df['five_available_toxicity_endpoints_negative'] = df[endpoints].lt(.3).all(axis=1)
df['oral_LD50_available'] = False
df['overall_plan_minimum_assessment'] = '待定：LD50 原表无数值，原方案端点及最低标准仍需独立核对'
df.to_csv(out / '01.Table1_ADMET_summary.csv', index=False)
print(df[['molecule','Lipinski_violations_used','Lipinski_individual_criteria_pass','five_available_toxicity_endpoints_negative','overall_plan_minimum_assessment']].to_string(index=False))
