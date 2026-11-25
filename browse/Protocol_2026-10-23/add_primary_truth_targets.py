"""Add fixed primary categorical targets to exact population sums. No data fits."""
from pathlib import Path
import json
B=Path(__file__).resolve().parent
cfg=json.loads((B/'analysis_specification.json').read_text())
byid={x['id']:x for x in cfg['scenario_design']}
rows=json.loads((B/'LCA_exact_design_truth.json').read_text())
for row in rows:
 d=byid[row['id']];k=d['K'];a=d['contrast_orientation'];cat=d['categories']-1
 v=row['delta_response_probabilities'];r=d['response_probabilities']
 row['target_S']=[row['delta_prevalence'][0],v[0][0][cat],a*(v[k-1][0][cat]-v[0][0][cat])]
 row['true_oriented_contrast']=a*(r[k-1][0][cat]-r[0][0][cat])
(B/'LCA_design_truth.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
print('Primary categorical targets assembled for',len(rows),'design configurations.')
