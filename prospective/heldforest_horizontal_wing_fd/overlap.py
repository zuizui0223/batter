"""Additional paired, held-forest two-bin overlap and H support diagnostics.
Pair overlap = sum_z min(q_i(z),q_j(z)) = 1-|q_i-q_j|.
Conditional on recorded roster; not spatial/geographic coexistence.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
out=Path(sys.argv[1])
p=pd.read_csv(out/'predictions.csv')
rows=[]
for (s,f,panel),g in p.groupby(['scenario','forest','panel']):
    k=5 if s=='five_species' else 3
    if len(g)<k or min(g.U.sum(),g.L.sum())<=0: continue
    i,j=np.triu_indices(len(g),1)
    obs=1-np.abs(g.observed_q.to_numpy()[i]-g.observed_q.to_numpy()[j])
    for model in ['common','wing_q','history','blend','oracle_q']:
        q=g['observed_q' if model=='oracle_q' else model].to_numpy()
        pred=1-np.abs(q[i]-q[j])
        rows.append(dict(scenario=s,forest=f,panel=panel,model=model,n_pairs=len(i),observed_mean=obs.mean(),predicted_mean=pred.mean(),mean_error=abs(pred.mean()-obs.mean()),pair_mae=np.abs(pred-obs).mean()))
a=pd.DataFrame(rows)
assert a.query("model=='oracle_q'")[['mean_error','pair_mae']].to_numpy().max()<1e-12
a.to_csv(out/'overlap_panel.csv',index=False)
b=a.groupby(['scenario','forest','model'])[['mean_error','pair_mae']].mean().reset_index()
b.to_csv(out/'overlap_forest.csv',index=False)
c=b.groupby(['scenario','model'])[['mean_error','pair_mae']].mean().reset_index()
c.to_csv(out/'overlap_summary.csv',index=False)
print(c.round(5).to_string(index=False))
