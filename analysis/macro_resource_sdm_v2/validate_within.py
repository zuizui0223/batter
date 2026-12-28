from pathlib import Path
import pandas as pd,numpy as np
P=Path(__file__).parent
p=pd.read_csv(P/'within_parent_predictions.csv.gz')
c=pd.read_csv(P/'analysis_cells.csv').set_index('cell')
b=pd.read_csv(P/'bat_cell_records.csv')
seen=set(zip(b.accepted_key,b.cell))
assert all((r.bat,r.positive) in seen and (r.bat,r.background) not in seen for r in p.itertuples())
for col in ['positive','background']:
 assert (c.loc[p[col],'parent'].to_numpy()==p.parent.to_numpy()).all()
 assert (c.loc[p[col],'block'].to_numpy()==p.block.to_numpy()).all()
assert not p.duplicated(['panel','bat','positive','background','model']).any()
assert np.allclose(-np.log(p.p.clip(1e-9,1-1e-9)),p.loss,atol=1e-8)
assert p.groupby(['panel','bat','positive','background']).model.nunique().eq(p.groupby(['panel','bat','positive','background']).panel.first().map({'exact':6,'trait_inc':4,'trait_logcount':4})).all()
print('PASS',len(p),'within-parent held predictions; truth labels, parent IDs, block IDs and scores reconciled')
