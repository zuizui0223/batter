from pathlib import Path
import pandas as pd,numpy as np,json,gzip,hashlib
P=Path(__file__).parent
cells=pd.read_csv(P/'analysis_cells.csv')
q=pd.read_csv(P/'prey_cell_counts.csv.gz')
candidates=pd.read_csv(P/'prey_candidates.csv')
with gzip.open(P/'gbif_cell_receipts.jsonl.gz','rt') as f:receipts=[json.loads(line) for line in f]
assert len(receipts)==len(pd.read_csv(P/'cells.csv'))
rec={r['cell']:r for r in receipts if r['ok']}
assert len(rec)*len(candidates)==len(q)
assert set(q.cell)==set(rec)
for cell,g in q.groupby('cell'):
 r=rec[cell]
 assert int(g.records.sum())==r['total']
 assert {str(k):v for k,v in zip(g.taxonID,g.records) if v>0}==r['counts']
assert set(cells.cell)<=set(rec)
p=pd.read_csv(P/'held_predictions.csv.gz')
assert p.p.between(0,1).all()
assert not p.duplicated(['panel','bat','cell','model']).any()
assert p.groupby(['panel','bat','cell']).model.nunique().eq(4).all()
assert p.groupby(['panel','bat','cell']).y.nunique().eq(1).all()
assert p.groupby('cell').block.nunique().eq(1).all()
assert p.groupby(['panel','bat','model']).cell.nunique().ge(10).all()
assert np.allclose(p.logloss,-(p.y*np.log(p.p.clip(1e-9,1-1e-9))+(1-p.y)*np.log((1-p.p).clip(1e-9,1-1e-9))))
assert p.merge(cells[['cell','block']],on='cell',suffixes=('','_check')).eval('block == block_check').all()
print('PASS',len(cells),'cells',len(rec),'successful API receipts',len(q),'prey-cell count rows',len(p),'held-model predictions')
