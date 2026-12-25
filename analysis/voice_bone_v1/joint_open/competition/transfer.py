"""Forest-blocked prediction using observed dietary community (no held response fit)."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix, hstack
from scipy.sparse.linalg import lsqr
O=Path(__file__).resolve().parent
p=pd.concat([pd.read_csv(O/'pairs.csv.gz'),pd.read_csv(O/'identity_pairs.csv.gz').query('min_capture==5')],ignore_index=True)
rows=[]
for (sample),allh in p.groupby('sample'):
 if sample=='acoustic_broad':continue
 for m in [5,10]:
  # For 10, load must be recalculated from surviving taxa; only use precomputed correct 5-threshold data here.
  if m==10:continue
  g=allh[allh.minrecords>=m].copy()
  for f in sorted(g.forest.unique()):
   h=g[g.forest!=f];v=g[(g.forest==f)&g.pair.isin(h.pair)].copy()
   if len(v)<3:continue
   # Pair fixed effects and panel intercepts fitted using training forests only.
   pairs=pd.Index(sorted(h.pair.unique()));panels=pd.Index(sorted(h.panel.unique()))
   def dummy(s,levels):
    j=levels.get_indexer(s);ix=np.flatnonzero(j>=0)
    return csr_matrix((np.ones(len(ix)),(ix,j[ix])),shape=(len(s),len(levels)))
   def weights(h):
    n=h.groupby('panel').gap.transform('size')
    k=h[['forest','panel']].drop_duplicates().forest.value_counts()
    return (n*h.forest.map(k))**-.5
   def center(v,x):
    return x-pd.Series(x,index=v.index).groupby(v.panel).transform('mean').values
   W=weights(h).values
   A=hstack([dummy(h.pair,pairs),dummy(h.panel,panels)]).tocsr()
   B=hstack([dummy(v.pair,pairs),dummy(v.panel,panels)]).tocsr()
   y=center(v,v.gap.values)
   for x in ['baseline','load','meanload']:
    if x=='baseline':X,V=A,B
    else:X,V=hstack([A,csr_matrix(h[[x]].values)]).tocsr(),hstack([B,csr_matrix(v[[x]].values)]).tocsr()
    b=lsqr(X.multiply(W[:,None]),h.gap.values*W,atol=1e-10,btol=1e-10,iter_lim=10000)[0]
    pred=center(v,V@b);e=(y-pred)**2
    rows.append([sample,m,f,x,len(v),v.panel.nunique(),float(pd.Series(e,index=v.index).groupby(v.panel).mean().mean()),b[-1] if x!='baseline' else np.nan])
pd.DataFrame(rows,columns=['sample','minrecords','held_forest','model','rows','panels','mse','beta']).to_csv(O/'transfer.csv',index=False)
