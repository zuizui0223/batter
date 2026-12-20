"""Dyadic sensitivity: absolute upper-use gap vs diet composition distance.
Crossed species, phylogenetic species, pair identity, panel fixed effects.
Not the same estimand as a forest-level correlation-excess meta-analysis.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.linalg import null_space,block_diag
from scipy.stats import t
from review import d,names,K,reml
p=Path(__file__).resolve().parent
diet=['det_inv','det_vend','det_vect','det_vfish','det_vunk','det_scav','det_fruit','det_nect','det_seed','det_plantother']
def pair_model(label,b):
    b=b[b[diet].notna().all(axis=1)].copy()
    records=[]
    for panel,g in b.groupby('panel_id'):
        if len(g)<3:continue
        g=g.sort_values('tree');assert not g.tree.duplicated().any()
        i,j=np.triu_indices(len(g),1)
        x=g[diet].values/100
        den=(x[i]+x[j]).sum(1)
        dd=np.abs(x[i]-x[j]).sum(1)/np.maximum(den,1e-9)
        gap=np.abs(g.obs.values[i]-g.obs.values[j])/100
        for k in range(len(i)):
            if den[k]>0:records.append((panel,g.landscape_id.iloc[0],g.tree.iloc[i[k]],g.tree.iloc[j[k]],dd[k],gap[k]))
    h=pd.DataFrame(records,columns=['panel','forest','sp1','sp2','dietdist','gap'])
    x=h.dietdist.values; h['x']=(x-x.mean())/x.std(ddof=1)
    Z0=np.eye(len(names))[names.get_indexer(h.sp1)]+np.eye(len(names))[names.get_indexer(h.sp2)]
    pair=h.sp1+'|'+h.sp2
    Q=block_diag(*[null_space(np.ones((1,len(j)))).T for _,j in h.groupby('panel',sort=False)])
    Z=Q@Z0
    J=Q@pd.get_dummies(pair,dtype=float).values
    F=Q@(pd.get_dummies(h.forest,dtype=float).values*h.x.values[:,None])
    X=Q@h[['x']].values;y=Q@h.gap.values
    print(label,len(h),h.forest.nunique(),pair.nunique(),flush=True)
    be,se,vs,e=reml(X,y,[Z@K@Z.T,Z@Z.T,J@J.T,F@F.T])
    n=h.forest.nunique();crit=t.ppf(.975,n-1)
    return dict(subset=label,pairs=len(h),unique_pairs=pair.nunique(),species=len(set(h.sp1)|set(h.sp2)),forests=n,panels=h.panel.nunique(),beta=be[0],lo=be[0]-crit*se[0],hi=be[0]+crit*se[0],p=2*t.sf(abs(be[0]/se[0]),n-1),phylo_var=vs[0],species_var=vs[1],pair_var=vs[2],forest_slope_var=vs[3],residual=e)
rows=[]
for label,b in [('all',d),('capture',d[d.method=='capture']),('n10',d[d.count_total>=10])]:
    rows.append(pair_model(label,b))
    pd.DataFrame(rows).to_csv(p/'diet_gap_associations.csv',index=False)
    print(rows[-1],flush=True)
