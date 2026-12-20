"""Matched cohort trait comparison; exploratory and same archive."""
from review import d,names,K,C,reml
import numpy as np,pandas as pd
from scipy.linalg import null_space, block_diag
from scipy.stats import t
from pathlib import Path
p=Path(__file__).resolve().parent
def fit_cohort(label,cols,method=None):
    b=d.copy()
    if method:b=b[b.method==method]
    b=b[np.logical_and.reduce([b[c].gt(0) for c in cols])].copy()
    b=b.groupby('panel_id').filter(lambda x:len(x)>=3 and x.obs.nunique()>1).sort_values(['panel_id','tree']).copy()
    if b.landscape_id.nunique()<3:return []
    assert not b.duplicated(['panel_id','tree']).any()
    b['y']=(b.groupby('panel_id').obs.rank()-1)/(b.groupby('panel_id').obs.transform('size')-1)-.5
    for c in cols:
        v=np.log(b.drop_duplicates('tree')[c])
        b[c+'_z']=(np.log(b[c])-v.mean())/v.std()
    Q=block_diag(*[null_space(np.ones((1,len(h)))).T for _,h in b.groupby('panel_id',sort=False)])
    Z=Q@np.eye(len(names))[names.get_indexer(b.tree)]
    Fs=pd.get_dummies(b.landscape_id,dtype=float).values
    out=[]
    for sub in [[c] for c in cols]+[cols]:
        X=Q@b[[c+'_z' for c in sub]].values
        F=np.column_stack([Q@(Fs*b[c+'_z'].values[:,None]) for c in sub])
        # One common variance for random trait-specific slopes, independent conditional on forest.
        Ds=[Z@K@Z.T,Z@Z.T,F@F.T]
        be,se,vs,e=reml(X,Q@b.y.values,Ds)
        n=b.landscape_id.nunique();crit=t.ppf(.975,n-1)
        for c,bi,si in zip(sub,be,se):
            out.append(dict(cohort=label,model='+'.join(sub),trait=c,rows=len(b),species=b.tree.nunique(),forests=n,panels=b.panel_id.nunique(),beta=bi,lo=bi-crit*si,hi=bi+crit*si,p=2*t.sf(abs(bi/si),n-1),phylo_var=vs[0],species_var=vs[1],forest_slope_var=vs[2],residual=e))
    corr=b.drop_duplicates('tree')[[c+'_z' for c in cols]].corr()
    corr.to_csv(p/(label+'_trait_correlation.csv'))
    return out
rows=[]
for label,cols,method in [('all_four',['ratio','ar','band','mass'],None),('capture_four',['ratio','ar','band','mass'],'capture'),('all_three',['ratio','ar','mass'],None),('capture_three',['ratio','ar','mass'],'capture'),('all_shape',['ratio','ar'],None)]:
    rows.extend(fit_cohort(label,cols,method))
res=pd.DataFrame(rows);res.to_csv(p/'matched_trait_associations.csv',index=False)
print(res[['cohort','model','trait','rows','species','forests','beta','lo','hi','p']].round(3).to_string(index=False))
