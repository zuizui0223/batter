"""Post-fit sensitivity using PR124 taxonomy prediction calibration; no outcomes in imputer."""
from pathlib import Path
import runpy
import numpy as np,pandas as pd
O=Path(__file__).resolve().parent
g=runpy.run_path(str(O/'run.py'))
d=g['d'];prune=g['prune'];fit=g['fit'];cv=g['cv'];P=g['P'];F=g['F']
V=pd.read_csv(P/'predicted_traits.csv');E=pd.read_csv(P/'imputation_calibration.csv')
V=V[V.key.isin(d.key)]
res={}
for v in V.itertuples():
    q=E[(E.trait==v.trait)&(E.family==v.family)].error.to_numpy()
    if len(q)<10:q=E[E.trait==v.trait].error.to_numpy()
    res[v.key,v.trait]=q-q.mean()
rng=np.random.default_rng(20261226)
cols=[c+'_env' for c in F];ys=['center','width','spread']
mods={'species_only':[],'mass':['mass_env'],'peak_mass':['peak_env','mass_env'],'joint':cols,'drop_peak':[c for c in cols if c!='peak_env']}
out=[];hold=[];cov=[]
for i in range(100):
    z=d.copy()
    for v in V.itertuples():
        m=z.key.eq(v.key)&z[v.trait].isna()
        z.loc[m,v.trait]=v.predicted_z+rng.choice(res[v.key,v.trait])
    for c in F:z[c+'_env']=z[c]*z.upper30_z
    for name,h in [('all',z[z.method=='capture']),('no_BDFFP',z[(z.method=='capture')&z.forest.ne('BDFFP')]),('effort',z[(z.method=='capture')&z.basis.isin(['db_effort','simultaneous_equal_design','published_effort'])])]:
        q=prune(h,cols,ys)
        if i==0:cov.append([name,len(q),q.forest.nunique(),q.key.nunique()])
        if q.forest.nunique()<3 or q.key.nunique()<5:continue
        for y in ys:
            b=fit(q,y,cols)
            if b is not None:
                for c,v in zip(cols,b[0]):out.append([i,name,y,c,v])
            for f,m,n,mse in cv(q,y,mods,cols,ys):hold.append([i,name,y,f,m,n,mse])
def quant(a,keys,val):
    return a.groupby(keys)[val].agg(n='count',median='median',q025=lambda x:x.quantile(.025),q975=lambda x:x.quantile(.975)).reset_index()
pd.DataFrame(cov,columns=['sample','rows','forests','species']).to_csv(O/'prediction_coverage.csv',index=False)
a=pd.DataFrame(out,columns=['draw','sample','outcome','term','beta']);a.to_csv(O/'prediction_draws.csv',index=False)
quant(a,['sample','outcome','term'],'beta').to_csv(O/'prediction_effects.csv',index=False)
b=pd.DataFrame(hold,columns=['draw','sample','outcome','forest','model','rows','mse'])
# Per draw matched model-fold means, then compare models on the exact same folds.
c=b.groupby(['draw','sample','outcome','model']).agg(folds=('forest','nunique'),mse=('mse','mean')).reset_index()
c.to_csv(O/'prediction_holdout_draws.csv',index=False)
quant(c,['sample','outcome','model'],'mse').to_csv(O/'prediction_holdout.csv',index=False)
