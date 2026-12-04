from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
out=Path(__file__).resolve().parent
work=out.parents[1]/'work'
def read(p,h):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return pd.read_csv(p,low_memory=False)
def key(s):return s.str.strip().str.lower().str.replace(r'\s+','_',regex=True)
x=read(work/'combine_reported_v4.csv','14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92')
x=x[x.order.str.lower()=='chiroptera'].copy()
x['id']=key(x.phylacine_binomial)
x=x[~x.id.duplicated(keep=False)&x.id.notna()]
w=read(next((work/'optimal_wing').rglob('primary_LSA_physical.csv')),'99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b')
w['id']=key(w['scientificName.iucn'])
d=w.merge(x[['id','foraging_stratum','family','dphy_invertebrate']],on='id',validate='one_to_one')
d=d[d.foraging_stratum.isin(['A','Ar','S','G'])].dropna(subset=['family']).copy()
d['genus']=d.id.str.split('_').str[0]; d['aerial']=d.foraging_stratum.eq('A').astype(int)
def estimate(g,level,endpoint):
    X=np.column_stack([np.ones(len(g)),g.aerial,np.log(g.mass_g_physical)])
    if level!='all': X=np.column_stack([X,pd.get_dummies(g[level],drop_first=True,dtype=float)])
    if np.linalg.matrix_rank(X)<X.shape[1]:return np.nan
    return 100*np.expm1(np.linalg.lstsq(X,np.log(g[endpoint]),rcond=None)[0][1])
results=[]
for roster,h in [('strict',d[d.dphy_invertebrate==100]),('all_diets',d)]:
 for level in ['all','family','genus']:
    g=h if level=='all' else h[h.groupby(level).aerial.transform('nunique')==2]
    for endpoint in ['AR','WL_N_m2']:
        groups=g.family if level=='all' else g[level]
        drops=[estimate(g[groups!=k],level,endpoint) for k in groups.unique() if (groups!=k).sum()>2]
        results.append([roster,level,endpoint,len(g),g.aerial.sum(),groups.nunique(),estimate(g,level,endpoint),min(drops,default=np.nan),max(drops,default=np.nan)])
s=pd.DataFrame(results,columns=['diet','level','trait','species','aerial','groups','percent','delete_min','delete_max'])
s.to_csv(out/'estimates.csv',index=False)
d.to_csv(out/'species.csv',index=False)
print(s.round(2).to_string(index=False))
print(d.query('dphy_invertebrate==100').groupby(['family','foraging_stratum']).size().unstack(fill_value=0))
