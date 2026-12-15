import numpy as np,pandas as pd
from pathlib import Path
from scipy.spatial.distance import cdist
from itertools import combinations,permutations
o=Path(__file__).resolve().parent
d=pd.read_csv(o/'rows.csv').query("scenario_id=='nominal_6_7'").reset_index(drop=True)
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
u=d.drop_duplicates('taxon_key').set_index('taxon_key')[cols]
idx=u.index.get_indexer(d.taxon_key)
def weights(t):return (1/t.groupby('panel_id').pair_id.transform('size')/t.groupby('forest').panel_id.transform('nunique')).to_numpy()
def proj(t,adj=True):
    w=np.sqrt(weights(t))
    z=pd.get_dummies(t[['panel_id','taxon_key','logn','novelty_6'] if adj else ['panel_id']],dtype=float).to_numpy()*w[:,None]
    return (np.eye(len(t))-z@np.linalg.pinv(z))*w[None,:]
def slope(x,y,P):
    a=P@x
    return (a@(P@y))/(a@a)
P=proj(d);y=d.err.values
def near(c,order):
    z=(u[c]/u[c].std()).values
    D=cdist(z,z)/np.sqrt(len(c))
    same=d.panel_id.values[:,None]==d.panel_id.values
    i,j=np.where(same & ~np.eye(len(d),dtype=bool))
    v=np.full((len(order),len(d)),np.inf)
    np.minimum.at(v,(np.arange(len(v))[:,None],i),D[order[:,idx[i]],order[:,idx[j]]])
    return v
rng=np.random.default_rng(20261216)
x=near(cols,np.arange(len(u))[None,:])[0]
assert np.allclose(x,d.near)
def stat(X,p):
    V=X@p.T;Y=p@y
    return V@Y/(np.linalg.norm(V,axis=1)*np.linalg.norm(Y))
X=np.vstack([x]+[near(cols,np.array([rng.permutation(len(u)) for _ in range(500)])) for i in range(20)])
res=[]
for name,p in [('panel',proj(d,False)),('adjusted',P)]:
    v=stat(X,p)
    res.append([name,v[0],*(np.quantile(v[1:],[.025,.975])),np.mean(abs(v)>=abs(v[0])-1e-12)])
print('shuffle',res)
pd.DataFrame(res,columns=['model','r','q025','q975','absolute_tail']).to_csv(o/'shuffle.csv',index=False)
def subset(sub):
    return slope(sub.near.values,sub.err.values,proj(sub))
print('base',subset(d))
r=[]
for key in ['forest','taxon_key']:
    for i,j in combinations(d[key].unique(),2):
        r.append([key,i,j,subset(d[~d[key].isin([i,j])])])
r=pd.DataFrame(r,columns=['key','a','b','beta']);print(r.groupby('key').beta.agg(['min','max',lambda x:sum(x>=0)]));print(r.nlargest(3,'beta'))
r.to_csv(o/'delete_two.csv',index=False)
comp=pd.read_csv(o/'compare.csv').pivot(index='pair_id',columns=['mode','model'],values='absolute_fraction_error').loc[d.pair_id]*100
vals=[]
for key in ['all']+cols:
    z=near([c for c in cols if c!=key],np.arange(len(u))[None,:])[0]
    for (m,l),v in comp.items():vals.append([key,m,l,slope(z,v.values,P)])
b=pd.DataFrame(vals,columns=['omit','mode','model','beta'])
print(b.query("omit=='all' or (model=='TD' and mode=='leave_landscape_and_panel_genera')"))
b.to_csv(o/'sensitivity.csv',index=False)
print('residual sd',np.sqrt(np.sum((P@x)**2)/weights(d).sum()))
for label,sub in [('n10',d[d.total_count>=10]),('panel4',d[d.groupby('panel_id').pair_id.transform('size')>=4])]:
    print(label,len(sub),subset(sub))
f=pd.read_csv(o/'forest_nominal_6_7.csv').dropna(subset=['canopy'])
a=f.canopy.rank().values-4.5; b=f.err.rank().values-4.5
print('canopy exact two-sided',np.mean(abs(np.array(list(permutations(a)))@b)>=abs(a@b)))
