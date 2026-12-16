from pathlib import Path
from itertools import combinations
from scipy.sparse import csr_matrix
import sys
import pandas as pd
import numpy as np
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'v27'))
from common import raw,clean,rate
cols=list(raw.filter(regex='^det_'))
food=raw[raw.diet_complete==1][['taxon_key']+cols].drop_duplicates().set_index('taxon_key')/100
rng=np.random.default_rng(35002)
def build(cut,omit):
    b=clean[(clean.count_total>=cut)&clean.taxon_key.isin(food.index)&(clean.landscape_id!=omit)].copy()
    b['y']=rate(b.upper_count,b.count_total,b.effort_ratio)
    rows=[];others={}
    for p,g in b.groupby('panel_id'):
        if len(g)<3:continue
        others[p]=dict(zip(g.taxon_key,g.count_total))
        for a,c in combinations(g.sort_values('taxon_key').itertuples(),2):
            rows.append((p,a.landscape_id,a.taxon_key,c.taxon_key,abs(a.y-c.y)))
    d=pd.DataFrame(rows,columns=['panel','forest','A','B','gap'])
    while True:
        n=len(d)
        d=d[d.groupby(['A','B']).forest.transform('nunique')>=2]
        d=d[d.groupby('panel').panel.transform('size')>=2]
        if len(d)==n:break
    d=d.reset_index(drop=True)
    d['pair']=d.groupby(['A','B']).ngroup()
    d['w']=1/(d.groupby('pair').forest.transform('nunique')*d.groupby(['pair','forest']).pair.transform('size'))
    taxa=sorted(set().union(*(set(others[p]) for p in d.panel.unique())))
    ids={name:i for i,name in enumerate(taxa)}
    triples={};row=[];col=[];counts=[]
    for i,r in d.iterrows():
        for key,n in others[r.panel].items():
            if key in (r.A,r.B):continue
            tri=tuple(sorted([ids[r.A],ids[r.B],ids[key]]))
            row.append(i);col.append(triples.setdefault(tri,len(triples)));counts.append(n)
    def W(x):
        a=csr_matrix((x,(row,col)))
        return a.multiply(1/np.asarray(a.sum(axis=1))).tocsr()
    weights={'count':W(counts),'equal':W(np.ones(len(row)))}
    return d,food.loc[taxa].values,np.array(list(triples)).T,weights
def fit(cut,omit='none',simulate=False):
    d,F,(a,b,c),weights=build(cut,omit)
    w=d.w.values
    ids=d.pair.values
    channels=['sum','fruit','inv','nect']
    z=pd.get_dummies(d.panel,dtype=float).values
    n=np.bincount(ids)
    mat=csr_matrix((w,(ids,np.arange(len(d)))))
    assert np.allclose(np.asarray(mat.sum(axis=1)),1)
    def center(x):return x-(mat@x)[ids]
    Z=center(z)*np.sqrt(w[:,None])
    pinv=np.linalg.pinv(Z)
    def within(x):
        z0=center(x)*np.sqrt(w[:,None])
        return z0-Z@(pinv@z0)
    y=within(d.gap.values[:,None]).ravel()
    def calc(x):
        r=within(x)
        den=(r*r).sum(axis=0)
        return np.divide(.1*(y@r),den,out=np.full_like(den,np.nan),where=den>1e-10)
    def overlap(A):
        return np.minimum(np.minimum(A[a],A[b]),A[c])
    t=overlap(F)
    values=np.column_stack([t.sum(axis=1),*[t[:,cols.index('det_'+k)] for k in channels[1:]]])
    tables=[]
    for name,M in weights.items():
        x=M@values
        for j,key in enumerate(channels):
            d[name+'_'+key]=x[:,j]
            tables.append(dict(cut=cut,omit=omit,weight=name,metric=key,forests=d.forest.nunique(),panels=d.panel.nunique(),pairs=d.pair.nunique(),rows=len(d),species=len(F),varying=(d.groupby('pair')[name+'_'+key].agg(lambda v:v.max()-v.min())>1e-9).sum(),slope=calc(x)[j]))
    if simulate:
        assert (n>=2).all()
        d.to_csv(out/f'community_{cut}.csv',index=False,float_format='%.10g')
        sims=[]
        for j in range(100):
            order=rng.permuted(np.tile(np.arange(len(F)),(50,1)),axis=1)
            A=F[order].transpose(1,0,2)
            sims.extend(calc(weights['count']@overlap(A).sum(axis=2)))
        s=np.array(sims)
        obs=tables[0]['slope']
        tables[0].update(lower=(1+(s<=obs+1e-10).sum())/(len(s)+1),lo=np.quantile(s,.025),hi=np.quantile(s,.975))
    return tables
rows=[]
for cut in [5,10]:
    rows+=fit(cut,simulate=True)
    for name in sorted(pd.read_csv(out/f'community_{cut}.csv').forest.unique()):
        rows.append(fit(cut,name)[0])
pd.DataFrame(rows).to_csv(out/'community.csv',index=False,float_format='%.9g')
