"""Post-hoc bridge to v21: same pair, quantity and stratum of a third species.
Direct response for gap, separate response for each member. No pooled pair SEs.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import pandas as pd
from itertools import combinations
from scipy.spatial.distance import cdist
from common import clean,archive,out,rate
cols=['log_FL','log_LD3_FL','log_LD5_FL','log_AR','log_PF']
t=archive.query('joint_JDF==1 and digit_unflagged==1')[['taxon_key']+cols].drop_duplicates().set_index('taxon_key').sort_index()
assert len(t)==29
D=cdist(t/t.std(),t/t.std())
size=t.log_FL.to_numpy()
def ind(x):return pd.get_dummies(x,dtype=float).to_numpy()
def data(cut,drop=None):
    b=clean.query('count_total>=@cut and joint_JDF==1 and digit_unflagged==1').copy()
    b=b[b.landscape_id!=drop]
    b['id']=t.index.get_indexer(b.taxon_key)
    b['y']=rate(b.upper_count,b.count_total,b.effort_ratio)
    rows=[];W=[];M=[]
    for panel,g in b.groupby('panel_id'):
        if len(g)<3:continue
        for u,v in combinations(g.sort_values('id').itertuples(),2):
            # Other species only, no focal captures in weights or layer position.
            rest=g[~g.id.isin([u.id,v.id])]
            w=np.zeros(len(t));m=np.zeros(len(t))
            w[rest.id]=rest.count_total/rest.count_total.sum()
            m[rest.id]=w[rest.id]*(rest.y*.02-1)
            W.append(w);M.append(m)
            rows.append([u.id,v.id,u.id*len(t)+v.id,u.landscape_id,panel,u.y,v.y])
    d=pd.DataFrame(rows,columns='i j pair forest panel yi yj'.split())
    while True:
        n=len(d)
        d=d[d.groupby('pair').forest.transform('nunique')>=2]
        d=d[d.groupby('panel').pair.transform('size')>=2]
        if n==len(d):break
    if d.empty:return
    W=np.array(W)[d.index];M=np.array(M)[d.index]
    i=d.i.to_numpy();j=d.j.to_numpy()
    assert np.allclose(W.sum(1),1) and not W[np.arange(len(i)),i].any() and not W[np.arange(len(i)),j].any()
    w=1/(d.groupby('pair').forest.transform('nunique')*d.groupby(['pair','forest']).i.transform('size')).to_numpy()
    z=np.column_stack([ind(d.pair),ind(d.panel)])
    sw=np.sqrt(w);zx=z*sw[:,None]
    Q=(np.eye(len(d))-zx@np.linalg.pinv(zx))*sw
    yi=d.yi.to_numpy();yj=d.yj.to_numpy();gap=abs(yi-yj)
    rr=np.arange(len(i))
    def calc(o,show=False):
        x,y=o[i],o[j]
        # Label j is a neighbor iff the assigned trait o[j] ranks among the
        # three closest by max distance, excluding both focal trait labels.
        dist=np.maximum(D[x],D[y])
        dist[rr,x]=np.inf;dist[rr,y]=np.inf
        nearest=dist.argsort(axis=1,kind='stable')[:,:3]
        ids=np.argsort(o)[nearest]
        A=W[rr[:,None],ids].sum(1);S=M[rr[:,None],ids].sum(1)
        small=np.where(size[x]<size[y],yi,yj)
        large=np.where(size[x]<size[y],yj,yi)
        # Equal-size cases carry no directional contrast.
        tie=size[x]==size[y]
        small[tie]=large[tie]=(yi[tie]+yj[tie])/2
        a=Q@A;s=Q@S
        if a@a<1e-10:return [np.nan]*4
        b=.1*(a@(Q@gap))/(a@a)
        s-=a*((a@s)/(a@a))
        if s@s<1e-10:return [b,np.nan,np.nan,np.nan]
        l=.1*(s@(Q@small))/(s@s);h=.1*(s@(Q@large))/(s@s)
        if show:
            target=np.linalg.lstsq(np.column_stack([zx,sw*A]),sw*gap,rcond=None)[0][-1]*.1
            check=np.linalg.lstsq(np.column_stack([zx,sw*A,sw*S]),sw[:,None]*np.column_stack([small,large]),rcond=None)[0][-1]*.1
            assert np.allclose([b,l,h],[target,*check])
            audit.update(nonzero=int((A>0).sum()),varied_pairs=int((d.assign(share=A).groupby('pair').share.nunique()>1).sum()),ties=sum(tie))
        return [b,l,h,l-h]
    audit=dict(cut=cut,omitted=drop,rows=len(d),pairs=d.pair.nunique(),taxa=len(set(i)|set(j)),forests=d.forest.nunique(),panels=d.panel.nunique())
    obs=calc(np.arange(len(t)),True)
    hdr=['gap_per_share','small_per_signed','large_per_signed','small_minus_large']
    fits.append({**audit,**dict(zip(hdr,obs))})
    if drop is not None:return
    rng=np.random.default_rng(20261216)
    trials=np.array([calc(rng.permutation(len(t))) for _ in range(4999)])
    for s,term in enumerate(hdr):
        trial=trials[:,s]
        trial=trial[np.isfinite(trial)]
        if not len(trial):continue
        frac=(1+((trial>=obs[s]-1e-10) if s==0 else (trial<=obs[s]+1e-10)).sum())/(len(trial)+1)
        nulls.append(dict(**audit,term=term,observed=obs[s],valid=len(trial),ref_mean=trial.mean(),lo=np.quantile(trial,.025),hi=np.quantile(trial,.975),
                           tail='upper' if s==0 else 'lower',fraction=frac))
fits=[];nulls=[]
for cut in [5,10]:
    data(cut)
    for f in sorted(clean.landscape_id.unique()):data(cut,f)
pd.DataFrame(fits).to_csv(out/'third_fits.csv',index=False)
df=pd.DataFrame(nulls)
df.to_csv(out/'third_null.csv',index=False)
print(df.round(4).to_string(index=False))
