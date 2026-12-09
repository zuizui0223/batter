import itertools,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
out=Path(__file__).resolve().parent
work=out.parents[1]/'work'
def checked(p,h):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    return p
z=np.load(checked(work/'v51b_pair_overlap/macro_fd_v51b_membership.npz','8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e'))
v=np.load(checked(work/'v51b_pair_overlap/macro_fd_v51b_availability.npz','885beff27e076a3be6725fc03229b244b5f5784d0be30c2ca2802ac79c7ea72f'))
table=pd.read_csv(checked(work/'v55b_global/macro_fd_v55b_predictions.csv','f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf')).query("design=='primary24' and cohort=='full'").copy()
trait=['log_AR','log_WL','log_PF','log_duration','log_band']
t=table.drop_duplicates('species').set_index('species')
assert len(t)==122 and len(table)==145 and table.groupby('species')[trait].nunique().max().max()==1
f=(t[trait]-t[trait].mean())/t[trait].std(ddof=0)
names=list(z['names']); rows=[]
for (reg,gen),g in table.groupby(['region','genus']):
    mask=v['region']==list(v['regions']).index(reg)
    for (_,a),(_,b) in itertools.combinations(g.iterrows(),2):
        ia=z['guard24'][names.index(a.species),mask]==1
        ib=z['guard24'][names.index(b.species),mask]==1
        assert ia.sum()==a.inside_cells and ib.sum()==b.inside_cells
        both=(ia&ib).sum()
        rows.append([reg,gen,a.species,b.species,both,both/(ia|ib).sum(),abs(a.log1p_RH98-b.log1p_RH98),abs(a.bottom_half_PAVD-b.bottom_half_PAVD)])
d=pd.DataFrame(rows,columns=['region','genus','a','b','shared','jaccard','height','profile'])
positions=t.index.get_indexer
x=f.to_numpy()
for k,sl in [('wing',slice(0,2)),('sound',slice(2,5))]:
    d[k]=np.sqrt(np.mean((x[positions(d.a),sl]-x[positions(d.b),sl])**2,axis=1))
d.to_csv(out/'pairs.csv',index=False)
print('support',len(d),d.shared.gt(0).sum())
summary=[]
for threshold in [1,10,100]:
    h=d[d.shared>=threshold].reset_index(drop=True)
    i,j=positions(h.a),positions(h.b)
    w=1/(h.groupby(['region','genus']).a.transform('size')*h.groupby('region').genus.transform('nunique'))
    w=np.sqrt(w.to_numpy()/w.sum())
    X=np.column_stack([pd.get_dummies(h.region,dtype=float),rankdata(h.jaccard)])*w[:,None]
    Q=np.linalg.qr(X)[0]
    def residual(vec):
        u=rankdata(vec)*w
        u-=Q@(Q.T@u)
        return u/np.linalg.norm(u)
    Y=np.stack([residual(h.height),residual(h.profile)])
    genera=[positions(g.index) for _,g in t[t.index.isin(set(h.a)|set(h.b))].groupby('genus')]
    def statistic(xx):
        dist=(xx[i]-xx[j])**2
        return np.array([Y@residual(dist[:,:2].mean(axis=1)),Y@residual(dist[:,2:].mean(axis=1))])
    obs=statistic(x)
    rng=np.random.default_rng(20261201)
    count=np.zeros_like(obs)
    for b in range(1999):
        perm=np.arange(len(t))
        for ids in genera:perm[ids]=rng.permutation(ids)
        count+=statistic(x[perm])>=obs-1e-12
    for a,domain in enumerate(['wing','sound']):
        for b,e in enumerate(['height','profile']):
            summary.append((threshold,len(h),len(set(h.a)|set(h.b)),h.genus.nunique(),h.region.nunique(),domain,e,obs[a,b],(1+count[a,b])/2000))
s=pd.DataFrame(summary,columns=['min_shared','pairs_region','species','genera','regions','domain','endpoint','partial_rank_r','p_positive'])
s.to_csv(out/'scores.csv',index=False)
print(s.round(3).to_string(index=False))
