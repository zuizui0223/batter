"""python3 pilot.py : exploratory. Measured finger ratio placed on the archived species lists of 619 Neotropical cells. Does the span of the trait grow with richness, or are species packed closer?"""
import numpy as np,pandas as pd
from scipy.stats import spearmanr
rng=np.random.default_rng(1); C=pd.read_csv('neotropical_cells.csv.gz',usecols=['cell','lat','lon','canopy','roster']); T=pd.read_csv('../../legacy/bandwidth_v1/inputs/species_traits.csv'); D=pd.read_csv('../meta_v1/inputs/surveys.csv')
b=D.dropna(subset=['bone']).drop_duplicates('taxon_key').set_index('taxon_key').bone; fam=D.dropna(subset=['family']).drop_duplicates('taxon_key').set_index('taxon_key').family
al={'mimon_crenulatum':'gardnerycteris_crenulatum','tonatia_saurophila':'tonatia_maresi'}; S=sorted({s for r in C.roster for s in r.split(';')}); f=T.set_index('current_key').family.str.title()
key=lambda s:s if s in b.index else al.get(s,s); P=[s for s in S if (fam.get(key(s)) or f.get(key(s)) or f.get(s))=='Phyllostomidae']; H=[s for s in P if key(s) in b.index]; print('species in lists',len(S),'phyllostomids',len(P),'with bone',len(H),'missing',[s for s in P if s not in H])
v=np.array([b[key(s)] for s in H]); M=np.array([[s in set(r.split(';')) for s in H] for r in C.roster]); allP=np.array([sum(s in set(r.split(';')) for s in P) for r in C.roster]); n=M.sum(1); print('cells',len(C),'bone species per cell',n.min(),np.median(n),n.max(),'share of phyllostomids covered',(n/allP).mean().round(2))
def m(x): x=np.sort(x); g=np.diff(x); return x[-1]-x[0],x.std(ddof=1),g.mean(),g.std()/g.mean()
ok=n>=6; O=np.array([m(v[M[i]]) for i in np.where(ok)[0]]); nm=['span','sd','mean gap','gap unevenness']; n=n[ok]; M=M[ok]; C=C[ok]
print('raw correlation with richness',{k:round(spearmanr(n,O[:,j])[0],2) for j,k in enumerate(nm)})
# null 1: trait values shuffled among species, lists kept. This keeps ranges, nestedness and spatial pattern intact.
N=np.array([[m(v[rng.permutation(len(v))][M[0]])]*0 or 0 for _ in range(1)])
R=[]
for _ in range(1999):
    p=v[rng.permutation(len(v))]; Z=np.array([m(p[a]) for a in U]) if 'U' in globals() else None
    if Z is None: U,inv=np.unique(M,axis=0,return_inverse=True); inv=inv.ravel(); Z=np.array([m(p[a]) for a in U])
    Z=Z[inv]; R.append(np.r_[Z.mean(0),[spearmanr(n,Z[:,j])[0] for j in range(4)]])
R=np.array(R); ob=np.r_[O.mean(0),[spearmanr(n,O[:,j])[0] for j in range(4)]]
for j,k in enumerate(nm+['richness vs '+k for k in nm]): print(f'{k:30s} observed {ob[j]:+.3f}  null {R[:,j].mean():+.3f} [{np.quantile(R[:,j],.025):+.3f},{np.quantile(R[:,j],.975):+.3f}]  P {2*min((1+(R[:,j]>=ob[j]).sum())/2000,(1+(R[:,j]<=ob[j]).sum())/2000):.3f}')
q=pd.qcut(n,3,duplicates='drop'); print(pd.DataFrame(O,columns=nm).groupby(np.asarray(q.astype(str))).mean().round(3)); print('unique lists',len(U))
low,high=(v[M].mean() if False else None),None
mu=np.array([v[a].mean() for a in M]); up=np.array([(v[a]>np.quantile(v,.67)).sum() for a in M]); lo=np.array([(v[a]<np.quantile(v,.33)).sum() for a in M]); print('richness vs number of high-ratio / low-ratio species',round(spearmanr(n,up)[0],2),round(spearmanr(n,lo)[0],2)); print('extremes',[(s,round(x,3)) for x,s in sorted(zip(v,H))][:4],[(s,round(x,3)) for x,s in sorted(zip(v,H))][-4:])
