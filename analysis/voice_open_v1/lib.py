import os,sys,numpy as np,pandas as pd; H=os.path.dirname(os.path.abspath(__file__)); os.chdir(H); sys.path.insert(0,'../voice_bone_v1'); import common as cm; os.chdir(H)
from scipy.stats import rankdata,t as TD,chi2
T=pd.read_csv('inputs/traits.csv').set_index('accepted_key'); K_=pd.read_csv('../new_sources_v1/inputs/keys.csv'); back=K_[K_.taxon_key!=K_.accepted_key].drop_duplicates('accepted_key').set_index('accepted_key').taxon_key
HDS={'pteronotus_parnellii','pteronotus_alitonus','pteronotus_rubiginosus','pteronotus_mesoamericanus','pteronotus_portoricensis'}
HD={'Rhinolophidae','Hipposideridae','Rhinonycteridae'}
for k,f in T.family.items():
    for x in{k,back.get(k,k)}:
        if x not in cm.fams.index: cm.fams[x]=f
L=np.log(T[['peak','band','dur','mass','finger','wl','ar']].where(lambda x:x>0)); L['peak']*=-1; L['band']*=-1
def val(key,c,L=L): x=[L[c].get(k,np.nan) for k in key.split('+')]; x=[v for v in x if np.isfinite(v)]; return np.mean(x) if x else np.nan
def add_traits(d,L=L):
    d=d.copy(); d['family']=[T.family.get(k.split('+')[0]) for k in d.key]; d=d[~d.family.isin(HD)&~d.key.isin(HDS)].copy()
    for c in('peak','band','dur','mass','finger','wl','ar'): d[c]=[val(k,c,L) for k in d.key]
    s=d.drop_duplicates('key').set_index('key')[['peak','band','dur']]; z=(s-s.mean())/s.std(); d['V']=d.key.map(z.mean(axis=1).where(z.notna().sum(axis=1)>=2)); return d
Rk=lambda a:rankdata(a,axis=-1); C=lambda a:(lambda c:c/np.maximum(np.sqrt((c*c).sum(-1,keepdims=True)),1e-12))(a-a.mean(-1,keepdims=True))
def pool(d,x,n=9999,seed=1,ctrl=None,minn=4):
    """one Spearman per region (partial if ctrl), Fisher z, weight n-3; nulls: species values shuffled, Brownian values on the tree"""
    rng=np.random.default_rng(seed); cs=ctrl or []; d=d.dropna(subset=[x,'y']+cs); P=[(r,h) for r,h in d.groupby('region') if len(h)>=minn+len(cs) and h[x].nunique()>1 and h.y.nunique()>1]; S=sorted({k for _,h in P for k in h.key}); ix=pd.Index(S); v=d.drop_duplicates('key').set_index('key')[x][S].values.astype(float)
    G=cm.cov_of(np.array([back.get(k.split('+')[0],k.split('+')[0]) for k in S])); bm=rng.standard_normal((n,len(S)))@np.linalg.cholesky(G+1e-6*np.eye(len(S))).T; sh=v[np.array([rng.permutation(len(S)) for _ in range(n)])]
    def zs(V):
        o=[]
        for r,h in P:
            X=Rk(V[:,ix.get_indexer(h.key)]); Y=Rk(h.y.values[None])
            if cs: A=np.column_stack([np.ones(len(h))]+[Rk(h[c].values) for c in cs]); M=np.eye(len(h))-A@np.linalg.pinv(A); X=X@M; Y=Y@M
            o.append(np.arctanh(np.clip(C(X)@C(Y)[0],-.97,.97)))
        return np.array(o)
    w=np.array([max(len(h)-3-len(cs),1) for _,h in P],float); z=zs(v[None])[:,0]; m=(z*w).sum()/w.sum(); q=lambda Z:(1+(np.abs((Z*w[:,None]).sum(0)/w.sum())>=abs(m)-1e-12).sum())/(n+1); k=len(P)
    r=dict(k=k,species=len(S),rows=int(sum(len(h) for _,h in P)),positive=int((z>0).sum()),rho=np.tanh(m),p_shuffle=q(zs(sh)),p_tree=q(zs(bm)))
    r['regions']={a:(round(float(np.tanh(b)),2),len(h)) for (a,h),b in zip(P,z)}; return r
