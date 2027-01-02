import os,sys,io,contextlib,warnings; warnings.filterwarnings('ignore'); HERE=os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); import numpy as np,pandas as pd
from scipy.cluster.hierarchy import linkage; from scipy.spatial.distance import squareform; from scipy.optimize import minimize_scalar; from scipy.stats import rankdata
T='../../database/tables/'; G=lambda k:k.split('_')[0]; lg=lambda x:np.log(x.where(x>0)); z_=np.load('inputs/phylo_cor_1097.npz'); NM=pd.Index([str(x) for x in z_['accepted_key']]); C0=z_['cor']; LOW=C0.min(); CC=(C0-LOW)/(1-LOW)
AL={'tonatia_saurophila':'tonatia_bidens','perimyotis_subflavus':'pipistrellus_subflavus'}
def age(sp): i=NM.get_indexer(sp); assert (i>=0).all(); return 66.5*(1-CC[np.ix_(i,i)])
on=lambda s:s in NM
t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); M=lg(t.mass_g)
def resid(y): o=y.notna()&M.notna(); b=np.polyfit(M[o],y[o],1); return (y-np.polyval(b,M)).where(o)
X=pd.DataFrame(dict(hand=lg(t.digit3_over_digit5),aspect=lg(t.aspect_ratio),loading=resid(lg(t.wing_loading_N_m2)),mass=M)); OWN=X.notna(); X=X.fillna(X.groupby(X.index.map(G)).transform('mean'))
D=pd.read_csv('../hidden_floors_v1/results/rows.csv'); R=pd.read_csv('../sound_floors_v1/results/recordings.csv'); wm=lambda E,y,n:E.groupby('key').apply(lambda q:np.average(q[y],weights=np.minimum(q[n],50)))
H={'New World nets':wm(D[(D.world=='New')&(D.n>=5)],'up','n'),'Old World nets':wm(D[(D.world=='Old')&(D.n>=5)],'up','n'),'recordings':wm(R[R.n>=5],'y','n')}
H={k:v[[s for s in v.index if on(s)]] for k,v in H.items()}
L=pd.read_csv('../map3d_check/lists.csv.gz'); k_=pd.read_csv('../map3d_check/species.csv.gz'); cells={}
for a,b in zip(L.id,L.taxa):
    for q in str(b).replace(',',' ').split(): cells.setdefault(int(q),set()).add(a)
CE={s:cells.get(i,set()) for i,s in zip(k_.taxon_id,k_.species)}; KE=pd.read_csv('../new_sources_v1/inputs/keys.csv'); back=KE[KE.taxon_key!=KE.accepted_key].drop_duplicates('accepted_key').set_index('accepted_key').taxon_key; rng_of=lambda s:CE.get(s) or CE.get(back.get(s,s)) or set()
def nodes(A):
    Z=linkage(squareform(A,checks=False),'average'); n=len(A); mem={i:[i] for i in range(n)}; ht={i:0. for i in range(n)}; out=[]
    for q,(a,b,h,_) in enumerate(Z): a,b=int(a),int(b); mem[n+q]=mem[a]+mem[b]; ht[n+q]=h; out.append((a,b,h-ht[a],h-ht[b],n+q,h))
    return out,mem
def contrasts(Y,nd,n,lam,top=66.5):
    """Y: (..., species, variables). independent contrasts with Pagel lambda: internal branches times lambda, tips stretched"""
    v={i:0. for i in range(n)}; x={i:Y[...,i,:] for i in range(n)}; U=[]
    for a,b,la,lb,c,h in nd:
        # branch lengths after lambda: a tip at age 0 joins at h -> lam*(top-...) algebra: internal scaled, tip = total - lam*shared
        va=v[a]+(lam*la if a>=n else top-lam*(top-la)); vb=v[b]+(lam*lb if b>=n else top-lam*(top-lb)); U.append((x[a]-x[b])/np.sqrt(va+vb)); x[c]=(x[a]*vb+x[b]*va)/(va+vb); v[c]=va*vb/(va+vb)
    return np.stack(U,-2)
def fitlam(y,A):
    S=1-A/66.5; n=len(y)
    def nll(l): K=l*S+(1-l)*np.eye(n); s,ld=np.linalg.slogdet(K); Ki=np.linalg.inv(K); m=Ki.sum(0)@y/Ki.sum(); r=y-m; return .5*(n*np.log(r@Ki@r/n)+ld)
    g=np.linspace(0,1,21); f=[nll(l) for l in g]; b=int(np.argmin(f)); o=minimize_scalar(nll,bounds=(max(0,g[b]-.05),min(1,g[b]+.05)),method='bounded'); return float(o.x) if o.fun<f[b] else float(g[b])
chol=lambda A,l:np.linalg.cholesky(l*(1-A/66.5)+(1-l)*np.eye(len(A))+1e-9*np.eye(len(A)))
