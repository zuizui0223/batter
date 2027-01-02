"""python3 run.py > results/log.txt : see PLAN.md"""
import os,sys,io,contextlib,warnings; warnings.filterwarnings('ignore'); HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1'))
with contextlib.redirect_stdout(io.StringIO()): from lib import cm,back
os.chdir(HERE); import numpy as np,pandas as pd; rng=np.random.default_rng(61); NB=4999; T='../../database/tables/'; G=lambda k:k.split('_')[0]; lg=lambda x:np.log(x.where(x>0))
t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); M=lg(t.mass_g)
def resid(y): o=y.notna()&M.notna(); b=np.polyfit(M[o],y[o],1); return (y-np.polyval(b,M)).where(o)
X=pd.DataFrame(dict(hand=lg(t.digit3_over_digit5),aspect=lg(t.aspect_ratio),loading=resid(lg(t.wing_loading_N_m2)),mass=M)); V=pd.DataFrame(dict(pitch=lg(t.peak_frequency_khz),length=lg(t.call_duration_ms))); gm=lambda X:X.fillna(X.groupby(X.index.map(G)).transform('mean')); own=X.notna(); X=gm(X); V=gm(V)
D=pd.read_csv('../hidden_floors_v1/results/rows.csv'); c=pd.read_csv('../temperature_v1/inputs/site_temperature.csv').set_index('landscape_id')[['lat','lon']]; s=pd.read_csv(T+'sites.csv.gz').drop_duplicates('site_id').set_index('site_id')[['lat','lon']]; c=s.combine_first(c)
def km(a,b): p,q=np.radians(c.loc[a]),np.radians(c.loc[b]); return 12742*np.arcsin(np.sqrt(np.sin((p.lat-q.lat)/2)**2+np.cos(p.lat)*np.cos(q.lat)*np.sin((p.lon-q.lon)/2)**2))
def build(D,X):
    D=D[D.key.isin(X.dropna().index)]; D=D.assign(lo=D.n*(1-D.up),hi=D.n*D.up); g=D.groupby('forest').agg(k=('key','size'),lo=('lo','sum'),hi=('hi','sum')); ok=[f for f in g.index if g.k[f]>=5 and g.lo[f]>=20 and g.hi[f]>=20 and f in c.index and np.isfinite(c.lat.get(f,np.nan))]; D=D[D.forest.isin(ok)]; sp=sorted(D.key.unique()); A=np.zeros((2*len(ok),len(sp))); ix={k:i for i,k in enumerate(sp)}
    for r in D.itertuples(): q=ok.index(r.forest); A[2*q,ix[r.key]]+=r.lo; A[2*q+1,ix[r.key]]+=r.hi
    return ok,sp,A
def over(A,Z):
    """similarity of every two assemblages, same form for species (Z=identity) and for bodies; within terms without self pairs"""
    N=A.sum(1); C=(A@Z@A.T)/np.outer(N,N); w=((A@Z*A).sum(1)-N)/(N*(N-1)); return 2*C/(w[:,None]+w[None])
def Zof(x): d=np.sqrt(((x[:,None]-x[None])**2).sum(-1)); return np.exp(-d/d[np.triu_indices(len(x),1)].mean())
def index(n): v=[(2*i,2*i+1) for i in range(n)]; h=[(2*i+l,2*j+l) for i in range(n) for j in range(i+1,n) for l in(0,1)]; return np.array(v).T,np.array(h).T
def std(x): return (x-x.mean(0))/x.std(0)
def chol(sp): return np.linalg.cholesky(cm.cov_of(np.array([back.get(q,q) for q in sp]))+1e-6*np.eye(len(sp)))
def main1(D,X,lab,nb=NB,show=True):
    ok,sp,A=build(D,X); v,h=index(len(ok)); x=std(X.loc[sp].values); S=over(A,np.eye(len(sp))); ts=lambda S:(1-S[v[0],v[1]],1-S[h[0],h[1]]); tv,th=ts(S); f=lambda x:(lambda a:(a[0].mean(),a[1].mean()))(ts(over(A,Zof(x)))); o=f(x); sh=np.array([f(x[rng.permutation(len(x))]) for _ in range(nb)]); K=chol(sp); R=np.linalg.cholesky(np.corrcoef(x.T).reshape(x.shape[1],-1)+1e-9*np.eye(x.shape[1])); bm=np.array([f(std(K@rng.standard_normal(x.shape)@R.T)) for _ in range(nb)]); m=sh.mean(0); rat=lambda a:(a[...,0]/m[0])/(a[...,1]/m[1]); r=rat(np.array(o)); p=[]
    for z in(sh,bm): q=np.log(rat(z)); p.append((1+(np.abs(q-q.mean())>=abs(np.log(r)-q.mean())-1e-12).sum())/(nb+1))
    if show: print('%-26s forests %2d species %3d | species replaced: up %.2f, across %.2f | body replaced: up %.3f, across %.3f | body per species (shuffled = 1): up %.2f, across %.2f | up / across %.2f, on the tree %.2f; P shuffle %.4f, tree %.4f'%(lab,len(ok),len(sp),tv.mean(),th.mean(),*o,o[0]/m[0],o[1]/m[1],r,np.exp(np.log(rat(bm)).mean()),*p))
    return max(p),r,(ok,sp,A,tv,th,S)
W=D[D.world=='New']; print('own measurement: '+', '.join('%s %.0f%%'%(k,100*own.loc[W.key.unique(),k].mean()) for k in own)); print('\n## MAIN 1'); p1,r1,(ok,sp,A,tv,th,S)=main1(W,X,'four body traits'); print('forests:',', '.join(ok))
print('\n## exchange rate'); n=len(ok); dist=np.array([[km(a,b) if a!=b else 0 for b in ok] for a in ok]); i,j=np.triu_indices(n,1); sl,su=S[2*i,2*j],S[2*i+1,2*j+1]; sv=S[np.arange(n)*2,np.arange(n)*2+1]; near=dist[i,j]
def rate(w):
    ww=w[i]*w[j]; y=(sl+su)/2; 
    # similarity = a exp(-b km), least squares on the similarity itself
    best=None
    for b in np.exp(np.linspace(np.log(1e-5),np.log(5e-3),120)): e=np.exp(-b*near); a=(ww*e*y).sum()/(ww*e*e).sum(); q=(ww*(y-a*e)**2).sum(); best=min(best,(q,a,b)) if best else (q,a,b)
    _,a,b=best; m=np.average(sv,weights=w); return a,b,m,(np.log(a/m)/b if m<a else 0.)
o=rate(np.ones(n)); B=np.array([rate(np.bincount(rng.integers(0,n,n),minlength=n).astype(float)) for _ in range(1999)]); print('similarity of lower and upper nets %.2f [%.2f, %.2f]; same floor: %.2f at 0 km, falls with %.0f km to a half; equals one floor at %.0f km [%.0f, %.0f]'%(o[2],*np.percentile(B[:,2],[2.5,97.5]),o[0],np.log(2)/o[1],o[3],*np.percentile(B[:,3],[2.5,97.5]))); q=pd.cut(near,[0,300,800,1500,2500,4000,9000]); print(pd.DataFrame(dict(km=q,lower=sl,upper=su)).groupby('km',observed=False).agg(['mean','size']).round(2).to_string())
pd.DataFrame(dict(a=np.array(ok)[i],b=np.array(ok)[j],km=near,lower=sl,upper=su)).to_csv('results/across.csv',index=False); pd.DataFrame(dict(forest=ok,similarity=sv)).to_csv('results/up.csv',index=False)
rs=[]
for _ in range(200):
    a=A.copy()
    for q in range(n): tot=np.round(A[2*q]+A[2*q+1]).astype(int); N=int(round(A[2*q].sum())); N=min(N,tot.sum()-1); l=rng.multivariate_hypergeometric(tot,N); a[2*q],a[2*q+1]=l,tot-l
    rs.append(1-over(a,np.eye(len(sp)))[np.arange(n)*2,np.arange(n)*2+1].mean())
print('species replaced when the same captures are split at random: %.3f (observed %.2f)'%(np.mean(rs),tv.mean()))
print('\n## MAIN 2 pairs of species'); L=pd.read_csv('../map3d_check/lists.csv.gz'); k=pd.read_csv('../map3d_check/species.csv.gz'); cells={}
for a,b in zip(L.id,L.taxa):
    for q in str(b).replace(',',' ').split(): cells.setdefault(int(q),set()).add(a)
CE={s:cells.get(i,set()) for i,s in zip(k.taxon_id,k.species)}; get=lambda s:CE.get(s) or CE.get(back.get(s,s)) or set(); E=W[W.n>=5]; E=E.assign(d=E.up-E.groupby('forest').up.transform('mean')); H=E.groupby('key').apply(lambda q:np.average(q.up,weights=np.minimum(q.n,50)))
def main2(X,lab,nb=NB,show=True,S=None):
    sp=[s for s in H.index if len(get(s))>0 and s in X.dropna().index and (S is None or S(s))]; i,j=np.triu_indices(len(sp),1); h=H[sp].values; ver=np.abs(h[i]-h[j]); hor=np.array([1-len(get(sp[a])&get(sp[b]))/min(len(get(sp[a])),len(get(sp[b]))) for a,b in zip(i,j)]); C=cm.cov_of(np.array([back.get(q,q) for q in sp])); phy=1-C[i,j]; z=lambda a:(a-a.mean())/a.std(); Q=np.column_stack([np.ones(len(i)),z(phy),z(hor),z(ver)]); P=np.linalg.pinv(Q); dd=lambda x:z(np.sqrt(((x[i]-x[j])**2).sum(1))); x=std(X.loc[sp].values); o=P@dd(x); sh=np.array([P@dd(x[rng.permutation(len(x))]) for _ in range(nb)]); K=chol(sp); R=np.linalg.cholesky(np.corrcoef(x.T).reshape(x.shape[1],-1)+1e-9*np.eye(x.shape[1])); bm=np.array([P@dd(std(K@rng.standard_normal(x.shape)@R.T)) for _ in range(nb)]); two=lambda o,Z:(1+(np.abs(Z-Z.mean())>=abs(o-Z.mean())-1e-12).sum())/(nb+1); pv=lambda f:max(two(f(o),np.apply_along_axis(f,1,sh)),two(f(o),np.apply_along_axis(f,1,bm))); df=lambda a:a[3]-a[2]
    if show: print('%-26s species %3d pairs %4d | body distance goes with: tree %+.2f, apart on the map %+.2f (P %.4f), apart in height %+.2f (P %.4f) | height minus map %+.2f P %.4f; map and height distance r %.2f'%(lab,len(sp),len(i),o[1],o[2],pv(lambda a:a[2]),o[3],pv(lambda a:a[3]),df(o),pv(df),np.corrcoef(hor,ver)[0,1]))
    return pv(df)
p2=main2(X,'four body traits'); a,b=sorted((p1,p2)); print('\nHolm: main 1 %.4f, main 2 %.4f'%tuple(min(1,2*a) if p==a else min(1,max(2*a,b)) for p in(p1,p2)))
print('\n## one trait at a time'); [main1(W,X[[c_]],c_,1999) for c_ in X]; main1(W,V,'voice',1999); main1(W,V[['pitch']],'pitch',1999); [main2(X[[c_]],c_,1999) for c_ in X]; main2(V[['pitch']],'pitch',1999)
print('\n## checks'); PH=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; main1(W[W.key.map(PH)=='Phyllostomidae'],X,'leaf-nosed bats only',1999); [main1(W[W.forest!=f],X,'without '+f,499) for f in ok[:30]]
