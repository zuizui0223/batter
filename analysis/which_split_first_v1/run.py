"""python3 run.py > results/log.txt : see PLAN.md"""
import os,sys,io,contextlib,warnings; warnings.filterwarnings('ignore'); HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'../voice_open_v1'))
with contextlib.redirect_stdout(io.StringIO()): from lib import cm,back
os.chdir(HERE); import numpy as np,pandas as pd; rng=np.random.default_rng(47); NB=2999; T='../../database/tables/'; G=lambda k:k.split('_')[0]
t=pd.read_csv(T+'traits.csv.gz').set_index('accepted_key'); fam=pd.read_csv(T+'species.csv.gz',low_memory=False).drop_duplicates('accepted_key').set_index('accepted_key').family; H=pd.read_csv('../hidden_floors_v1/results/rows.csv'); H=H[H.n>=10]; fg=t.foraging_group; CO=set(pd.read_csv(T+'foraging.csv.gz').query("attribute=='status of the group' and value=='genus_consensus_only'").accepted_key)
chol=lambda sp:np.linalg.cholesky(cm.cov_of(np.array([back.get(q,q) for q in sp]))+1e-6*np.eye(len(sp)))
def levels(sp): i,j=np.triu_indices(len(sp),1); g=np.array([G(s) for s in sp]); f=fam.reindex(sp).values.astype(str); return i,j,np.where(g[i]==g[j],0,np.where(f[i]==f[j],1,2)),g
class Height:
    def __init__(s,H):
        s.sp=sorted(H.key.unique()); ix={k:i for i,k in enumerate(s.sp)}; s.k=H.key.map(ix).values; s.u=H.up.values; fo=pd.factorize(H.forest)[0]; w=H.world.values; a,b=np.triu_indices(len(H),1); ok=(fo[a]!=fo[b])&(w[a]==w[b]); s.a,s.b=a[ok],b[ok]; x=np.minimum(s.k[s.a],s.k[s.b]); y=np.maximum(s.k[s.a],s.k[s.b]); s.N=len(s.sp); s.pid=x*s.N+y; s.cnt=np.bincount(s.pid,minlength=s.N**2); s.i,s.j,s.lv,s.g=levels(s.sp); s.pp=s.i*s.N+s.j; s.ok=s.cnt[s.pp]>0; s.fo=fo
    def M(s,u): m=np.bincount(s.pid,(u[s.a]-u[s.b])**2,s.N**2)/np.maximum(s.cnt,1); d=np.arange(s.N)*(s.N+1); return m[s.pp],m[d][s.cnt[d]>0].mean()
def frac(D,lv,zero,ok,w=None,ls=(0,1)):
    w=np.ones(len(D)) if w is None else w; m=lambda q:np.average(D[q],weights=w[q]) if w[q].sum()>0 else np.nan; far=m(ok&(lv==2)); return [(m(ok&(lv==l))-zero)/(far-zero) for l in ls]
def boot(fn,g,n=1999):
    u=np.unique(g); R=[]
    for _ in range(n): c=pd.Series(rng.choice(u,len(u))).value_counts(); R.append(fn(np.array([c.get(x,0) for x in g],float)))
    return np.nanpercentile(np.array(R),[2.5,97.5],axis=0)
ci=lambda b:'[%.2f, %.2f]'%tuple(b); two=lambda o,Z:(1+(np.abs(Z-Z.mean())>=abs(o-Z.mean())-1e-12).sum())/(len(Z)+1)
def main1(H,lab,nb=NB,show=True):
    H=H[H.key.map(fg).notna()]; h=Height(H); D,z=h.M(h.u); food=fg[h.sp].values; E=(food[h.i]!=food[h.j]).astype(float); ok=h.ok; fh,ff=frac(D,h.lv,z,ok),frac(E,h.lv,0,ok); o=fh[0]-ff[0]
    # null
    K=chol(h.sp); vt=((np.average(D[ok&(h.lv==2)])-z)/2); order=pd.Series(food).value_counts(); cuts=np.repeat(order.index.values,order.values); Z=[]
    for _ in range(nb):
        b=K@rng.standard_normal((h.N,2)); y=b[:,0]/b[:,0].std()*np.sqrt(max(vt,1e-6)); u=y[h.k]+rng.standard_normal(len(h.k))*np.sqrt(z/2); d,z0=h.M(u); lab_=np.empty(h.N,object); lab_[np.argsort(b[:,1])]=cuts[np.concatenate([np.where(cuts==c)[0] for c in rng.permutation(order.index.values)])]; e=(lab_[h.i]!=lab_[h.j]).astype(float); Z.append((frac(d,h.lv,z0,ok)[0],frac(e,h.lv,0,ok)[0]))
    Z=np.array(Z); dz=Z[:,0]-Z[:,1]; p=two(o,dz); n=[int((ok&(h.lv==l)).sum()) for l in(0,1,2)]
    if show:
        w_=lambda w:(w[h.i]*w[h.j]); B=boot(lambda w:(lambda a,b:[a[0],a[1],b[0],b[1],a[0]-b[0]])(frac(D,h.lv,z,ok,w_(w)),frac(E,h.lv,0,ok,w_(w))),h.g); print('\n## %s: %d species, %d rows; pairs %s (same genus / same family / other family)'%(lab,h.N,len(H),n)); print('root mean square height difference, points: same species elsewhere %.0f, same genus %.0f, same family %.0f, other family %.0f'%tuple(100*np.sqrt([z]+[D[ok&(h.lv==l)].mean() for l in(0,1,2)])))
        print('F height: same genus %.2f %s, same family %.2f %s | F feeding: %.2f %s, %.2f %s'%(fh[0],ci(B[:,0]),fh[1],ci(B[:,1]),ff[0],ci(B[:,2]),ff[1],ci(B[:,3]))); print('on the tree: F height same genus %.2f [%.2f, %.2f], F feeding same genus %.2f [%.2f, %.2f]; P each %.4f, %.4f'%(Z[:,0].mean(),*np.percentile(Z[:,0],[2.5,97.5]),Z[:,1].mean(),*np.percentile(Z[:,1],[2.5,97.5]),two(fh[0],Z[:,0]),two(ff[0],Z[:,1]))); print('MAIN 1 difference %.2f %s, on the tree %.2f, P %.4f'%(o,ci(B[:,4]),dz.mean(),p))
        q=ok&(h.lv==1); same=q&(E==0); print('same family, other genus: same feeding %.2f (%d pairs), other feeding %.2f (%d pairs)'%((D[same].mean()-z)/(D[ok&(h.lv==2)].mean()-z),same.sum(),(D[q&(E==1)].mean()-z)/(D[ok&(h.lv==2)].mean()-z),(q&(E==1)).sum())); allq=D[ok].mean()-z; print('of all height difference between species, held among same family + same feeding: %.0f%%; same feeding, any family: %.0f%%'%(100*(D[ok&(h.lv<2)&(E==0)].mean()-z)/allq,100*(D[ok&(E==0)].mean()-z)/allq))
    return p,o,fh,ff
p1,*_=main1(H,'height against way of feeding')
# traits
lg=lambda c:np.log(t[c].where(t[c]>0)); M=lg('mass_g')
def resid(y): o=y.notna()&M.notna(); b=np.polyfit(M[o],y[o],1); return (y-np.polyval(b,M)).where(o)
V=pd.read_csv(T+'trait_values.csv.gz',low_memory=False); V=V[V.estimated.astype(str).str.lower().isin(['nan','false','0','0.0'])]
def zero(c):
    q=V[(V.trait==c)&(V.value>0)].groupby(['accepted_key','source']).value.median().map(np.log).reset_index(); q=q.merge(q,on='accepted_key'); q=q[q.source_x<q.source_y]; return ((q.value_x-q.value_y)**2).groupby(q.accepted_key).mean().mean(),q.accepted_key.nunique()
X=pd.DataFrame(dict(ratio=lg('digit3_over_digit5'),aspect=lg('aspect_ratio'),loading=resid(lg('wing_loading_N_m2')),mass=M)); d3=V[V.trait=='digit3_mm'].groupby(['accepted_key','source']).value.median(); d5=V[V.trait=='digit5_mm'].groupby(['accepted_key','source']).value.median(); q=np.log(d3/d5).dropna().reset_index(); q=q.merge(q,on='accepted_key'); q=q[q.source_x<q.source_y]; zr=((q.value_x-q.value_y)**2).groupby(q.accepted_key).mean(); za,zl,zm=zero('aspect_ratio'),zero('wing_loading_N_m2'),zero('mass_g'); print('\nsame species, other source: ratio sd %.3f (%d species), aspect %.3f (%d), loading %.3f (%d), mass %.3f (%d)'%(np.sqrt(zr.median()/2),len(zr),np.sqrt(za[0]/2),za[1],np.sqrt(zl[0]/2),zl[1],np.sqrt(zm[0]/2),zm[1])); Z0=dict(ratio=zr.mean(),aspect=za[0],loading=zl[0],mass=zm[0])
def main2(X,lab,nb=NB,show=True,z0=Z0):
    X=X[['ratio','aspect','loading','mass']].dropna(); X=X[fam.reindex(X.index).notna()]; sp=list(X.index); i,j,lv,g=levels(sp); ok=np.ones(len(i),bool); S={c:(X[c].values[i]-X[c].values[j])**2 for c in X}
    f=lambda S,z,w=None:(lambda a,b,c:[a,(b[0]+c[0])/2,a[0]-(b[0]+c[0])/2 if False else 0])(*[frac(S[c],lv,z[c],ok,w) for c in('ratio','aspect','loading')]); F=lambda S,z,w=None:np.array([frac(S[c],lv,z[c],ok,w)[0] for c in('ratio','aspect','loading','mass')]+[frac(S[c],lv,z[c],ok,w)[1] for c in('ratio','aspect','loading','mass')]); df=lambda a:a[0]-(a[1]+a[2])/2; o=F(S,z0); K=chol(sp); R=[]
    for _ in range(nb):
        b=K@rng.standard_normal((len(sp),4)); b=b/b.std(0)*np.sqrt([max(X[c].var()-z0[c]/2,1e-6) for c in X]); b=b+rng.standard_normal(b.shape)*np.sqrt([z0[c]/2 for c in X]); R.append(F({c:(b[i,k]-b[j,k])**2 for k,c in enumerate(X)},z0))
    R=np.array(R); dz=R[:,0]-(R[:,1]+R[:,2])/2; p=two(df(o),dz)
    if show:
        B=boot(lambda w:(lambda a:np.append(a,df(a)))(F(S,z0,w[i]*w[j])),g); print('\n## %s: %d species, %d genera; pairs %s'%(lab,len(sp),len(set(g)),[int((lv==l).sum()) for l in(0,1,2)])); [print('F %-8s same genus %.2f %s (on the tree %.2f), same family %.2f %s (%.2f)'%(c,o[k],ci(B[:,k]),R[:,k].mean(),o[k+4],ci(B[:,k+4]),R[:,k+4].mean())) for k,c in enumerate(('ratio','aspect','loading','mass'))]; print('MAIN 2 ratio minus wing, same genus %.2f %s, on the tree %.2f, P %.4f'%(df(o),ci(B[:,8]),dz.mean(),p))
    return p,df(o)
p2,_=main2(X,'hand ratio against wing, world'); a,b=sorted((p1,p2)); print('\nHolm: main 1 %.4f, main 2 %.4f'%tuple(min(1,2*a) if p==a else min(1,max(2*a,b)) for p in(p1,p2)))
main2(X,'without repeat-measurement correction',999,True,dict(ratio=0,aspect=0,loading=0,mass=0))
print('\n## checks of main 1'); main1(H[~H.key.isin(CO)],'without species whose feeding comes from genus consensus',999); main1(H[H.world=='New'],'New World only',999); main1(H[H.n>=20],'20+ captures',999)
for g in H.genus.value_counts().index[:8]: p,o,fh,ff=main1(H[H.genus!=g],'',499,False); print('without %-14s F height same genus %.2f, difference %.2f, P %.3f'%(g,fh[0],o,p))
