"""python3 run.py : see PLAN.md"""
from data import *; from sklearn.ensemble import RandomForestRegressor
TR=['finger','peak','mass']; ok=D[TR+CL+FD].notna().all(axis=1)&~D.hd; G=D[ok].copy(); N=G[G.height.notna()].copy(); AX=dict(climate=CL,food=FD,vertical=['height'])
def std(Y,w): m=np.average(Y,axis=0,weights=w); return (Y-m)/np.sqrt(np.average((Y-m)**2,axis=0,weights=w))
def folds(g): u=pd.factorize(np.asarray(g,dtype=object))[0]; return [u==i for i in range(u.max()+1)]
def cvpred(X,Y,F,w,lam=1.):
    P=np.zeros_like(Y); B=np.zeros_like(Y)
    for te in F:
        tr=~te; wt=w[tr]/w[tr].mean(); mx=np.average(X[tr],axis=0,weights=wt); sx=np.sqrt(np.average((X[tr]-mx)**2,axis=0,weights=wt))+1e-12; Z=(X[tr]-mx)/sx; my=np.average(Y[tr],axis=0,weights=wt); b=np.linalg.solve((Z*wt[:,None]).T@Z+lam*np.eye(Z.shape[1]),(Z*wt[:,None]).T@(Y[tr]-my)); P[te]=my+(X[te]-mx)/sx@b; B[te]=my
    return P,B
def cvphy(Y,F,w,keys,X=None):
    """Brownian prediction from relatives (covariance on the tree, lambda chosen by likelihood in training); with traits as fixed effects if X"""
    Gm=cm.cov_of(np.array([back.get(k,k) for k in keys])); Gm=Gm/np.diag(Gm).mean(); n=len(keys); P=np.zeros_like(Y)
    for te in F:
        tr=~te; Q=np.ones((n,1)) if X is None else np.column_stack([np.ones(n),(X-X[tr].mean(0))/X[tr].std(0)])
        for j in range(Y.shape[1]):
            best=None
            for l in(.05,.2,.4,.6,.8,.95):
                V=l*Gm+(1-l)*np.diag(w.mean()/w); Vt=V[np.ix_(tr,tr)]; Wi=np.linalg.inv(Vt); Qt=Q[tr]; A=Qt.T@Wi@Qt+1e-9*np.eye(Q.shape[1]); be=np.linalg.solve(A,Qt.T@Wi@Y[tr,j]); r=Y[tr,j]-Qt@be; m=tr.sum()-Q.shape[1]; s2=r@Wi@r/m; ll=-.5*(np.linalg.slogdet(Vt)[1]+np.linalg.slogdet(A)[1]+m*np.log(s2))
                if best is None or ll>best[0]: best=(ll,Q[te]@be+l*Gm[np.ix_(te,tr)]@Wi@r)
            P[te,j]=best[1]
    return P
def r2(Y,P,B,w): return 1-(w[:,None]*(Y-P)**2).sum()/(w[:,None]*(Y-B)**2).sum()
def prep(d,ax): w=d.hw.values.astype(float) if ax=='vertical' else np.ones(len(d)); return std(d[AX[ax]].values.astype(float),w),w
def rf(X,Y,F,w):
    P=np.zeros_like(Y)
    for te in F: m=RandomForestRegressor(500,random_state=1,n_jobs=-1).fit(X[~te],Y[~te] if Y.shape[1]>1 else Y[~te,0],sample_weight=w[~te]); P[te]=m.predict(X[te]).reshape(te.sum(),-1)
    return P
out=[]
def table(d,nm,axes,by='genus',cols=TR,B=0,forest=False,phy=True):
    X=d[cols].values.astype(float); F=folds(d[by]); keys=list(d.index); res={}
    if B: Lc=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in keys]))+1e-6*np.eye(len(d))); g=np.random.default_rng(1); NX=[Lc@g.standard_normal((len(d),X.shape[1])) for _ in range(B)]
    for ax in axes:
        Y,w=prep(d,ax); P,B0=cvpred(X,Y,F,w); r=dict(sample=nm,held=by,axis=ax,species=len(d),groups=len(F),traits=r2(Y,P,B0,w))
        for q in cols: r[q]=r2(Y,cvpred(d[[q]].values.astype(float),Y,F,w)[0],B0,w)
        if phy: r['relatives']=r2(Y,cvphy(Y,F,w,keys),B0,w); r['relatives+traits']=r2(Y,cvphy(Y,F,w,keys,X),B0,w)
        if forest: r['random_forest']=r2(Y,rf(X,Y,F,w),B0,w)
        if B: z=np.array([r2(Y,cvpred(q,Y,F,w)[0],B0,w) for q in NX]); r['null95']=np.quantile(z,.95); r['P']=(1+(z>=r['traits']).sum())/(B+1)
        for j,q in enumerate(AX[ax]): r['r2_'+q]=1-(w*(Y[:,j]-P[:,j])**2).sum()/(w*(Y[:,j]-B0[:,j])**2).sum()
        res[ax]=(Y,P,B0,w); out.append(r)
    return res
def boot(d,res,a,b,n=1999,by='genus'):
    g=np.random.default_rng(2); u=pd.factorize(np.asarray(d[by],dtype=object))[0]; k=u.max()+1; T={}
    for q in(a,b): Y,P,B0,w=res[q]; T[q]=(np.bincount(u,(w[:,None]*(Y-P)**2).sum(1),k),np.bincount(u,(w[:,None]*(Y-B0)**2).sum(1),k))
    f=lambda i:(1-T[a][0][i].sum()/T[a][1][i].sum())-(1-T[b][0][i].sum()/T[b][1][i].sum()); z=[f(g.integers(0,k,k)) for _ in range(n)]; return f(np.arange(k)),*np.quantile(z,[.025,.975])
A=table(N,'three axes, same species',AX,B=999,forest=True); GL=table(G,'global',['climate','food'],B=999,forest=True); GF=table(G,'global',['climate','food'],by='family',phy=False,forest=True)
bt=[dict(sample='three axes',contrast='food - climate',**dict(zip(['d','lo','hi'],boot(N,A,'food','climate')))),dict(sample='three axes',contrast='vertical - climate',**dict(zip(['d','lo','hi'],boot(N,A,'vertical','climate')))),dict(sample='global',contrast='food - climate',**dict(zip(['d','lo','hi'],boot(G,GL,'food','climate'))))]
am=G.index.map(lambda k:c.loc[R[k],'lon'].mean()<-30); table(G[am],'Americas',['climate','food'],phy=False); am=N.index.map(lambda k:c.loc[R[k],'lon'].mean()<-30); table(N[am],'Americas, three axes',AX,phy=False)
K=D[D[['finger','mass']+CL+FD].notna().all(axis=1)].copy(); table(K,'fingers and mass only, global',['climate','food'],cols=['finger','mass'],B=999,phy=False); K2=K[K.height.notna()]; table(K2,'fingers and mass only, three axes',AX,cols=['finger','mass'],B=999)
o=pd.DataFrame(out); p=o.P[:3].values; i=np.argsort(p); h=np.zeros(3); m=0
for a,b in enumerate(i): m=max(m,min(1,p[b]*(3-a))); h[b]=m
o.loc[:2,'holm']=h; o.to_csv('results/table.csv',index=False); bt=pd.DataFrame(bt); bt.to_csv('results/contrasts.csv',index=False); pd.set_option('display.width',260); print(o.drop(columns=[q for q in o if q.startswith('r2_')]).round(3).to_string()); print(o[['sample','held','axis']+[q for q in o if q.startswith('r2_')]].round(2).to_string()); print(bt.round(3).to_string()); D.round(4).to_csv('results/species.csv.gz')
