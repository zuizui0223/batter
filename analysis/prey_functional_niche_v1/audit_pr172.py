from pathlib import Path
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[2]
from scipy.stats import spearmanr
D=pd.read_csv(R/'analysis/trait_three_niches_v1/results/species.csv.gz',index_col=0)
TR=['finger','peak','mass']; CL=['cold','rain','season']; FD=['fruit','nectar','invert','vert']
G=D[D[TR+CL+FD].notna().all(axis=1)&~D.hd].copy(); N=G[G.height.notna()].copy()
def folds(g):
    return [g.eq(x).to_numpy() for x in pd.unique(g)]
def cv(X,Y,F,w):
    X=np.asarray(X);Y=np.asarray(Y);w=np.asarray(w);P=np.zeros_like(Y);B=np.zeros_like(Y)
    for te in F:
        tr=~te;wt=w[tr]/w[tr].mean();mx=np.average(X[tr],axis=0,weights=wt);sx=np.sqrt(np.average((X[tr]-mx)**2,axis=0,weights=wt))+1e-12
        Z=(X[tr]-mx)/sx;my=np.average(Y[tr],axis=0,weights=wt);b=np.linalg.solve((Z*wt[:,None]).T@Z+np.eye(Z.shape[1]),(Z*wt[:,None]).T@(Y[tr]-my));P[te]=my+(X[te]-mx)/sx@b;B[te]=my
    return 1-(w[:,None]*(Y-P)**2).sum()/(w[:,None]*(Y-B)**2).sum()
def score(d,ax,cols,by='genus',weighted=True):
    w=d.hw.values if ax==['height'] and weighted else np.ones(len(d));Y=d[ax].values;m=np.average(Y,axis=0,weights=w);s=np.sqrt(np.average((Y-m)**2,axis=0,weights=w)); ok=s>1e-12
    return cv(d[cols].values,(Y[:,ok]-m[ok])/s[ok],folds(d[by]),w) if ok.any() else np.nan
print('All/Global/3axes',len(D),len(G),len(N),G.family.nunique(),N.family.nunique())
print('Families',N.family.value_counts().to_dict())
for name,d in [('global',G),('same_58',N),('Phyllo',N[N.family=='Phyllostomidae']),('other',N[N.family!='Phyllostomidae'])]:
 print(name,len(d))
 for cs in [TR,['finger','mass'],['peak','mass'],['finger','peak'],['finger'],['peak'],['mass']]:
    print('+'.join(cs),*[round(score(d,ax,cs),3) for ax in [CL,FD]+([['height']] if name!='global' else [])])
print('All-zero dietary variables (other families):',N[N.family!='Phyllostomidae'][FD].std().to_dict())
print('Global dietary sum min/max:',G[FD].sum(1).min(),G[FD].sum(1).max(),'composition levels',G[FD].nunique().to_dict())
print('N climate SD/global',N[CL].std()/G[CL].std())
# Weighted within-family association; descriptive fixed family intercept, not phylogenetic correction.
for label,d in [('all 58',N),('phyllo',N[N.family=='Phyllostomidae']),('other',N[N.family!='Phyllostomidae'])]:
    w=d.hw.to_numpy(); X=d[TR].to_numpy(); y=d.height.to_numpy()
    for method in ('raw','within family'):
        a=X.copy();b=y.copy()
        if method=='within family':
            for f,h in d.groupby('family'):
                ix=np.flatnonzero(d.family.eq(f));a[ix]-=np.average(a[ix],weights=w[ix],axis=0);b[ix]-=np.average(b[ix],weights=w[ix])
        a=(a-np.average(a,weights=w,axis=0))/np.sqrt(np.average((a-np.average(a,weights=w,axis=0))**2,weights=w,axis=0));b=(b-np.average(b,weights=w))/np.sqrt(np.average((b-np.average(b,weights=w))**2,weights=w));z=np.column_stack([np.ones(len(a)),a]);bb=np.linalg.lstsq(z*np.sqrt(w[:,None]),b*np.sqrt(w),rcond=None)[0]
        print(label,method,'betas',np.round(bb[1:],3),'R2',round(1-np.sum(w*(b-z@bb)**2)/np.sum(w*b*b),3))
# Hold-out genus within each family versus family-only training baselines; avoid using held-out outcomes for family intercept.
for ax in [CL,FD,['height']]:
  num0=num1=0.
  for f,d in N.groupby('family'):
    if d.genus.nunique()<2:continue
    w=d.hw.values if ax==['height'] else np.ones(len(d));Y=d[ax].to_numpy();s=np.sqrt(np.average((Y-np.average(Y,weights=w,axis=0))**2,weights=w,axis=0));valid=s>1e-12
    if not valid.any():continue
    # actual held-out means versus fit, family separate.
    Y=Y[:,valid]/s[valid]; X=d[TR].to_numpy()
    for te in folds(d.genus):
      tr=~te;wt=w[tr]/w[tr].mean();mx=np.average(X[tr],axis=0,weights=wt);sx=np.sqrt(np.average((X[tr]-mx)**2,axis=0,weights=wt))+1e-12;Z=(X[tr]-mx)/sx;my=np.average(Y[tr],axis=0,weights=wt);b=np.linalg.solve((Z*wt[:,None]).T@Z+np.eye(Z.shape[1]),(Z*wt[:,None]).T@(Y[tr]-my));P=my+(X[te]-mx)/sx@b
      num0+=(w[te,None]*(Y[te]-my)**2).sum();num1+=(w[te,None]*(Y[te]-P)**2).sum()
  print('family-specific fit leave genus',ax,round(1-num1/num0,3))

from scipy.optimize import minimize
S=pd.read_csv(R/'analysis/complete_v1/inputs/surveys.csv'); K=pd.read_csv(R/'analysis/new_sources_v1/inputs/keys.csv').drop_duplicates('taxon_key').set_index('taxon_key').accepted_key; S['key']=S.taxon_key.map(K).fillna(S.taxon_key)
S=S[(S.method=='capture')&(S.landscape_id!='Greensboro')&S.n.notna()&S.q.notna()].copy()
print('capture rows',len(S), 'forest',S.landscape_id.nunique(), 'species',S.key.nunique(),'unknown effort',S.origin.str.contains('effort unknown',case=False,na=False).sum())
print('Madre Selva panel count',S[S.landscape_id=='Madre_Selva'].groupby('panel_id').size().to_dict())
def fit(y,v,f,s):
 n=len(y);Kf=(f[:,None]==f).astype(float);Ks=(s[:,None]==s).astype(float);X=np.ones((n,1))
 def nll(t):
  a,b,c=np.exp(t);V=a*Kf+b*Ks+np.diag(c+v);L=np.linalg.cholesky(V);A=np.linalg.solve(L,np.column_stack([X,y]));XX=A[:,:-1].T@A[:,:-1];q=A[:,:-1].T@A[:,-1];r=A[:,-1]@A[:,-1]-q@np.linalg.solve(XX,q);return np.log(np.diag(L)).sum()+.5*np.linalg.slogdet(XX)[1]+.5*r
 o=minimize(nll,np.zeros(3),method='L-BFGS-B',bounds=[(-9,5)]*3);return np.exp(o.x)
def go(name,SS,nmin):
 SS=SS.assign(k=SS.n*SS.q).groupby(['landscape_id','key'])[['k','n']].sum().reset_index()
 SS=SS[SS.n>=nmin]; SS['y']=np.log((SS.k+.5)/(SS.n-SS.k+.5));SS['v']=1/(SS.k+.5)+1/(SS.n-SS.k+.5)
 H=SS.copy();fi=pd.factorize(H.landscape_id)[0];si,sk=pd.factorize(H.key);y=H.y.to_numpy();v=H.v.to_numpy();q=fit(y,v,fi,si);V=q[0]*(fi[:,None]==fi)+np.diag(q[2]+v);W=np.linalg.inv(V);Z=(si[:,None]==np.arange(len(sk))).astype(float);C=np.linalg.pinv(Z.T@W@Z);est=C@(Z.T@(W@y));d=G.copy();d['height']=pd.Series(est,index=sk);d['hw']=pd.Series(1/(np.diag(C)+q[1]),index=sk);d=d[d.height.notna()]
 d['forests2']=pd.Series(Z.sum(0),index=sk);over=d.index.intersection(N.index)
 print(name,'species',len(d),'forests captured',H.landscape_id.nunique(),'r2',round(score(d,['height'],TR),3),'same origin overlap',len(over),'overlap score',round(score(d.loc[over],['height'],TR),3),'height rho',spearmanr(d.loc[over].height,N.loc[over].height).statistic,'variance',q)
 return d
clean=S[~S.origin.str.contains('effort unknown',case=False,na=False)&~(S.landscape_id.eq('Madre_Selva')&~S.panel_id.str.contains('pooled',na=False))]
go('as PR172',S,0)
go('known effort+pooled Madre Selva',clean,0)
go('known/pooled, n>=5',clean,5)
go('known/pooled, n>=10',clean,10)
