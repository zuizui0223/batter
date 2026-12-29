"""python3 after.py : sensitivity added after the result"""
import re; src=open('run.py').read().split("A=table(N,")[0]; exec(src); O_=[]
def go(d,nm,axes=AX,by='genus',cols=TR,B=499):
    X=d[cols].values.astype(float); F=folds(d[by]); Lc=np.linalg.cholesky(cm.cov_of(np.array([back.get(k,k) for k in d.index]))+1e-6*np.eye(len(d))); g=np.random.default_rng(1); NX=[Lc@g.standard_normal(X.shape) for _ in range(B)]; r=dict(sample=nm,held=by,species=len(d),families=d.family.nunique())
    for ax in axes: Y,w=prep(d,ax); P,B0=cvpred(X,Y,F,w); o=r2(Y,P,B0,w); z=np.array([r2(Y,cvpred(q,Y,F,w)[0],B0,w) for q in NX]); r[ax]=o; r['P_'+ax]=(1+(z>=o).sum())/(B+1)
    O_.append(r); print({k:(round(float(v),3) if isinstance(v,(float,np.floating)) else v) for k,v in r.items()},flush=True)
go(N,'main'); go(N,'whole family left out',by='family'); go(N[N.forests>=2],'height from 2+ forests'); go(N[N.forests>=3],'height from 3+ forests')
P_=N[N.family=='Phyllostomidae']; go(P_,'Phyllostomidae only'); go(N[N.family!='Phyllostomidae'],'other families'); go(N,'without mass',cols=['finger','peak']); n2=N.copy(); n2['hw']=1.; go(n2,'equal weights',axes=dict(vertical=['height']))
for f in N.family.unique():
    q=N[N.family!=f]; X=q[TR].values.astype(float); F=folds(q.genus); print('without',f,len(q),{ax:round(r2(*(lambda Y,w:(Y,*cvpred(X,Y,F,w),w))(*prep(q,ax))),2) for ax in AX})
# how much does between-family difference carry?
for ax in AX:
    for nm,d in(('global',G),('three axes',N)):
        if ax=='vertical' and nm=='global': continue
        Y,w=prep(d,ax); m=np.array([[np.average(Y[(d.family==f).values,j],weights=w[(d.family==f).values]) for j in range(Y.shape[1])] for f in d.family]); print(nm,ax,'variance between families',round(1-(w[:,None]*(Y-m)**2).sum()/(w[:,None]*Y**2).sum(),2))
print('spread of climate: three-axes species / global',(N[CL].std()/G[CL].std()).round(2).to_dict()); pd.DataFrame(O_).to_csv('results/after.csv',index=False)
b=N[TR].apply(lambda x:(x-x.mean())/x.std()); Y,w=prep(N,'vertical'); Z=np.column_stack([np.ones(len(b)),b]); be=np.linalg.solve((Z*w[:,None]).T@Z,(Z*w[:,None]).T@Y[:,0]); print('direction (per SD)',dict(zip(['c']+TR,be.round(2))))
