"""python3 after_null.py : how often would shuffled foods (shuffle / tree) predict a held-out forest as well as the real food? (added after the result)"""
from data import *
cs=pd.read_csv('results/species.csv').set_index('key'); d=H[H.key.isin(cs.index)].reset_index(drop=True); fi=pd.factorize(d.landscape_id)[0]; si,sk=pd.factorize(d.key); y=d.y.to_numpy(float); v=d.v.to_numpy(float); F=fd.food[sk].values; P_=[]
Cc=np.column_stack([cs.temp[sk].values,cs.rain[sk].values]); Cc=(Cc-Cc.mean(0))/Cc.std(0)
for f in range(fi.max()+1):
    m=fi!=f; q=M.fit(y[m],v[m],pd.factorize(fi[m])[0],pd.factorize(si[m])[0])[0]; V=q[0]*(fi[m][:,None]==fi[m])+q[1]*(si[m][:,None]==si[m])+np.diag(q[2]+v[m]); W=np.linalg.inv(V); i=np.where(~m)[0]
    if len(i)<3: continue
    w=1/(v[i]+.5); w=w/w.sum(); P_.append((np.where(m)[0],i,W,w,y[i]-(w*y[i]).sum()))
def gain(X_,per=False):
    a=[];b=[]
    for m,i,W,w,yy in P_: X=np.column_stack([np.ones(len(m)),X_[si[m]]]); be=np.linalg.solve(X.T@W@X,X.T@W@y[m]); p=X_[si[i]]@be[1:] if X_.ndim>1 else X_[si[i]]*be[1]; p=p-(w*p).sum(); a.append((w*yy**2).sum()); b.append((w*(yy-p)**2).sum())
    a,b=np.array(a),np.array(b); return (a,b) if per else 1-b.sum()/a.sum()
o=gain(F); sh,bm=nulls(F,list(sk),1999); S1=np.array([gain(z) for z in sh]); S2=np.array([gain(z) for z in bm]); oc=gain(Cc)
print(f'food {o:.3f}; shuffled mean {S1.mean():.3f}, 95% {np.quantile(S1,.95):.3f}, P {(1+(S1>=o).sum())/2000:.4f}; tree mean {S2.mean():.3f}, 95% {np.quantile(S2,.95):.3f}, P {(1+(S2>=o).sum())/2000:.4f}; climate {oc:.3f}')
g=np.random.default_rng(1); p2=[g.permutation(len(sk)) for _ in range(1999)]; S3=np.array([gain(Cc[q]) for q in p2]); print(f'climate against shuffled climate: 95% {np.quantile(S3,.95):.3f}, P {(1+(S3>=oc).sum())/2000:.4f}')
a,b=gain(F,True); _,k=gain(Cc,True); n=len(a); J=np.array([(np.delete(k,i).sum()-np.delete(b,i).sum())/np.delete(a,i).sum() for i in range(n)]); D=(k.sum()-b.sum())/a.sum(); se=np.sqrt((n-1)/n*((J-J.mean())**2).sum()); print(f'food minus climate {D:.3f} [{D-2.07*se:.3f},{D+2.07*se:.3f}] over {n} forests, food better in {(b<k).sum()}')
