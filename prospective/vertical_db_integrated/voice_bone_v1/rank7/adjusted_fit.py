"""Multi-covariate extension of rank7.fit at 89df288. Keeps the parent observation model."""
from regions import *
def adjusted_fit(tr,te,design,prior=.18,rho=.02,check=False):
 assert not set(tr.f)&set(te.f)
 h=pd.concat([tr,te],ignore_index=True);n=len(tr)
 A=h.ac.to_numpy()
 s=tr.drop_duplicates('s')
 T=np.column_stack([((h[k]-s[k].mean())/s[k].std()).fillna(0) for k in ['lr','lb']])
 X=np.column_stack([T,T*A[:,None]])
 ids=pd.factorize(h.s)[0];pan=pd.factorize(h.p)[0]
 S=ids.max()+1;P=pan.max()+1
 C=design.loc[h.f].values
 J=7+C.shape[1]
 sd=np.r_[2.,2.,1.,1.,.65,.65,.4,np.full(C.shape[1],prior),np.full(S,1.25),np.full(P,.9)]
 B=g[layers].reindex(h.f).fillna(0).values
 B=(B-B.mean(1,keepdims=True))/.1
 L=np.arange(2.5,35,5);z=(L-17.5)/17.5
 cut=2
 y=tr.u.fillna(0).values;N=tr.n.fillna(0).values
 off=np.log(tr.r.values);k=1/rho-1
 def forward(v,m):
  r=X[:m]@v[2:6]+v[J+ids[:m]]
  scale=np.exp(C[:m]@v[7:J])
  tilt=v[A[:m]]+v[J+S+pan[:m]]+r*scale
  u=tilt[:,None]*z+v[6]*B[:m]
  e=np.exp(u-u.max(1,keepdims=True))
  lo=e[:,:cut].sum(1);hi=e[:,cut:].sum(1)
  eta=np.log((hi/(7-cut))/(lo/cut))
  return r,scale,e,lo,hi,eta
 def fn(v):
  r,scale,e,lo,hi,eta=forward(v,n)
  p=expit(eta+off);a=np.maximum(k*p,1e-11);b=np.maximum(k*(1-p),1e-11)
  ll=(betaln(a+y,b+N-y)-betaln(a,b)).sum()
  grad=k*p*(1-p)*(digamma(a+y)-digamma(a)-digamma(b+N-y)+digamma(b))
  # Limousin provides proportions only. Unit-weight fractional cross entropy.
  sub=N==0; q=tr.q.values[sub]
  ll+=np.sum(q*eta[sub]-np.logaddexp(0,eta[sub]))
  grad[sub]=q-p[sub]
  e[:,:cut]/=-lo[:,None];e[:,cut:]/=hi[:,None]
  w=grad*(e@z);ws=w*scale
  G=np.r_[np.bincount(A[:n],w,minlength=2),X[:n].T@ws,
      grad@np.sum(e*B[:n],axis=1),(ws*r)@C[:n],
      np.bincount(ids[:n],ws,minlength=S),
      np.bincount(pan[:n],w,minlength=P)]
  return .5*np.sum((v/sd)**2)-ll,v/sd**2-G
 init=np.zeros(len(sd))
 opt=minimize(fn,init,jac=True,method='L-BFGS-B',bounds=[(None,None)]*7+[(-.9,.9)]*(J-7)+[(None,None)]*(S+P),options={'ftol':1e-11,'maxiter':600})
 assert opt.success,opt.message
 v=opt.x
 r,sc,e,lo,hi,eta=forward(v,len(h))
 Q=e[n:]/e[n:].sum(1,keepdims=True)
 out=te[['f','p','method','s','both','q','n']].copy()
 out['pred']=expit(eta[n:]);out['rank']=r[n:];out['scale']=sc[n:]
 out['height']=Q@L
 for i in range(7):out['layer'+str(i)]=Q[:,i]
 assert np.allclose(Q.sum(1),1)
 assert np.allclose(out.pred,(Q[:,2:].sum(1)/5)/(Q[:,2:].sum(1)/5+Q[:,:2].sum(1)/2))
 if check:return fn,v
 return out,v[7:J]
