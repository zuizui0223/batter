import numpy as np,pandas as pd
from scipy.stats import t
from scipy.linalg import orth
q=pd.read_csv('design.csv')
p=pd.read_csv('null_profiles.csv')
draw=np.load('draws.npz')
out=[];deletes=[]
def run(label,metric='run10',rad=5):
 h=p[(p.metric==metric)&(p.radius==rad)].copy()
 v=q[q.same==1].merge(h,on='f')
 trait='duration' if label.endswith('log') else 'range'
 y='change' if label.startswith('change') else 'gap'
 if 'fruit' in label:v=v[v.fruit==1]
 if label=='nets':v=v[v.method=='capture']
 if label=='trim':v=v[v.range<=1]
 if label=='support':v=v[v.informative>=100]
 if label.endswith(('env','matched')):v=v.dropna(subset=['resource15'])
 v=v.dropna(subset=[y]);v=v[v.groupby('pair').pair.transform('size')>=2].copy()
 if len(v.f.unique())<5:return
 if label=='within':v['excess']*=v.shots/v.informative
 ids=sorted(v.f.unique())
 H=h.set_index('f').loc[ids]
 E=v.groupby('f').excess.first().values
 sd=E.std(ddof=1)
 a=v[[trait,'wing.1','freq','size','kin.1','overlap']].values
 u=v.amount.values[:,None]
 ctrl=[a*u] if label!='fruit_previous' else []
 if label.endswith('env'):ctrl.extend([a[:,:1]*v[[c]].values for c in ['resource15','rh99_5km']])
 if label=='expected':ctrl=[a*v.expected.values[:,None]]
 X=np.column_stack(ctrl+[pd.get_dummies(v.panel,dtype=float).values])
 Y=v[y].values
 g=pd.factorize(v.pair)[0]
 def dm(x,j):
  n=np.bincount(j);w=np.zeros((len(n),x.shape[1]))
  np.add.at(w,j,x)
  return (x-w[j]/n[j,None])/np.sqrt(n[j,None])
 def partial(mask):
  Z=a[mask]*v.excess.values[mask,None]
  A=dm(np.c_[Y[mask],Z,X[mask]],g[mask])
  z=A[:,1]-A[:,2:]@np.linalg.lstsq(A[:,2:],A[:,1],rcond=1e-9)[0]
  return z@A[:,0]/(z@z) if z@z>1e-13 else np.nan
 beta=partial(np.ones(len(v),bool))
 jack=np.array([partial(v.f.values!=f) for f in ids])
 ci=t.ppf(.975,len(ids)-1)*np.sqrt(len(ids)-1)*jack.std()
 sp=sorted(set(v.a)|set(v.b))
 js=[partial((v.a.values!=i)&(v.b.values!=i)) for i in sp]
 Z=(np.eye(len(ids))[pd.Index(ids).get_indexer(v.f)][:,:,None]*a[:,None,:]).reshape(len(v),-1)
 B=orth(dm(X,g),rcond=1e-9)
 M=dm(np.c_[Y,Z],g);M-=B@(B.T@M)
 yy=M[:,0]@M[:,0]
 F=M[:,1:].reshape(len(v),len(ids),-1)
 cross=(M[:,0]@M[:,1:]).reshape(len(ids),-1)
 gram=(M[:,1:].T@M[:,1:]).reshape(len(ids),6,len(ids),6)
 def stats(L):
  mat=np.einsum('bi,iajc,bj->bac',L,gram,L,optimize=True)
  cov=L@cross
  w=(np.linalg.pinv(mat[:,1:,1:],rcond=1e-11)@mat[:,1:,:1])[:,:,0]
  x2=mat[:,0,0]-(mat[:,0,1:]*w).sum(1)
  xy=cov[:,0]-(cov[:,1:]*w).sum(1)
  return xy/np.sqrt(x2*yy),xy/x2
 L=np.column_stack([draw[f'{rad}_{f}_{metric}'] for f in ids])
 if label=='within':L*=np.array(H.shots/H.informative)
 rr,bb=stats(np.vstack([E,L]))
 if not np.isclose(bb[0],beta,rtol=1e-5) or not np.isfinite(rr).all():print("UNSTABLE",label,metric,beta,bb[0],len(ids),len(v),flush=True);return
 prob=(1+(abs(rr[1:])>=abs(rr[0])-1e-12).sum())/len(rr)
 mult=100*sd*(1 if trait=='duration' else .1)
 perm=np.random.default_rng(20270103).permuted(np.tile(E,(9999,1)),axis=1)
 rp,_=stats(perm)
 fp=(1+np.sum(abs(rp)>=abs(rr[0])-1e-12))/10000
 out.append([fp,label,metric,rad,len(ids),len(sp),v.pair.nunique(),len(v),H.shots.sum(),H.informative.sum(),sd,beta*mult,(beta-ci)*mult,(beta+ci)*mult,rr[0],prob,min(jack)*mult,max(jack)*mult,min(js)*mult,max(js)*mult])
 deletes.extend([[label,metric,rad,i,b*mult] for i,b in zip(ids,jack)])

for label in ['fruit','fruit_previous','fruit_matched','fruit_env','fruit_log','change_fruit','change_fruit_env','same']:
 run(label,'adj')
run('fruit','adj',2)
run('fruit','run10')
run('same','run10')
o=pd.DataFrame(out,columns='forest_shuffle label metric radius forests species pairs rows shots informative sd effect lo hi semipartial_r p_order fmin fmax smin smax'.split())
o.to_csv('additional.csv',index=False)
print(o[['label','metric','radius','pairs','effect','lo','hi','p_order','forest_shuffle']].round(4))
