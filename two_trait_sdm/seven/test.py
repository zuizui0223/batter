"""Forest-blocked seven-bin model, Python 3.12, run in this folder."""
import numpy as np,pandas as pd,itertools,json
from scipy.optimize import minimize
from scipy.special import softmax,expit
from scipy.stats import spearmanr
Z=np.arange(2.5,35,5)
P=['p'+str(i) for i in range(7)]
T=['digit','band']
F=pd.read_csv('forests.csv')
def sample(n):
 a=pd.read_csv('input.csv').query("total>=@n").merge(F[['f']+P],on='f',validate='many_to_one')
 return a[a.groupby(['f','p']).key.transform('size')>=2].reset_index(drop=True)
def center(p):return (p@Z)/p.sum(1)
def scale(a):
 t=a.drop_duplicates('key')[T]
 c=center(a.drop_duplicates('f')[P].values)
 return dict(mu=t.mean().tolist(),sd=t.std().tolist(),base=c.mean(),spread=c.std(ddof=1),limits=[c.min(),c.max()])
def design(t,p,s,model):
 x=(t-s['mu'])/s['sd']
 z=(Z-17.5)/15
 m=np.column_stack([np.ones(len(t)),x])
 D=m[:,None,:]*z[None,:,None]
 if model=='fixed':return D
 c=np.clip((center(p)-s['base'])/s['spread'],-2.5,2.5)
 # Seven local densities and forest centroid. No prior bat scores.
 B=(p-p.mean(axis=1,keepdims=True))/.1
 e=np.stack([c[:,None]*z,B],axis=2)
 if model=='shared':return np.concatenate([D,e],axis=2)
 return np.concatenate([D,e,e[:,:,0,None]*x[:,None,:],e[:,:,1,None]*x[:,None,:]],axis=2)
# Relative net windows are observation scenarios, not reconstructed deployments.
windows={'BDFFP':(0,2.5,17,30),'Madre_Selva':(.5,2.5,12,20),'Mocoa':(0,3,10,20),'Paranapiacaba':(0,3,8,12),'Pinkaiti':(0,2.6,9,21),'RioDoce':(0,3,11,19.5),'Rio_Itaya':(0,10,10,35),'SaltoMorato':(0,4,8,20),'Paracou':(0,3,3,35)}
def window(a,b):return np.maximum(0,np.minimum(Z+2.5,b)-np.maximum(Z-2.5,a))/(b-a)
def W(d,mode):
 cut={'split5':5,'split15':15}.get(mode,10)
 def w(f):
  a,b,c,h=windows.get(f,(0,cut,cut,35)) if mode=='native' else (0,cut,cut,35)
  return [window(a,b),window(c,h)]
 return np.array([w(f) for f in d.f])
def fit(a,b,mode,model,penalty):
 assert not set(a.f)&set(b.f) or a is b
 s=scale(a)
 D=design(a[T].values,a[P].values,s,model)
 w=W(a,mode)
 wt=(1/a.groupby(['f','p']).q.transform('size')/a.groupby('f').p.transform('nunique')).values
 y=a.q.values
 def objective(v):
  R=np.exp(np.clip(D@v,-100,100))[:,None,:]*w
  U=R.sum(2)
  logit=np.log(U[:,1]/U[:,0])
  grad=np.einsum('ij,ijk->ik',np.diff(R/U[:,:,None],axis=1)[:,0,:],D)
  return wt@(np.logaddexp(0,logit)-y*logit)+.5*penalty*(v@v),grad.T@(wt*(expit(logit)-y))+penalty*v
 r=minimize(objective,np.zeros(D.shape[2]),jac=True,method='BFGS',options={'gtol':1e-7})
 assert np.linalg.norm(r.jac)<1e-5
 alloc=softmax(design(b[T].values,b[P].values,s,model)@r.x,axis=1)
 assert np.allclose(alloc.sum(1),1)
 U=(alloc[:,None,:]*W(b,mode)).sum(2)
 return U[:,1]/U.sum(1),alloc,dict(**s,beta=r.x.tolist())
def pairs(b):
 rows=[]
 for (f,p),v in b.groupby(['f','p']):
  v=v.sort_values('key')
  i,j=np.triu_indices(len(v),1)
  h=pd.DataFrame({'f':f,'p':p,'a':v.key.values[i],'b':v.key.values[j]})
  for name in ['q','pred','height']:
   x=v[name].values
   h[name]=x[i]-x[j]
  rows.append(h)
 return pd.concat(rows)
def evaluate(d,mode,model,penalty):
 one=[];dy=[];multi=[];profiles=[]
 for f in sorted(d.f.unique()):
  a=d[d.f!=f];b=d[d.f==f].copy()
  b['pred'],Q,_=fit(a,b,mode,model,penalty)
  b['height']=Q@Z
  profiles.append(pd.concat([b[['f','p','key','q','pred','height']].reset_index(drop=True),pd.DataFrame(Q,columns=['q'+str(i) for i in range(7)])],axis=1))
  for p,g in b.groupby('p'):
   t=pairs(g);v=t[abs(t.q)>1e-9]
   one.append([f,p,abs(g.q-g.pred).mean(),(v.q*v.pred>0).mean(),abs(abs(t.q)-abs(t.pred)).mean()])
  if f in ('SaltoMorato','Paranapiacaba'):
   h=pd.read_csv('triples.csv').query("f==@f").set_index('key').loc[b.key]
   counts=h[['0','1','2']].values
   windows3=[(0,3),(4,7),(8,12)] if f=='Paranapiacaba' else [(0,4),(4,8),(8,20)]
   t=Q@np.array([window(*k) for k in windows3]).T
   for key,y,u in zip(b.key,counts/counts.sum(1,keepdims=True),t/t.sum(1,keepdims=True)):
    multi.append([f,key,*y,*u,abs(y-u).sum()/2,abs(y-1/3).sum()/2])
 for f,g in itertools.combinations(sorted(d.f.unique()),2):
  b=d[d.f.isin([f,g])].copy()
  if len(set(b[b.f==f].key)&set(b[b.f==g].key))<2:continue
  a=d[~d.f.isin([f,g])]
  b['pred'],Q,_=fit(a,b,mode,model,penalty)
  b['height']=Q@Z
  u=pairs(b)
  e=u[u.f==f].merge(u[u.f==g],on=['a','b'],suffixes=['1','2'])
  dy.append(e)
 e=pd.concat(dy,ignore_index=True)
 v=e.q1*e.q2
 e['stable']=np.where(abs(v)<1e-10,np.nan,(v>0)*1.)
 e['conserved']=(e.pred1*e.pred2>0)*1.
 e['same_height_order']=(e.height1*e.height2>0)*1.
 e['correct_both']=((e.pred1*e.q1>0)&(e.pred2*e.q2>0))*1.
 e['delta']=abs(e.q2)-abs(e.q1)
 e['estimate']=abs(e.pred2)-abs(e.pred1)
 e['error']=abs(e.delta-e.estimate)
 e['change']=abs(e.delta);e['magnitude']=abs(e.estimate)
 e['direction']=np.where(abs(e.delta)<1e-10,np.nan,np.where(abs(e.estimate)<1e-10,.5,(e.delta*e.estimate>0)*1.))
 e['rev_hit']=np.where(e.stable==0,1-e.conserved,np.nan)
 e['stable_hit']=np.where(e.stable==1,e.conserved,np.nan)
 e['both_stable']=np.where(e.stable==1,e.correct_both,np.nan)
 e.loc[e.stable.isna(),['conserved','same_height_order','correct_both']]=np.nan
 return (pd.DataFrame(one,columns='f p mae rank gap_mae'.split()),e,pd.DataFrame(multi,columns='f key L M U predL predM predU tv uniform_tv'.split()),pd.concat(profiles))
def aggregate(e):
 return e.groupby(['f1','f2','p1','p2']).mean(numeric_only=True).groupby(level=[0,1]).mean()
if __name__=='__main__':
 out=[];A=[];B=[];C=[];D=[]
 for mode,n,penalty in [('split10',5,.1),('native',5,.1),('split5',5,.1),('split15',5,.1),('split10',10,.1),('split10',5,.5)]:
  d=sample(n)
  for model in ['fixed','shared','joint']:
   a,e,b,p=evaluate(d,mode,model,penalty)
   if mode=='split10' and n==5 and penalty==.1:
    for acc,obj in zip([A,B,C,D],[a,e,b,p]):acc.append(obj.assign(model=model))
   h=aggregate(e);j=aggregate(e[e.stable==1])
   row=dict(mode=mode,n=n,penalty=penalty,model=model,forests=d.f.nunique(),rows=len(d),taxa=d.key.nunique(),edges=len(h),stable_edges=len(j),**a.groupby('f').mean(numeric_only=True).mean(),**h[['stable','conserved','same_height_order','correct_both','rev_hit','stable_hit','both_stable']].mean(),all_error=h.error.mean(),all_change=h.change.mean(),**j[['change','magnitude','error','direction']].mean(),tv3=b.groupby('f').tv.mean().mean())
   out.append(row)
   print(mode,n,penalty,model,round(row['mae'],4),round(row['error'],4),flush=True)
 pd.DataFrame(out).to_csv('tests.csv',index=False)
 for name,acc in zip(['forest','pair','three','held'],[A,B,C,D]):pd.concat(acc).to_csv(name+'.csv',index=False)
 d=sample(5)
 json.dump({m:fit(d,d,'split10',m,.1)[2] for m in ['fixed','shared','joint']},open('parameters.json','w'),indent=2)
