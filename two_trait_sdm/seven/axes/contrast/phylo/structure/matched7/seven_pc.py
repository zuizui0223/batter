"""Forest-held-out vertical allocation and conditional 3D scores."""
from balance import F,d,pca,metrics
from functools import lru_cache
from pathlib import Path
import numpy as np,pandas as pd,itertools,json
from scipy.optimize import minimize
from scipy.special import softmax,expit
from scipy.stats import spearmanr
Z=np.arange(2.5,35,5)

layers=['d'+str(i*5) for i in range(7)]
profiles=pd.read_csv('profiles.csv').query("scenario=='primary'")
triplefile='triples.csv' if Path('triples.csv').exists() else '../../../../../triples.csv'
triples=pd.read_csv(triplefile)
H=pd.read_csv('horizontal.csv').rename(columns={'forest':'f','species':'key'})
data=d.merge(profiles[['f']+layers],on='f',validate='many_to_one').merge(H[['f','key','H']],how='left',on=['f','key'],validate='many_to_one')
assert len(data)==77 and data.H.count()==36
@lru_cache(None)
def reference(fs):
 return metrics(train=list(fs)).set_index('f').G_d30
def scale(a,scenario):
 s=a.drop_duplicates('key')
 u=np.column_stack([s.digit,pca(a,s)[0][:,0],s.log_mass])
 v=a.drop_duplicates('f')
 c=reference(tuple(sorted(v.f))) if scenario not in ['raw','grid'] else (profiles.set_index('f').d30 if scenario=='raw' else F.set_index('f').p6)
 x=v.f.map(c)
 return dict(mu=u.mean(0),sd=u.std(0,ddof=1),base=x.mean(),spread=x.std(),c=c)
def design(a,b,s,model):
 u=np.column_stack([b.digit,pca(a,b)[0][:,0],b.log_mass])
 D,A,M=((u-s['mu'])/s['sd']).T
 z=(Z-17.5)/15
 p=b[layers].values
 B=(p-p.mean(axis=1,keepdims=True))/.1
 c=np.clip((b.f.map(s['c']).values-s['base'])/s['spread'],-2.5,2.5)
 terms=[np.ones(len(b)),D]
 if model!='digit':terms.append(A)
 if model not in ['digit','fixed']:terms.append(c)
 if model in ['integrated','mass','both','no_local']:terms.append(c*A)
 if model in ['both','wing_response']:terms.append(c*D)
 if model=='mass':terms.extend([M,c*M])
 X=np.stack(terms,1)[:,None,:]*z[None,:,None]
 if model not in ['digit','fixed','no_local']:X=np.concatenate([X,B[:,:,None]],axis=2)
 return X
# Relative net windows are observation scenarios, not reconstructed deployments.
windows={'BDFFP':(0,2.5,17,30),'Madre_Selva':(.5,2.5,12,20),'Mocoa':(0,3,10,20),'Paranapiacaba':(0,3,8,12),'Pinkaiti':(0,2.6,9,21),'RioDoce':(0,3,11,19.5),'Rio_Itaya':(0,10,10,35),'SaltoMorato':(0,4,8,20),'Paracou':(0,3,3,35)}
def window(a,b):return np.maximum(0,np.minimum(Z+2.5,b)-np.maximum(Z-2.5,a))/(b-a)
def W(d,mode):
 cut={'split5':5,'split15':15}.get(mode,10)
 def w(f):
  a,b,c,h=windows.get(f,(0,cut,cut,35)) if mode=='native' else (0,cut,cut,35)
  return [window(a,b),window(c,h)]
 return np.array([w(f) for f in d.f])
def fit(a,b,mode,model,penalty,scenario):
 assert not set(a.f)&set(b.f) or a is b
 s=scale(a,scenario)
 D=design(a,a,s,model)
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
 alloc=softmax(design(a,b,s,model)@r.x,axis=1)
 assert np.allclose(alloc.sum(1),1)
 U=(alloc[:,None,:]*W(b,mode)).sum(2)
 return U[:,1]/U.sum(1),alloc,dict(**s,beta=r.x.tolist())
def pairs(b):
 rows=[]
 for (f,p),v in b.groupby(['f','p']):
  v=v.sort_values('key')
  i,j=np.triu_indices(len(v),1)
  h=pd.DataFrame({'f':f,'p':p,'a':v.key.values[i],'b':v.key.values[j]})
  h['supported']=v.H.notna().values[i]&v.H.notna().values[j]
  for name in ['q','pred','height']:
   x=v[name].values
   h[name]=x[i]-x[j]
  for name in ['pred','total','r']:
   h[name+'_a']=v[name].values[i];h[name+'_b']=v[name].values[j]
  rows.append(h)
 return pd.concat(rows)
def evaluate(d,mode,model,penalty,scenario):
 one=[];dy=[];multi=[];profiles=[]
 for f in sorted(d.f.unique()):
  a=d[d.f!=f];b=d[d.f==f].copy()
  b['pred'],Q,_=fit(a,b,mode,model,penalty,scenario)
  b['height']=Q@Z
  profiles.append(pd.concat([b[['f','p','key','q','pred','height','H','total','r']].reset_index(drop=True),pd.DataFrame(Q,columns=['q'+str(i) for i in range(7)])],axis=1))
  for p,g in b.groupby('p'):
   t=pairs(g);v=t[abs(t.q)>1e-9]
   one.append([f,p,abs(g.q-g.pred).mean(),(v.q*v.pred>0).mean(),abs(abs(t.q)-abs(t.pred)).mean()])
  if f in ('SaltoMorato','Paranapiacaba'):
   h=triples.query("f==@f").set_index('key').loc[b.key]
   counts=h[['0','1','2']].values
   windows3=[(0,3),(4,7),(8,12)] if f=='Paranapiacaba' else [(0,4),(4,8),(8,20)]
   t=Q@np.array([window(*k) for k in windows3]).T
   for key,y,u in zip(b.key,counts/counts.sum(1,keepdims=True),t/t.sum(1,keepdims=True)):
    multi.append([f,key,*y,*u,abs(y-u).sum()/2,abs(y-1/3).sum()/2])
 for f,g in itertools.combinations(sorted(d.f.unique()),2):
  b=d[d.f.isin([f,g])].copy()
  if len(set(b[b.f==f].key)&set(b[b.f==g].key))<2:continue
  a=d[~d.f.isin([f,g])]
  b['pred'],Q,_=fit(a,b,mode,model,penalty,scenario)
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

def summary(a,e,b,p):
 h=aggregate(e)
 j=aggregate(e[e.stable==1])
 one=a.groupby('f').mean(numeric_only=True)
 return dict(forests=len(one),records=len(p),taxa=p.key.nunique(),edges=len(h),stable_edges=len(j),comparisons=len(e),stable_comparisons=int(e.stable.sum()),dyads=len(e[['a','b']].drop_duplicates()),**one.mean(),**h[['stable','conserved','same_height_order','correct_both','rev_hit','stable_hit','both_stable']].mean(),all_error=h.error.mean(),all_change=h.change.mean(),**j[['change','magnitude','error','direction']].mean(),tv3=b.groupby('f').tv.mean().mean(),uniform=b.groupby('f').uniform_tv.mean().mean())
def subset(a,e,b,p,which):
 if which=='mapped':
  p=p[p.H.notna()]
  e=e[e.supported1&e.supported2]
  b=b.merge(p[['f','key']].drop_duplicates())
  rows=[]
  for (f,k),v in p.groupby(['f','p']):
   if len(v)<2:continue
   u=pairs(v.assign(total=v.total,r=v.r));r=u[abs(u.q)>1e-9]
   rows.append([f,k,abs(v.q-v.pred).mean(),(r.q*r.pred>0).mean(),abs(abs(u.q)-abs(u.pred)).mean()])
  a=pd.DataFrame(rows,columns='f p mae rank gap_mae'.split())
 elif which=='omit_common':
  e=e[~((e.a=='artibeus_lituratus')&(e.b=='carollia_perspicillata'))]
 return summary(a,e,b,p)
def cube():
 rows=[]
 for f in sorted(data.f.unique()):
  a=data[data.f!=f]
  # Include all species with measured traits, even those not recorded at the test site.
  b=data.drop_duplicates('key')[['key','digit','log_band','log_pf','log_dur','log_mass']].copy()
  b['f']=f
  b=b.merge(profiles[['f']+layers],on='f').merge(H[['f','key','H']],on=['f','key'],how='left')
  b['upper'],alloc,_=fit(a,b,'split10','integrated',.1,'main')
  for j in range(7):
   b['share'+str(j)]=alloc[:,j]
   b['score'+str(j)]=alloc[:,j]*b.H
  assert np.allclose(b.filter(regex='^score').sum(axis=1,min_count=7),b.H,equal_nan=True)
  rows.append(b.drop(columns=layers+['digit','log_band','log_pf','log_dur','log_mass']))
 result=pd.concat(rows)
 result.to_csv('pc7_cube.csv',index=False)
 print('cube:',len(result),result.H.count(),flush=True)
if __name__=='__main__':
 cube()
 out=[];saved=[[],[],[],[]]
 for sc,mode,n,pen in [('main','split10',5,.1),('grid','split10',5,.1),('raw','split10',5,.1),('native','native',5,.1),('split5','split5',5,.1),('split15','split15',5,.1),('n10','split10',10,.1),('ridge','split10',5,.5)]:
  x=data[data.total>=n].copy()
  x=x[x.groupby(['f','p']).key.transform('size')>=2]
  if sc=='grid':x[layers]=x[['p'+str(i) for i in range(7)]].values if 'p0' in x else F.set_index('f').loc[x.f,['p'+str(i) for i in range(7)]].values
  for model in (['digit','fixed','shared','integrated','wing_response','both','mass','no_local'] if sc=='main' else ['fixed','shared','integrated']):
   a,e,b,p=evaluate(x,mode,model,pen,sc)
   for which in (['all','mapped','omit_common'] if sc=='main' else ['all']):
    out.append(dict(scenario=sc,model=model,subset=which,**subset(a,e,b,p,which)))
   if sc=='main':
    for save,v in zip(saved,[a,e,b,p]):save.append(v.assign(model=model))
    print(model,flush=True)
    if model=='integrated':
     assert np.allclose(p.merge(pd.read_csv('pc7_cube.csv'),on=['f','key'])['upper'],p.pred)
     e.to_csv('pc7_dyads.csv',index=False)
   if sc=='main' and model=='no_local':
    for name,l in zip(['forest','links','three','held'],saved):
     o=pd.concat(l)
     if name=='links':o=o[o.stable==1].groupby(['model','f1','f2','p1','p2']).mean(numeric_only=True).groupby(level=[0,1,2]).mean().reset_index()
     if name=='held':o=o[o.model=='integrated']
     o.to_csv('pc7_'+name+'.csv',index=False)
   pd.DataFrame(out).to_csv('pc7_tests.csv',index=False)

