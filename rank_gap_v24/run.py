"""Retrospective v24. python run.py path/to/integrated_v24.sqlite"""
import sqlite3,sys,itertools as it
import numpy as np,pandas as pd
from scipy.stats import binomtest
c=sqlite3.connect('file:'+sys.argv[1]+'?mode=ro',uri=True)
def sql(q):return pd.read_sql(q,c)
raw=sql("""select landscape_id f,method m,panel_id p,concept_key s,taxon_key t,concept_rule rule,layer_rank z,count n,effort e
from int_default_frame_v9 where tier='A'""")
assert raw.f.nunique()==31 and len(raw)==1554
env=sql("""select landscape_id f, max(canopy_m) canopy,max(wood_fraction) wood,max(foliage_centroid_m) centroid,max(low_0_10_fraction) low,max(pavd_integral) pavd from forest_environment_sources group by 1""").set_index('f')
def prep(d,n,mode):
 d=d.copy()
 if mode=='literal':d.s=d.t
 if mode=='mdd':d=d[d.rule.str.startswith('mdd',na=False)]
 if mode=='pooled':d=d[(d.f!='Madre_Selva')|(d.p=='pooled')]
 d=d[d.s.str.fullmatch('[a-z]+_[a-z]+',na=False)&~d.s.str.endswith(('_sp','_spp'),na=False)]
 k=['m','f','p','s']
 d=d[~d.duplicated(k+['z'],False)]
 a=d.pivot(index=k,columns='z',values=['n','e']).dropna()
 l,u,el,eu=[a[x,z] for x,z in [('n',0),('n',1),('e',0),('e',1)]]
 assert (el.gt(0)&eu.gt(0)&l.ge(0)&u.ge(0)).all()
 q=(u/eu)/(u/eu+l/el)
 log=np.log((u+.5)/(l+.5)*el/eu)
 return pd.DataFrame(dict(q=q,y=log,n=l+u,u=u,r=eu/el))[l+u>=n].reset_index()
def panel(a,b):
 t=sorted(set(a.index)&set(b.index))
 if len(t)<2:return
 i,j=np.triu_indices(len(t),1)
 x,y=[d.loc[t,['q','y']].values for d in (a,b)]
 A,B=x[i]-x[j],y[i]-y[j]
 keep=(abs(A[:,0])>1e-10)&(abs(B[:,0])>1e-10)
 ok=keep&(A[:,0]*B[:,0]>0)
 def avg(v,k):return v[k].mean() if k.any() else np.nan
 g=abs(B)-abs(A)
 return dict(shared=len(t),pairs=len(i),untied=sum(keep),stable=sum(ok),agreement=avg(ok,keep),abs_pp=100*abs(g[:,0]).mean(),stable_abs_pp=100*avg(abs(g[:,0]),ok),delta=100*avg(g[:,0],ok),all_delta=100*g[:,0].mean(),log_delta=avg(g[:,1],ok),before=100*avg(abs(A[:,0]),ok),after=100*avg(abs(B[:,0]),ok))
def comparisons(d,site=False):
 out=[]
 for m,h in d.groupby('m'):
  panels={(f,p):a.set_index('s') for (f,p),a in h.groupby(['f','p'])}
  for (f,p),(g,q) in it.combinations(panels,2):
   if (f==g)!=site:continue
   z=panel(panels[f,p],panels[g,q])
   if z:out.append(dict(m=m,f=f,g=g,p=p,q=q,**z))
 return pd.DataFrame(out)
rng=np.random.default_rng(231224)
summary=[];results=[]
def test(h,mode):
 for name in env:
  e=env[name].dropna()
  a=h[h.f.isin(e.index)&h.g.isin(e.index)].dropna(subset=['delta'])
  if len(a)<3:continue
  keys=sorted(set(a.f)|set(a.g))
  x=e.loc[keys].values
  x=(x-x.mean())/x.std(ddof=1)
  i,j=map(lambda s:np.array([keys.index(v) for v in s]),[a.f,a.g])
  dx=x[j]-x[i]
  y=a.delta.values
  def beta(d,v):return d@v/(d@d) if d@d>1e-12 else np.nan
  b=beta(dx,y)
  loo=[]
  for k in range(len(x)):
   w=(i!=k)&(j!=k)
   loo.append(beta(dx[w],y[w]))
  # Permute labels on whole forests. Use studentized-by-design alignment (cosine).
  xp=rng.permuted(np.tile(x,(9999,1)),axis=1)
  dp=xp[:,j]-xp[:,i]
  stat=lambda d:np.abs(d@y)/np.linalg.norm(d,axis=-1)
  p=(1+sum(stat(dp)>=stat(dx)-1e-10))/10000
  results.append(dict(mode=mode,env=name,forests=len(x),edges=len(y),pp_per_sd=b,p=p,loo_min=min(loo),loo_max=max(loo),influence=keys[np.argmax(abs(np.array(loo)-b))],log_per_sd=beta(dx,a.log_delta.values),unfiltered=beta(dx,a.all_delta.values)))
for mode,n in [('main',5),('strict10',10),('pooled',5),('literal',5),('mdd',5),('positive',1)]:
 d=prep(raw,n,mode)
 z=comparisons(d)
 h=z.groupby(['m','f','g'],as_index=False).mean(numeric_only=True)
 if mode=='main':
  z.to_csv('panels.csv',index=False)
  h.to_csv('edges.csv',index=False)
  r=raw.groupby(['m','f']).size().rename('cells').to_frame().join(d.groupby(['m','f']).size().rename('eligible')).fillna(0).reset_index()
  r['edges']=[sum((h.m==m)&((h.f==f)|(h.g==f))) for m,f in zip(r.m,r.f)]
  r.join(env,on='f').to_csv('coverage.csv',index=False)
 for m,v in h.groupby('m'):
  w=d[d.m==m]
  summary.append(dict(mode=mode,method=m,forests=w.f.nunique(),rows=len(w),taxa=w.s.nunique(),linked=len(set(v.f)|set(v.g)),edges=len(v),rank_edges=v.agreement.count(),stable_edges=v.delta.count(),**v[['agreement','abs_pp','stable_abs_pp']].mean()))
  if m=='capture':test(v,mode)
pd.DataFrame(summary).to_csv('summary.csv',index=False)
res=pd.DataFrame(results)
res['bonferroni5']=(5*res.p).clip(upper=1)
res.to_csv('environment.csv',index=False)
site=sql("""select site_key f,'acoustic' m,context p,concept_key s,layer_rel z,value n,effort e from int_validation_panel_v24 join int_validation_cell_v24 using(panel_key) where landscape='Belarus_E1' and layer_rel in (0,1)""")
for n in [5,10]:
 a=comparisons(prep(site,n,'main'),True)
 assert set(a.p)=={'closed canopy'} and set(a.q)=={'gap'}
 a.to_csv('belarus%d.csv'%n,index=False)
 print(n,a[['f','stable','before','after','delta','all_delta','log_delta']].round(3),a.delta.mean())

# Unknown common upper effort cancels in order within Tolima. Only report order.
r0=raw.copy()
assert set(r0.loc[r0.e.isna(),'f'])=={'Tolima'}
r0.e=r0.e.fillna(1)
z=comparisons(prep(r0,5,'main').query("m=='capture'"))
z.groupby(['f','g']).agreement.mean().to_csv('rank_only.csv')
print('order incl Tolima',z.groupby(['f','g']).agreement.mean().describe())
from scipy.optimize import minimize
from scipy.special import expit
from scipy.sparse import csr_matrix
# vectorized dyad -> panel -> forest means, recomputing ties and stable pairs at each draw
def simulate(d):
 d=d.reset_index(drop=True)
 ps={k:v.set_index('s')['index'] for k,v in d.reset_index().groupby(['f','p'])}
 rows=[];edges=[];labels=[]
 for a,b in it.combinations(ps,2):
  if a[0]==b[0]:continue
  s=sorted(set(ps[a].index)&set(ps[b].index))
  if len(s)<2:continue
  edge=(a[0],b[0])
  if edge not in edges:edges.append(edge)
  for i,j in it.combinations(s,2):rows.append([ps[a][i],ps[a][j],ps[b][i],ps[b][j],len(labels)])
  labels.append(edges.index(edge))
 i,j,k,l,h=np.array(rows).T
 mat=lambda ids:csr_matrix((np.ones(len(ids)),(ids,np.arange(len(ids)))))
 M,N=mat(h),mat(labels)
 def div(a,b):return np.divide(a,b,out=np.full_like(a,np.nan,dtype=float),where=b>0)
 def agg(v,w):
  a=div(M@(v*w),M@w.astype(float))
  return div(N@np.nan_to_num(a),N@np.isfinite(a).astype(float))
 dx=np.array([env.centroid.get(b,np.nan)-env.centroid.get(a,np.nan) for a,b in edges])[:,None]/env.centroid.std()
 def metric(q):
  A=q[i]-q[j];B=q[k]-q[l]
  valid=(abs(A)>1e-10)&(abs(B)>1e-10)
  ok=valid&(A*B>0)
  g=(abs(B)-abs(A))*100
  D=agg(g,ok)
  return np.array([np.nanmean(agg(ok,valid),0),np.nanmean(agg(abs(g),ok),0),np.nansum(D*dx,0)/np.nansum(np.isfinite(D)*dx**2,0)])
 obs=metric(d.q.values[:,None])[:,0]
 assert np.allclose(obs,[.6963753953531804,24.98613808662,4.09697895153])
 X=pd.get_dummies(pd.DataFrame({'species':d.s,'panel':d.f+'|'+d.p}),dtype=float).values
 u=d.u.values;n=d.n.values.astype(int);r=d.r.values
 def fit(b):
  a=X@b+np.log(r)
  return (n@np.logaddexp(0,a)-u@a+.5*.16*(b@b),X.T@(n*expit(a)-u)+.16*b)
 model=minimize(fit,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'maxiter':2000,'ftol':1e-12})
 assert model.success
 prob=expit(X@model.x+np.log(r))[:,None]
 out=[]
 for rho in [-1,0,.02,.05,.1,.15]:
  sims=[]
  for _ in range(20):
   if rho==-1:
    q=np.tile(d.q.values[:,None],(1,100))
    for ids in ps.values():q[ids]=rng.permuted(q[ids],axis=0)
   else:
    p=prob if rho==0 else rng.beta(prob*(1/rho-1),(1-prob)*(1/rho-1),size=(len(n),100))
    b=rng.binomial(n[:,None],p,size=(len(n),100))
    q=b/(b+(n[:,None]-b)*r[:,None])
   sims.append(metric(q))
  for name,v,t in zip(['rank','stable_abs_pp','centroid_slope'],np.hstack(sims),obs):
   out.append([rho,name,t,*np.quantile(v,[.025,.5,.975]),(1+sum(v>=t-1e-10))/(len(v)+1)])
 pd.DataFrame(out,columns=['rho_minus1_shuffle','metric','observed','lo','median','hi','upper_tail']).to_csv('null.csv',index=False)
simulate(prep(raw,5,'main').query("m=='capture'"))

