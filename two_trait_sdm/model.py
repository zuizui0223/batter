"""Run from analysis folder. python model.py DB SCORES FOREST_H"""
import sys,sqlite3,hashlib,itertools
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
def check(p,sha):
 assert hashlib.sha256(open(p,'rb').read()).hexdigest()==sha
def data(db,s,h):
 check(s,'391969d7f4dd1fa47bedbf55d42734159f77c0b8481d6c96d14f842ba0de454e')
 check(h,'6b14a8eb78d068d2628aa9ed7522b6c1f187fc0bbfb63b0e38522f2ced7ed380')
 t=pd.read_csv(s,usecols=['key','hdc','log_band','log_ratio_mix','family']).drop_duplicates()
 t=t[~t.hdc].dropna().rename(columns={'log_ratio_mix':'digit','log_band':'band'})
 assert t.key.is_unique
 c=sqlite3.connect('file:'+db+'?mode=ro',uri=True)
 a=pd.read_sql("""select landscape_id f,method m,panel_id p,coalesce(current_key,o.concept_key) as key,layer_rank z,count n,effort e
 from int_default_frame_v9 o left join int_species_current using(concept_key) where tier='A'""",c)
 assert len(a)==1554 and a.f.nunique()==31
 a.key=a.key.replace({'cnephaeus_serotinus':'eptesicus_serotinus','cnephaeus_nilssonii':'eptesicus_nilssonii'})
 a=a[(a.f!='Madre_Selva')|(a.p=='pooled')]
 k=['f','m','p','key']
 a=a[~a.duplicated(k+['z'],False)].dropna().pivot(index=k,columns='z',values=['n','e']).dropna()
 lo=a['n',0]/a['e',0];up=a['n',1]/a['e',1]
 z=pd.DataFrame(dict(q=up/(lo+up),total=a['n'].sum(axis=1),intensity=lo+up)).reset_index()
 H=pd.read_csv(h).rename(columns={'forest':'f','species':'key'})
 d=z.merge(t,on='key',validate='many_to_one').merge(H[['f','key','H']],how='left',validate='many_to_one')
 d.loc[d.m!='capture','H']=np.nan
 return d.sort_values(k).reset_index(drop=True)
models={'common':[],'digit_only':['digit'],'band_only':['band'],'joint':['digit','band']}
def fit(a,b,cols):
 # One unit per forest, equal panels, equal species within panel.
 w=1/a.groupby(['f','p']).q.transform('size')/a.groupby('f').p.transform('nunique')
 y=a.q.values
 mu=a.drop_duplicates('key')[cols].mean()
 sd=a.drop_duplicates('key')[cols].std()
 def design(d):return np.column_stack([np.ones(len(d)),((d[cols]-mu)/sd).values])
 X=design(a);w=w.values
 def fun(v):
  z=X@v
  return w@(np.logaddexp(0,z)-y*z)+.05*(v[1:]@v[1:]),X.T@(w*(expit(z)-y))+.1*np.r_[0,v[1:]]
 r=minimize(fun,np.zeros(X.shape[1]),jac=True,method='BFGS')
 assert r.success or np.linalg.norm(r.jac)<1e-4
 return expit(design(b)@r.x),r.x
def predict(d,novel):
 out=[]
 for f,b in d.groupby('f'):
  a=d[d.f!=f]
  for key,g in (b.groupby('key') if novel else [('all',b)]):
   x=a[a.key!=key] if novel else a
   assert f not in set(x.f) and (not novel or key not in set(x.key))
   v=g.copy()
   for model,cols in models.items():v[model]=fit(x,g,cols)[0]
   v['history']=g.key.map(x.groupby(['key','f']).q.mean().groupby('key').mean()).fillna(v.common)
   v['blend']=(v.history+v.joint)/2
   out.append(v)
 return pd.concat(out)
def order(y,s):
 i,j=np.triu_indices(len(y),1)
 a=y[i]-y[j];b=s[i]-s[j];k=abs(a)>1e-9
 return np.mean((1+np.sign(a[k])*np.sign(b[k]))/2) if k.any() else np.nan
def evaluate(o,setting):
 rows=[];spatial=[]
 for (m,f,p),v in o.groupby(['m','f','p']):
  for name in [*models,'history','blend']:
   y=v.q.values;s=v[name].values
   rows.append([setting,m,f,p,name,len(v),np.mean(abs(y-s)),np.nan if setting=='novel' else order(y,s)])
   if m!='capture' or setting!='main':continue
   b=v.dropna(subset=['H'])
   if len(b)<3:continue
   def mass(w,q):
    w=np.asarray(w)/np.sum(w)
    return np.column_stack([w*(1-q),w*q])
   obs=mass(b.intensity,b.q.values)
   for typ,w in [('H',b.H),('uniform',np.ones(len(b))),('known',b.intensity)]:
    pred=mass(w,b[name].values)
    assert np.isclose(pred.sum(),1)
    X=b[['digit','band']].values
    def gap(z):
     if np.min(z.sum(axis=0))<=0:return np.array([np.nan]*2)
     return np.diff((z/z.sum(axis=0)).T@X,axis=0)[0]
    spatial.append([f,p,name,typ,len(b),abs(pred-obs).sum()/2,*abs(gap(pred)-gap(obs))])
 return rows,spatial
if __name__=='__main__':
 d=data(*sys.argv[1:])
 rows=[];sp=[];pars=[]
 for mode,n in [('main',5),('novel',5),('n10',10),('n1',1),('family',5)]:
  for m,a in d[d.total>=n].groupby('m'):
   if mode=='family':a=a[a.family==('Phyllostomidae' if m=='capture' else 'Vespertilionidae')]
   a=a[a.groupby(['f','p']).key.transform('size')>=2]
   print(mode,m,len(a),a.key.nunique(),a.f.nunique())
   b=predict(a,mode=='novel')
   if mode=='main':
    b.to_csv(m+'.csv',index=False)
    pars.append([m,*fit(a,a,models['joint'])[1]])
   r,s=evaluate(b,mode);rows+=r;sp+=s
 pd.DataFrame(pars,columns=['method','intercept','digit','band']).to_csv('coeff.csv',index=False)
 z=pd.DataFrame(rows,columns='setting method forest panel model n mae order'.split())
 z.to_csv('panels_model.csv',index=False)
 u=z.groupby(['setting','method','model','forest'])[['mae','order']].mean()
 g=u.groupby(level=[0,1,2]).mean()
 print(g.loc['main'],g.loc['novel'])
 g.to_csv('performance.csv')
 h=pd.DataFrame(sp,columns='forest panel model weight n tv digit_error band_error'.split())
 h.to_csv('spatial.csv',index=False)
 print(h.groupby(['weight','model','forest'])[['tv','digit_error','band_error']].mean().groupby(level=[0,1]).mean())
 print(h.query("model=='joint' and weight=='H'"))
 rng=np.random.default_rng(20261223)
 ci=[]
 for (scenario,m),v in u.reset_index().groupby(['setting','method']):
  for metric in ['mae','order']:
   if scenario=='novel' and metric=='order':continue
   a=v.pivot(index='forest',columns='model',values=metric)
   for ref in ['common','digit_only','band_only','history']:
    diff=((a.joint-a[ref])*(1 if metric=='order' else -1)).dropna().values
    ci.append([scenario,m,metric,ref,len(diff),sum(diff>1e-10),diff.mean(),*np.quantile(rng.choice(diff,(10000,len(diff))).mean(1),[.025,.975])])
 pd.DataFrame(ci,columns='setting method metric reference forests wins gain lo hi'.split()).to_csv('gains.csv',index=False)
