"""Nested seven-bin forecasts. Run from seven using python axes/predict.py."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
import test as layer
import numpy as np,pandas as pd
from itertools import combinations
out=Path('axes')
original=layer.design
def design(t,p,s,model):
 X=original(t,p,s,'joint')
 idx={'digit':[0,1],'band':[0,2],'fixed':[0,1,2],'shared':[0,1,2,3,4],
      'band_env':[0,1,2,3,4,6,8],'digit_env':[0,1,2,3,4,5,7],'both':list(range(9))}
 return X[:,:,idx[model]]
layer.design=design
def frame(case):
 d=layer.sample(10 if case=='n10' else 5)
 if case=='omit':d=d[d.key!='saccopteryx_bilineata']
 if case=='phyllo':
  fam=pd.read_csv('axes/family.csv')
  d=d[d.key.isin(fam.query("family=='Phyllostomidae'").key)]
 return d[d.groupby(['f','p']).key.transform('size')>=2].reset_index(drop=True)
def scores(g):
 i,j=np.triu_indices(len(g),1)
 x=g.q.values;y=g.pred.values
 a=x[i]-x[j];b=y[i]-y[j];k=abs(a)>1e-9
 return np.mean(abs(x-y)),np.mean((a[k]*b[k])>0) if k.any() else np.nan,np.mean(abs(abs(a)-abs(b)))
if __name__=='__main__':
 rows=[];preds=[];pairs=[]
 for case in ['main','omit','phyllo','n10','native','ridge']:
  d=frame(case); window='native' if case=='native' else 'split10'
  print(case,len(d),d.f.nunique(),d.key.nunique(),flush=True)
  for model in ['digit','band','fixed','shared','band_env','digit_env','both']:
   for f in d.f.unique():
    a=d[d.f!=f];b=d[d.f==f].copy()
    b['pred']=layer.fit(a,b,window,model,.5 if case=='ridge' else .1)[0]
    for p,g in b.groupby('p'):
     rows.append([case,model,f,p,len(g),*scores(g)])
    if case=='main':preds.append(b[['f','p','key','q','pred']].assign(model=model))
   if case not in ('main','omit') or model in ('digit','band'):continue
   for f,g in combinations(sorted(d.f.unique()),2):
    keep=d.f.isin([f,g]);b=d[keep].copy()
    if len(set(b[b.f==f].key)&set(b[b.f==g].key))<2:continue
    b['pred'],Q,_=layer.fit(d[~keep],b,window,model,.1)
    b['height']=Q@layer.Z
    v=layer.pairs(b)
    z=v[v.f==f].merge(v[v.f==g],on=['a','b'],suffixes=['1','2'])
    # signed changes of species contrasts, removing shifts on the share scale
    for (p1,p2),h in z.groupby(['p1','p2']):
     delta=h.q2-h.q1;est=h.pred2-h.pred1
     ok=(h.q1*h.q2)>1e-10
     gap=(abs(h.q2)-abs(h.q1))[ok];pg=(abs(h.pred2)-abs(h.pred1))[ok]
     pairs.append([case,model,f,g,p1,p2,abs(delta-est).mean(),abs(delta).mean(),abs(est).mean(),abs(gap-pg).mean(),abs(pg).mean(),abs(gap).mean()])
 r=pd.DataFrame(rows,columns='case model f p n mae order gap_mae'.split())
 r.to_csv(out/'panels.csv',index=False)
 pd.concat(preds).to_csv(out/'forecasts.csv',index=False)
 t=r.groupby(['case','model','f'])[['mae','order','gap_mae']].mean()
 t.groupby(level=[0,1]).mean().to_csv(out/'transfer.csv')
 z=pd.DataFrame(pairs,columns='case model f g p1 p2 contrast_error contrast_change contrast_fit stable_error stable_fit stable_change'.split())
 z.groupby(['case','model','f','g']).mean(numeric_only=True).groupby(level=[0,1]).mean().to_csv(out/'pairs.csv')
 prev=pd.read_csv('tests.csv').iloc[:3]
 for m,i in [('fixed',0),('shared',1),('both',2)]:
  assert np.isclose(t.loc[('main',m)].mae.mean(),prev.mae.iloc[i])
 rng=np.random.default_rng(231223)
 items=[]
 for case,v in t.reset_index().groupby('case'):
  for metric in ['mae','order','gap_mae']:
   a=v.pivot(index='f',columns='model',values=metric)
   for ref,alt in [('band','fixed'),('digit','fixed'),('shared','band_env'),('shared','digit_env'),('digit_env','both'),('fixed','band_env')]:
    diff=((a[ref]-a[alt])*(-1 if metric=='order' else 1)).dropna().values
    items.append([case,metric,ref,alt,len(diff),sum(diff>1e-9),diff.mean(),*np.quantile(rng.choice(diff,(10000,len(diff))).mean(1),[.025,.975])])
 pd.DataFrame(items,columns='case metric ref alt forests wins gain lo hi'.split()).to_csv(out/'gains.csv',index=False)

