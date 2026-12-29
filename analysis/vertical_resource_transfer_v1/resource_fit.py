from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).parent
d=pd.read_csv(P/'height_counts.csv.gz')
# Balanced layer-specific rate; for Amazon top/bottom 2 traps have equal total effort; drop middle.
x=d[d.layer.isin(['upper','lower'])&d['rank'].eq('family')].copy()
# Each unit-family observed in >=1 layer; implicit zero other measured layer only, not a missing taxon.
u=x.groupby(['project','forest','unit','protocol','order','family','layer']).agg(count=('count','sum')).reset_index().pivot(index=['project','forest','unit','protocol','order','family'],columns='layer',values='count').fillna(0).reset_index()
u['n']=u.upper+u.lower;u=u[u.n>=5].copy();u['y']=u.upper/u.n;u['smoothed']=(u.upper+.5)/(u.n+1)
u.to_csv(P/'paired_family_units.csv.gz',index=False,compression={'method':'gzip','mtime':0})
a=u.groupby(['project','forest','order','family']).agg(nunits=('unit','nunique'),y=('y','mean'),smoothed=('smoothed','mean'),counts=('n','sum')).reset_index()
a.to_csv(P/'forest_family_profiles.csv',index=False)
# Primary source-holdout: train per-project means, same exact family and order. Compare same shared family support.
f=a.groupby(['project','order','family']).agg(y=('y','mean'),smoothed=('smoothed','mean'),forests=('forest','nunique'),counts=('counts','sum')).reset_index()
pred=[]
for p,t in f.groupby('project'):
 tr=f[f.project.ne(p)]
 for r in t.itertuples():
  fam=tr[tr.order.eq(r.order)&tr.family.eq(r.family)]
  o=tr[tr.order.eq(r.order)]
  if len(fam)==0 or len(o)==0:continue
  base=o.groupby('project').smoothed.mean().mean()
  # shrink family mean toward order-only mean with 2 pseudo projects
  fp=(fam.smoothed.sum()+2*base)/(len(fam)+2)
  for arm,z in [('order',base),('family',fp),('half',.5)]:
   pred.append([p,r.order,r.family,r.y,len(fam),arm,z,-r.y*np.log(z)-(1-r.y)*np.log1p(-z),(z-r.y)**2])
S=pd.DataFrame(pred,columns=['held_project','order','family','observed','training_projects','arm','prediction','logloss','brier'])
S.to_csv(P/'resource_held_predictions.csv',index=False)
m=S.groupby(['held_project','arm']).agg(families=('family','nunique'),loss=('logloss','mean'),brier=('brier','mean')).reset_index();m.to_csv(P/'resource_scores.csv',index=False)
print('paired family units',len(u),'unique families',u.family.nunique(),'projects',u.project.nunique(),'forest labels',u[['project','forest']].drop_duplicates().shape[0]);print(m.to_string(index=False))
print('project equal',m.groupby('arm').loss.mean().to_dict())
# Heterogeneity: matched same family across independent projects (median contrast).
var=f.groupby(['order','family']).agg(projects=('project','nunique'),min_upper=('y','min'),max_upper=('y','max')).reset_index()
var=var[var.projects>=2];var['range']=var.max_upper-var.min_upper
var.to_csv(P/'resource_family_heterogeneity.csv',index=False)
print('shared families',len(var),'median upper share range',var['range'].median(),'sign reversals',sum((var.min_upper<.5)&(var.max_upper>.5)))
