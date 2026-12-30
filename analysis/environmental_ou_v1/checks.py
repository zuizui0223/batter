import pandas as pd,numpy as np
def get(x):return pd.read_csv(x+'.csv',keep_default_na=False,na_values=[''])
z=pd.concat([get('main'),get('extra')]);r=[]
for (k,sc,y),g in z.groupby(['panel','scenario','trait']):
 t=g.pivot(index='tree',columns=['model','env'],values='aicc')
 for w in g.env.unique():
  if w=='null':continue
  a=t.xs('null',axis=1,level=1).min(axis=1)-t['OU',w]
  r.append([k,sc,y,w,a.median(),(a>2).sum(),a.min(),a.max()])
pd.DataFrame(r,columns='panel scenario trait env vs_best_null wins min max'.split()).to_csv('all_nulls.csv',index=False)
a=get('integrated')
assert len(a)==280 and np.isfinite(a.aicc).all()
for f,n in [('instant',560),('histories',320)]:
 a=get(f);assert len(a)==n and np.isfinite(a.aicc).all()
print(get('all_nulls').query("scenario=='BM' and panel in ['capture','fruit','sound','sound_core','sound_measured']").round(2).to_string(index=False))
