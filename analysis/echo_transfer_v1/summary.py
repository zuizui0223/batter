import numpy as np,pandas as pd
d=pd.read_csv('cv.csv');t=pd.read_csv('tests.csv');p=pd.read_csv('predictions.csv')
r=[]
for (case,method),v in d.groupby(['case','method']):
 w=t[(t.case==case)&t.held.isna()].iloc[0]
 a,b=np.sqrt(v[['mse0','mse1']].mean())
 T=v[v.forest=='Thayatal']
 r.append([case,method,len(v),sum(v.gain>0),a,b,1-b*b/a**2,w.partial_R2,w.p,*list(np.sqrt(T[['mse0','mse1']].mean()))])
z=pd.DataFrame(r,columns='case method sites wins rmse0 rmse1 reduction partial_R2 p T_rmse0 T_rmse1'.split())
z.to_csv('summary.csv',index=False)
print(z.query('method=="traits" and case in ["main","minus_N","no_T","no_Amana","neither","nonEU","shrink2","shrink5","shrink10","shrink20","unshared","global10","global6"]').round(4).to_string(index=False))
v=p.query('case=="main" and predictor=="traits"')
from itertools import combinations
rows=[]
for key,j in v.groupby(['forest','method','guild']):
 for a,b in combinations(j.itertuples(),2):
  if a.upper==b.upper:continue
  rows.append([*key,a.bat,b.bat,*[int((a.upper-b.upper)*(getattr(a,h)-getattr(b,h))>0) for h in ['base','full']]])
y=pd.DataFrame(rows,columns='forest method guild sp1 sp2 base full'.split())
y.groupby(['forest','method','guild']).agg(pairs=('full','size'),base=('base','sum'),full=('full','sum')).to_csv('pairs.csv')
print(y[['base','full']].mean(), y[y.forest=='Thayatal'].groupby('guild')[['base','full']].agg(['sum','size']))
print(y.groupby('forest')[['base','full']].mean().mean())
