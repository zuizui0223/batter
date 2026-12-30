import pandas as pd,numpy as np
from scipy.stats import spearmanr
d=pd.read_csv('sites.csv')
p=pd.read_csv('profiles.csv')
m=d.merge(p,on='Plot_ID')
m['closed']=1-m.gap
m.to_csv('matched.csv',index=False)
exec(open('tests.py').read().split('for tag,z in')[0])
sums=[]
for f,x in m.groupby('filter'):
 z=x[x.shots>=30].copy()
 print(f,len(z),z.shots.sum(),z.cell.nunique(),z.DataSource_ID.nunique())
 for o in ['closed','lower','mid','upper']:
  test(z,f,'insect',o)
  for v in ['cover3','stems','sparse']:
   h=z.dropna(subset=[v,o])
   sums.append([f,o,v,len(h),spearmanr(h[o],h[v]).statistic])
pd.DataFrame(sums,columns='filter metric compare n rho'.split()).to_csv('concordance.csv',index=False)
a=pd.DataFrame(out,columns='tag y density studies cells pairs informative sparse open interaction score_p min_drop max_drop'.split())
a.to_csv('vertical.csv',index=False)
print(a.round(3).to_string(index=False))
