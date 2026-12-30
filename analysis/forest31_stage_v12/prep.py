from pathlib import Path
import pandas as pd,numpy as np,re
rows=[]
for s in Path('/tmp/fr12/thesis.txt').read_text().split('Total crop size')[1].splitlines():
 a=s.split()
 if not a or a[0]!='F.':continue
 try:
  lo,hi=map(float,a[-6].split('-'));mean,sync,z0,z1,index=map(float,a[-5:])
 except:continue
 plant='ficus '+('near uncinata' if a[1]=='near' else a[1].strip('.'))
 rows.append([plant,lo,hi,mean,sync,z0,z1,index])
 if len(rows)==43:break
q=pd.DataFrame(rows,columns='plant min_count max_count mean_count ripe_pct min_m max_m index'.split())
assert len(q)==43
q['valid_count']=q.mean_count.between(q.min_count,q.max_count)
q['ripe_index']=(q.mean_count*q.ripe_pct/100).where(q.valid_count)
q.to_csv('fig_crops.csv',index=False)
