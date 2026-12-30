import pandas as pd,numpy as np,itertools
from math import comb
l=pd.read_csv('salto_diet.csv').rename(columns={'accepted_key':'bat'})
l['share']=l.canopy_group/l['count']
g=l.pivot(index='bat',columns='layer',values='share').dropna()
t=pd.read_csv('../forest31_stage_v11/community.csv').query("forest=='SaltoMorato'").set_index('bat')
s=l.groupby('bat')[['count','canopy_group']].sum();s['food']=s.canopy_group/s['count']
s=s.join(t[['digit3_over_digit5','mass_g','upper_share']]).join(g);s.to_csv('salto_matched.csv')
out=[]
for minimum in [1,3,5]:
 ids=l.groupby('bat')['count'].agg(['min','size']).query("size==3 and min>=@minimum").index
 a=g.loc[ids];d=(a.canopy-a.understory).values
 null=np.array(list(itertools.product([-1,1],repeat=len(d))))@d
 out.append(['layer_difference',minimum,len(a),d.mean(),np.mean(abs(null)>=abs(d.sum())-1e-10)])
for n in [1,5,10]:
 for x,y in [('digit3_over_digit5','food'),('digit3_over_digit5','upper_share'),('food','upper_share')]:
  a=s[s['count']>=n][[x,y]].dropna().rank();a=(a-a.mean())/np.linalg.norm(a-a.mean(),axis=0)
  r=a[x]@a[y];null=np.array(list(itertools.permutations(a[x])))@a[y].values
  out.append([x+'_'+y,n,len(a),r,np.mean(abs(null)>=abs(r)-1e-10)])
r=pd.DataFrame(out,columns='test minimum bats effect p_exact'.split());r.to_csv('salto_tests.csv',index=False);print(r.to_string(index=False))
