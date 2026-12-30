import numpy as np,pandas as pd
p=pd.read_csv('main_profile.csv.gz',keep_default_na=False,na_values=[''])
g=['panel','trait','env','tree']
p['delta']=p.aicc-p.groupby(g).aicc.transform('min')
u=p[p.delta<=2].groupby(g).half.agg(['min','max']).reset_index()
u.to_csv('support.csv',index=False)
u['left']=u['min']==p.half.min();u['right']=u['max']==p.half.max()
print(u.groupby(g[:-1]).agg(lo=('min','median'),hi=('max','median'),left=('left','sum'),right=('right','sum')).round(3))
d=pd.read_csv('main.csv',keep_default_na=False,na_values=['']).query("model=='OU' and env!='null'")
for k,h in [('capture','capture'),('fruit','food_height'),('sound','rain')]:
 r=d[(d.panel==k)&((d.env=='env')|((d.env=='climate')&(d.trait=='voice_low')))]
 print(k,r[h].agg(['min','median','max']))
