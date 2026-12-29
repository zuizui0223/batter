# Same prey records identified to both order and family. Sensitivity added after main fit.
import pandas as pd, numpy as np, itertools, re
from pathlib import Path
# reuse audited products/functions from main analysis, not re-download
exec(open('analyze.py').read().split("cov=[]")[0])
b=d[(d.dataset=='batbase')&(d.domain=='arthropod')&d.order.notna()&d.prey_family.notna()&d.guild.eq('arthropod')]
rows=[]
for site in [False,True]:
 t=b[b.site.ne('')] if site else b
 for key,g in t.groupby(['study','site'] if site else ['study']):
  pp={k:(set(x.order),set(x.prey_family)) for k,x in g.groupby('accepted_key') if x.order.nunique()>=2 and x.prey_family.nunique()>=2}
  for i,j in itertools.combinations(sorted(pp),2):
   dd=[1-len(a&c)/len(a|c) for a,c in zip(pp[i],pp[j])]
   rows.append([site,key[0] if isinstance(key,tuple) else key,i,j,m.loc[i,'genus']==m.loc[j,'genus'],dd[0],dd[1],dd[1]-dd[0]])
x=pd.DataFrame(rows,columns=['site_gate','study','a','b','congeneric','order','family','delta'])
out=[]
for sub,t in [('all',x),('congeneric',x[x.congeneric])]:
 for site,g in t.groupby('site_gate'):
  k=g.groupby('study')[['order','family','delta']].mean()
  out.append(dict(subset=sub,site_gate=site,pairs=len(g),studies=len(k),species=len(set(g.a)|set(g.b)),order=k.order.mean(),family=k.family.mean(),delta=k.delta.mean(),fraction_positive=(g.delta>0).mean()))
pd.DataFrame(out).to_csv('outputs/same_record_resolution.csv',index=False)
# geography and combined matrix evidence columns (species-level coverage only; no independently inferred missing)
c=pd.read_csv('outputs/species_coverage.csv.gz')
p=c.pivot(index='accepted_key',columns=['dataset','domain','resolution'],values=['works','labels']); p.columns=['fine_'+'_'.join(i) for i in p.columns]
m.join(p,how='left').to_csv('outputs/global_extended_matrix.csv.gz',compression={'method':'gzip','mtime':0})
u=c[c.dataset.eq('batbase')]; keys=set(u.accepted_key)
g=m.loc[sorted(keys)].groupby('realm',dropna=False).size().rename('species').sort_values(ascending=False);g.to_csv('outputs/realm_coverage.csv')
print(pd.DataFrame(out).to_string(index=False))
print('batbase union',len(keys),'joint',m.loc[sorted(keys)].complete_climate_diet.sum(),'new_vs_old', (m.loc[sorted(keys)].documented_food_labels.fillna(0)==0).sum())
print(g.head(15).to_string())
