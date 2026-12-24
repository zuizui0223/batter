"""Reweighting and directional evidence in pairs with preserved observed rank."""
import pandas as pd,numpy as np
a=pd.read_csv('latent_pairs.csv')
rows=[]
for r,v in a.groupby('rho'):
 v=v.copy()
 v['clear']=(v.lo>0)|(v.hi<0)
 v['joint']=v[['stable_expand10','stable_contract10']].max(axis=1)
 v['strong']=v.joint>=.95
 v['absolute_median']=v['median'].abs()
 v['absolute_raw']=v.observed.abs()
 for name,t in [('all',v),('other',v[~((v.a=='artibeus_lituratus')&(v.b=='carollia_perspicillata'))])]:
  b=t.groupby(['f1','f2','p1','p2'])[['absolute_median','absolute_raw']].mean().groupby(level=[0,1]).mean()
  rows.append([r,name,len(t),len(b),t.clear.sum(),t.strong.sum(),t[t.strong].groupby(['a','b']).ngroups,b.absolute_median.mean(),b.absolute_raw.mean(),t.groupby(['a','b']).absolute_median.mean().mean()])
out=pd.DataFrame(rows,columns='rho set rows edges credible robust unique_robust_pairs mean_abs_median mean_abs_raw dyad_abs_median'.split())
out.to_csv('latent_audit.csv',index=False)
print(out.round(4).to_string(index=False))
print(a[a.rho==.02].assign(prob=lambda v:v[['stable_expand10','stable_contract10']].max(axis=1)).nlargest(4,'prob')[['f1','p1','f2','p2','a','b','observed','lo','median','hi','prob']].round(3).to_string(index=False))
