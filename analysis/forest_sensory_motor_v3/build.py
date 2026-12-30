import pandas as pd,numpy as np
p='../forest_wing_segments_v2/'
d=pd.read_csv(p+'community.csv')
z=pd.read_csv('niches.csv',index_col=0)
a=pd.read_csv('additions.csv',index_col=0);a['PD3']=a.P2+a.P3
bones='MC3 PP3 PD3 MC5 PP5 PD5'.split()
h=np.exp(np.log(a[bones+['FA']]).groupby(level=0).mean());h['source']='H'
b=pd.concat([pd.read_csv(p+'available.csv',index_col=0),h]);b=b[~b.index.duplicated()]
b['ratio']=np.log(b[bones[:3]].sum(axis=1)/b[bones[3:]].sum(axis=1))
b['MC']=np.log(b.MC3/b.MC5);b['PH']=np.log((b.PP3+b.PD3)/(b.PP5+b.PD5))
u=pd.read_csv('totals.csv',index_col=0);u['ratio']=np.log(u.digit3_mm/u.digit5_mm);u['FA']=u.forearm_mm;u['source']='total'
r=pd.concat([b,u[['ratio','FA','source']]]);r=r[~r.index.duplicated()]
x=z.join(r);x['FA']=np.log(x.FA)
x['dry']=-x.rain
for k,f1,f2,t1,t2 in [('mesophylla_macconnelli',101,118,1.6,1.9),('lampronycteris_brachyotis',40,81,1.7,1.8)]:
 x.loc[k,['voice_low','voice_long','alternate_low','alternate_long']]=[-np.log(f1),np.log(t1),-np.log(f2),np.log(t2)]
x['quant']=d[~d.rank_only].groupby('bat').size()
x['eligible']=x[['mass','FA','voice_low','voice_long','plant_share','dry','ratio','quant']].notna().all(axis=1)
x.to_csv('audit.csv')
print(len(x),x.source.value_counts(),x[x.eligible].source.value_counts())
print(x[x.eligible].groupby('family').size())
print(x[x.source.notna()&~x.eligible][['source','voice_low','voice_long','plant_share','dry','FA']].round(1))
