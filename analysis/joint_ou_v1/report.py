from run import *
from pathlib import Path
df=pd.concat([pd.read_csv(f) for f in ['base.csv','subset.csv','sens.csv'] if Path(f).exists()])
keys='tag adj eta trait niche n'.split()
rows=[]
for label,g in df.groupby(keys):
 a=g.pivot(index='tree',columns='model',values='aicc')
 diff=a.sub(a.min(axis=1),axis=0)
 b=g.loc[g.groupby('tree').aicc.idxmin()]
 r=dict(zip(keys,label));r.update(trees=len(a),gain=(a.ind-a.min(axis=1)).median(),shared_gain=(a.ind-a.shared).median(),adv_N=(a.TtoN-a.NtoT).median(),adv_NS=(a.TtoN_S-a.NtoT_S).median(),dir_gain=(a.shared-a[['NtoT','TtoN','both','NtoT_S','TtoN_S','both_S']].min(axis=1)).median(),bound=((b.la>=2.4999)|(b.lb>=2.4999)|(b.la<=-5.999)|(b.lb<=-5.999)|(b.z.abs()>=2.4999)|(b.c.abs()>=.9699)|(b.d.abs()>=.9699)).sum())
 for k in mods:
  r[k]=diff[k].median();r[k+'_wins']=(diff[k]==0).sum()
 rows.append(r)
s=pd.DataFrame(rows)
s.to_csv('summary.csv',index=False)
print(s[(s.adj=='full')&(s.eta==0)][list(s.columns[:13])+list(mods)].round(2).to_string(index=False))
print(df.ok.value_counts())
