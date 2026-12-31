import pandas as pd,numpy as np
a=pd.read_csv('../forest_sensory_motor_v3/audit.csv',index_col=0)
a['alloc']=a.PH-a.MC
r=pd.read_csv('../gleaner_traits_v1/audit.csv',index_col=0)
a.update(r[['mass','long','hand','low','alloc','fa']].rename(columns=dict(long='voice_long',hand='ratio',low='voice_low',fa='FA')))
a['distance']=.1715*np.exp(a.voice_long)
a['short']=-np.log(a.distance)
a['linear']=-a.distance
c=pd.read_csv('../forest_wing_segments_v2/community.csv').query('not rank_only').join(a.drop(columns='n'),on='bat')
tr=np.load('../gleaner_traits_v1/trees.npz',allow_pickle=True)
keys=pd.Index(tr['keys'])
C=tr['C']
e=pd.read_csv('../echo_fragmentation_v1/profiles.csv').query('valid')
C=C/C[:,0,0][:,None,None]
e['op']=(e.hi_run+e.lo_run)/2
e['sparse']=-(e.hi_density+e.lo_density)/2
c['id']=c.bat+'|'+c.method
c['guild']=c.foraging_group
c['site']=c.forest+'|'+c.method
c=c[c.upper_share.notna()]
def repeated(d):
 return d[d.groupby('id').forest.transform('nunique')>=2].copy()
def show(v):
 v=repeated(v)
 print(v.forest.nunique(),v.bat.nunique(),len(v),v.groupby('guild').bat.nunique().to_dict())
if __name__=='__main__':
 show(c)
 for l in ['main','overlap']:
  d=c.merge(e[e.label==l],on='forest')
  show(d);v=repeated(d[d.bat.isin(keys)].dropna(subset=['mass','short','ratio','guild']));show(v);show(v.dropna(subset=['alloc']))
  print(v.groupby(['forest','method']).agg({'bat':'size','op':'mean','upper_share':'mean'}).round(2))
