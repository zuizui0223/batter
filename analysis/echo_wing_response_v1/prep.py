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
e=pd.read_csv('profiles.csv').query('valid')
C=C/C[:,0,0][:,None,None]
