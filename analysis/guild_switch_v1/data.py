import numpy as np,pandas as pd
p='../forest_wing_segments_v2/'
d=pd.read_csv(p+'community.csv')
a=pd.read_csv('../forest_sensory_motor_v3/audit.csv',index_col=0)
tr=np.load(p+'subset.npz');keys=pd.Index(tr['keys']);C=tr['C'];C=C/C[:,0,0][:,None,None]
u=d.join(a[['ratio','voice_low','voice_long','mass','source','family','FA','PH','MC']],on='bat')
u['g']=np.select([(u.foraging_group=='fruit')&(u.diet_fruit_pct>=50),(u.diet_invertebrate_pct>=50)&(u.foraging_group=='aerial'),(u.diet_invertebrate_pct>=50)&(u.foraging_group=='animal_glean')],['F','A','G'],'o')
u['site']=u.forest+'_'+u.method
u['allocation']=u.PH-u.MC
s=u[(~u.rank_only)&(u.g!='o')].dropna(subset=['voice_low','ratio','mass','upper_share']).copy()
s=s[s.bat.isin(keys)]
