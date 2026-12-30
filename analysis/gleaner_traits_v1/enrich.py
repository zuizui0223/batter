import pandas as pd,numpy as np
d=pd.read_csv('../forest_wing_segments_v2/community.csv')
d=d[(d.diet_invertebrate_pct>=50)&d.foraging_group.isin(['animal_glean','aerial'])&~d.rank_only].copy()
d['g']=np.where(d.foraging_group=='animal_glean','G','A')
d['site']=d.forest+'_'+d.method
u=d.drop_duplicates('bat').set_index('bat')
e=pd.concat([pd.read_csv(f,dtype='str') for f in ['38642864','39765382']])
e['bat']=e.verbatimScientificName.str.lower().replace({'eptesicus_serotinus':'cnephaeus_serotinus','eptesicus_nilssonii':'cnephaeus_nilssonii'})
e=e[e.bat.isin(u.index)&e.verbatimTraitName.isin(['CallMinFrequency','CallMaxFrequency','CallBandwidth','CallDuration','CallPeakFrequency','ThirdDigitLength','FifthDigitLength'])]
e=e[['bat','verbatimTraitName','verbatimTraitValue','verbatimTraitMethod','verbatimTraitValueType','verbatimN1','Area','ShortReference']].copy()
e.columns='bat trait value method type n area ref'.split()
e.to_csv('euro.csv',index=False)
print(len(e),e.bat.nunique(),e.groupby('trait').size(),e[e.bat.isin(u[u.g=='G'].index)].shape)
print(e[e.bat=='myotis_crypticus'])
