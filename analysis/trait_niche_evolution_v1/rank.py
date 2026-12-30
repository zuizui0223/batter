import numpy as np,pandas as pd
a=pd.read_csv('inputs/above.csv');a=a[a.kind.eq('above canopy')&~a.key.str.contains('+',regex=False)].copy()
g=pd.read_csv('inputs/nou.csv')
g['key']=g.taxon_key.map(pd.read_csv('inputs/keys.csv').drop_duplicates('taxon_key').set_index('taxon_key').accepted_key).fillna(g.taxon_key)
g['y']=g.q;g['region']='Nouragues'
a=pd.concat([a,g[['key','y','region']]],ignore_index=True)
grp=a.groupby('region').y
a['rel']=(grp.rank()-.5)/grp.transform('size')-.5
a[['region','key','y','rel']].to_csv('canopy_data.csv',index=False)
D=pd.read_csv('panel.csv',index_col=0)
D['above']=a.groupby('key').rel.mean()
D['above5']=a[a.region!='Nouragues'].groupby('key').rel.mean()
D.to_csv('panel.csv')
