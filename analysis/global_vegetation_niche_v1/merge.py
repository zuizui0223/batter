import pandas as pd,numpy as np
r=np.load('ranges.npz');mask=r['mask'];keys=r['keys']
d=pd.read_csv('atlas.csv.gz').set_index('accepted_key').loc[keys]
assert np.array_equal(mask.sum(1),d.range_cells)
e={}
for name in ['trees','height','lai']:
 p=np.load(name+'.npz');e[name]=p['value'];e[name+'_pixels']=p['n']
e=pd.DataFrame(e);e['lai']=e.lai.clip(lower=0)
e.to_csv('grid.csv.gz',index_label='cell',compression={'method':'gzip','mtime':0})
usable=(e.trees_pixels>=100)&(e.height_pixels>=100)&(e.lai_pixels>=2)
for k in ['trees','height','lai']:
 m=mask&np.isfinite(e[k].values)
 d[k+'_cells']=m.sum(1)
 d[k+'_all']=(m@e[k].fillna(0).values)/np.maximum(1,m.sum(1))
 d.loc[m.sum(1)==0,k+'_all']=np.nan
m=mask&usable.values
d['overlap']=m.sum(1);d['coverage']=d.overlap/d.range_cells
for k in ['trees','height','lai']:
 d[k]=(m@e[k].fillna(0).values)/d.overlap.replace(0,np.nan)
d['eligible']=d.complete_climate_diet&(d.overlap>=10)&(d.coverage>=.5)
print(e.describe().round(3),d[['trees','height','lai','coverage']].describe(),d.eligible.sum())
d[['phylacine_name','range_cells','overlap','coverage','eligible']+[k+s for k in ['trees','height','lai'] for s in ['_cells','_all','']]].to_csv('vegetation.csv')
