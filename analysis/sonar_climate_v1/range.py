import os
os.chdir('../trait_niche_evolution_v1')
import numpy as np,pandas as pd
from scipy.stats import rankdata,spearmanr,false_discovery_control
DB='inputs/'; t=pd.read_csv(DB+'traits.csv.gz').set_index('accepted_key'); fam=pd.read_csv(DB+'species.csv.gz').set_index('accepted_key').family; nm=pd.read_csv(DB+'species_names.csv.gz').drop_duplicates('name_in_source').set_index('name_in_source').accepted_key
c=pd.read_csv('inputs/geocells3d.csv.gz').set_index('id'); L=pd.read_csv('inputs/geolists.csv.gz').set_index('id').taxa; s=pd.read_csv('inputs/geospecies.csv.gz').set_index('taxon_id').species.str.lower().str.replace(' ','_').map(lambda k:nm.get(k,k))
cell=96486.27222222; ry=96514.95774648; x0,y0=-17367529.,7348382.; a_,e_=6378137.,.0818191908426215; k0=np.cos(np.radians(30))/np.sqrt(1-e_**2*np.sin(np.radians(30))**2); la=np.radians(np.linspace(-89,89,180001)); sn=np.sin(la); Yy=a_*(1-e_**2)*(sn/(1-e_**2*sn**2)-np.log((1-e_*sn)/(1+e_*sn))/(2*e_))/(2*k0)
c['lon']=np.degrees((x0+(c.col+.5)*cell)/(a_*k0)); c['lat']=np.degrees(np.interp(y0-(c.row+.5)*ry,Yy,la))
R={}
for i,q in L.items():
    for j in str(q).replace(';',' ').split(): R.setdefault(s.get(int(j)),[]).append(i)
R={k:[i for i in v if i in c.index] for k,v in R.items() if isinstance(k,str)}
os.chdir(os.path.dirname(os.path.abspath(__file__)))
keys=pd.read_csv('../environmental_ou_v1/members.csv').query('panel=="sound"').species
mat=np.array([c.index.isin(R[k]) for k in keys])
sub=mat.any(axis=0)
print(mat.shape,sub.sum(),mat.sum(),mat.sum(1).min(),mat.sum(1).max())
np.savez_compressed('ranges.npz',mask=mat[:,sub],keys=keys.to_numpy(str),lon=c.lon.values[sub],lat=c.lat.values[sub],ids=c.index.values[sub])
