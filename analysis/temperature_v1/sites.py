"""python3 sites.py : mean annual temperature for each forest, from tables already in the repository."""
import numpy as np,pandas as pd
from pathlib import Path
R=Path(Path(__file__).resolve().parent.parent/'voice_bone_v1'); H=Path(__file__).resolve().parent
s=pd.read_csv(H/'inputs/db_landscape.csv').dropna().replace({'Belarus_E1':'Belarus'}); s['coordinate']='database'
extra={'Yurubi':(10.45,-68.7167,'database (park reference)'),
 # reference points of named reserves or towns, from general knowledge; only good enough for a 96 km cell
 'Nouragues':(4.0417,-52.675,'repository notes'),'Carlos_Botelho':(-24.07,-47.98,'reserve, approximate'),'Iwokrama':(4.67,-58.68,'reserve, approximate'),'Pakitza':(-11.94,-71.28,'reserve, approximate'),
 'Kuala_Lompat':(3.72,102.28,'reserve, approximate'),'Sepilok':(5.86,117.95,'reserve, approximate'),'Belem':(-1.45,-48.43,'town, approximate'),'PedrasGrandes':(-28.43,-49.19,'town, approximate'),
 'Limousin':(45.8,1.6,'region, approximate'),'Redwood_CA':(40.9,-124.0,'region, approximate'),'Polillo_Sibulan':(14.8,121.95,'island, approximate'),'Afi_CrossRiver':(6.3,9.0,'reserve, approximate')}
s=pd.concat([s,pd.DataFrame([(k,*v) for k,v in extra.items()],columns=s.columns)],ignore_index=True)
z=np.load(H.parent.parent/'macro_community_fd/wing_call_transfer/resource_climate_layers/climate_grid.npz'); T=z['temp']; A=z['transform']; x0,y0=A[2],A[5]; print('grid',T.shape,x0,y0)
# cylindrical equal-area, standard parallel 30 (Behrmann), 96.486 km cells
a,e=6378137.,.0818191908426215; k0=np.cos(np.radians(30))/np.sqrt(1-e**2*np.sin(np.radians(30))**2)
def q(p): sp=np.sin(p); return (1-e**2)*(sp/(1-e**2*sp**2)-np.log((1-e*sp)/(1+e*sp))/(2*e))
cell=abs(A[0]); print('cell',cell)
def look(lat,lon):
    X=a*k0*np.radians(lon); Y=a*q(np.radians(lat))/(2*k0); i,j=int((y0-Y)//cell),int((X-x0)//cell)
    if np.isfinite(T[i,j]): return T[i,j],False
    w=[(np.hypot(di,dj),T[i+di,j+dj]) for di in(-1,0,1) for dj in(-1,0,1) if np.isfinite(T[i+di,(j+dj)%360])]; m=min(d for d,_ in w); return np.mean([t for d,t in w if d==m]),True
g=[look(r.lat,r.lon) for r in s.itertuples()]; s['T_grid']=[float(v) for v,_ in g]; s['neighbour_cell']=[b for _,b in g]
p=pd.read_csv(R/'macro/environment/power.csv').set_index('f').temperature; k=pd.read_csv(R/'rank7/controls.csv').set_index('f')
s['T_power']=s.landscape_id.map(p); s['elevation']=s.landscape_id.map(k.elevation); s['power_altitude']=s.landscape_id.map(k.grid_alt)
s['T_power_site']=s.T_power+.006*(s.power_altitude-s.elevation)
s['T']=s.T_power_site.fillna(s.T_power).fillna(s.T_grid); s['T_source']=np.where(s.T_power_site.notna(),'POWER, moved to site elevation',np.where(s.T_power.notna(),'POWER','WorldClim cell'))
wc=pd.read_csv(H/'inputs/db_worldclim_site.csv').drop_duplicates('landscape_id').replace({'Belarus_E1':'Belarus'}).set_index('landscape_id').t; s['T_worldclim_site']=s.landscape_id.map(wc)
s=s.sort_values('landscape_id'); s.to_csv(H/'inputs/site_temperature.csv',index=False,float_format='%.4f'); print(s.drop(columns=['coordinate']).round(2).to_string())
print(s[['T','T_grid','T_worldclim_site','T_power']].corr().round(3))
