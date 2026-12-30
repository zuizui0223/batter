from grid import *
from numcodecs import Blosc
import h5py,pathlib
f=h5py.File('agb7.0.nc');x=f['lon'][:];y=f['lat'][:]
a,b=grid(x,y);L=np.frombuffer(Blosc().decode(pathlib.Path('land').read_bytes()),'<f4').reshape(721,1440)
land=L[np.rint((90-y)*4).astype(int)[:,None],np.rint(x*4).astype(int)%1440] >=.5
ok=land&(b[:,None]>=0)&(b[:,None]<153)
ix=(360*b[:,None]+a)[ok];wt=np.broadcast_to(np.cos(np.radians(y))[:,None],ok.shape)[ok]
def avg(v):return np.bincount(ix,v*wt,minlength=S)[k]/den
den=np.bincount(ix,wt,minlength=S)[k];den[den==0]=np.nan
o=pd.DataFrame(dict(id=r['ids'],landWt=den))
for v,years in [(7,[2015,2020,2024]),(6,[2020])]:
 f=h5py.File('agb%d.0.nc'%v);assert np.allclose(x,f['lon'][:]) and np.allclose(y,f['lat'][:])
 yrs=pd.to_datetime(f['time'][:],unit='D',origin='1990-01-01').year
 for yr in years:
  z=f['agb'][list(yrs).index(yr)][ok].astype(float);assert z.min()>=0
  o['agb'+str(yr) if v==7 else 'alt']=avg(z)
  if yr==2020 and v==7:
   o['positive']=avg(z)/np.where(avg(z>0)>0,avg(z>0),np.nan)
o.to_csv('biomass.csv',index=False)
print(o.describe())
