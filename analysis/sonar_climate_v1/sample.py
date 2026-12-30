from weather import *
from scipy.spatial import cKDTree
import pandas as pd
r=np.load('ranges.npz');x=r['lon'];y=r['lat']
def load(v,j):return np.frombuffer(Blosc().decode((cache/(v+str(j))).read_bytes()),'<f4').reshape(721,1440)
def xyz(x,y):
 a,b=np.radians(x),np.radians(y)
 return np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
get((2020,1,0,'land_sea_mask'))
row,col=np.where(load('land_sea_mask',1052232)>=.5)
dist,ii=cKDTree(xyz(col/4,90-row/4)).query(xyz(x,y))
km=12742*np.arcsin(dist/2)
utc=np.round(-x/90).astype(int)*6%24
angle=np.radians((x+utc*15)%360)
print('km',np.percentile(km,[50,90,99,100]),sum(km>100))
arr=[]
for yr in map(int,sys.argv[1:]):
 for mo in range(1,13):
  day=dt.date(yr,mo,15);decl=.409*np.sin(2*np.pi*day.timetuple().tm_yday/365-1.39)
  sun=np.sin(np.radians(y))*np.sin(decl)-np.cos(np.radians(y))*np.cos(decl)*np.cos(angle)
  vals=np.full((len(x),3),np.nan)
  for hr in [0,6,12,18]:
   m=(utc==hr)&(sun <np.sin(np.radians(-6)))&(km<=100)
   for k,v in enumerate(vs):
    vals[m,k]=load(v,(day-dt.date(1900,1,1)).days*24+hr)[row[ii[m]],col[ii[m]]]
  arr.append(vals)
np.savez_compressed('era_sample.npz',values=np.asarray(arr,dtype='f4'),km=km.astype('f4'),utc=utc,years=np.array(sys.argv[1:],int))
print('rows',np.isfinite(np.array(arr)[:,:,0]).sum())
