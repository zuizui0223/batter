import numpy as np,pandas as pd,pyproj
r=np.load('ranges.npz');X,Y=pyproj.Transformer.from_crs(4326,6933,always_xy=True).transform(r['lon'],r['lat'])
w=96486.27222222;h=96514.95774648
def ij(x,y):
 return np.floor((x+17367529)/w).astype(int),np.floor((7348382-y)/h).astype(int)
i,j=ij(X,Y);assert np.allclose(i,(X+17367529)/w-.5) and np.allclose(j,(7348382-Y)/h-.5)
S=360*153;k=j*360+i
assert len(set(k))==len(k)
def grid(lon,lat):
 proj=pyproj.Transformer.from_crs(4326,6933,always_xy=True)
 return ij(proj.transform(lon,lon*0)[0],proj.transform(lat*0,lat)[1])
if __name__=='__main__':
 import rasterio
 f=rasterio.open('height.tif');t=f.transform
 lon=t.c+(np.arange(f.width)+.5)*t.a;lat=t.f+(np.arange(f.height)+.5)*t.e
 a,b=grid(lon,lat);stats=np.zeros((6,S))
 for start in range(0,len(lat),128):
  v=f.read(1,window=((start,min(start+128,len(lat))),(0,f.width)))
  sl=slice(start,start+len(v));ok=(v>=0)&(v<=100)&(b[sl,None]>=0)&(b[sl,None]<153)
  ids=(b[sl,None]*360+a)[ok];y=v[ok].astype(float);wt=np.broadcast_to(np.cos(np.radians(lat[sl,None])),v.shape)[ok]
  for l,val in enumerate([wt,wt*y,wt*y*y,wt*(y<5),wt*(y>=20),np.ones(len(y))]):stats[l]+=np.bincount(ids,val,minlength=S)
 den,m,s,low,tall,count=stats[:,k];den[den==0]=np.nan
 pd.DataFrame(dict(id=r['ids'],rh=m/den,sd=np.sqrt(np.maximum(0,s/den-(m/den)**2)),low=low/den,tall=tall/den,n=count)).to_csv('structure.csv',index=False)
