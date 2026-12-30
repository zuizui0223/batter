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
