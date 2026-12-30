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
import glob,rasterio
from PIL import Image
files=sorted(glob.glob('tiles/*.tif'));assert len(files)==2651
f=rasterio.open('height.tif');t=f.transform;z=f.read(1)
stats=np.zeros((17,S))
for file in files:
 with Image.open(file) as im:
  x,y=im.tag_v2[33922][3:5];u=(np.arange(360)+.5)*im.tag_v2[33550][0];v=np.array(im)
 lon=x+u;lat=y-u;a,b=grid(lon,lat)
 ix=np.floor((lon-t.c)/t.a).astype(int);iy=np.floor((lat-t.f)/t.e).astype(int)
 hgt=z[iy.clip(0,f.height-1)[:,None],ix.clip(0,f.width-1)]
 ok=np.isfinite(v)&(b[:,None]>=0)&(b[:,None]<153)
 ids=(b[:,None]*360+a)[ok];wt=np.broadcast_to(np.cos(np.radians(lat[:,None])),v.shape)[ok]
 def add(i,value):
  if len(ids):np.add.at(stats[i],ids,wt*value[ok])
 add(0,np.ones_like(v));add(1,v)
 for j,cut in enumerate([.3,.5,.7]):
  tree=v>=cut;good=tree&(hgt>=0)&(hgt<=100)&(iy[:,None]>=0)&(iy[:,None]<f.height)
  for l,value in enumerate([tree,good,good*hgt,good*hgt**2,good&(hgt<10)]):add(2+5*j+l,value)
pd.DataFrame(stats[:,k].T,columns=['area','tree']+[a+str(j) for j in [30,50,70] for a in ['wood','matched','sum','sq','short']]).assign(id=r['ids']).to_csv('grid.csv.gz',index=False)
