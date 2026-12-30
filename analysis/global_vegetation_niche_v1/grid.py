import pandas as pd,numpy as np,rasterio as rio,glob,zipfile,sys
from rasterio.warp import transform
from numcodecs import Blosc
from pathlib import Path
z=zipfile.ZipFile('p.zip')
d=pd.read_csv('atlas.csv.gz').dropna(subset=['range_cells'])
def grid(n):return z.read('Data/Ranges/Current/'+n+'.tif')
with rio.io.MemoryFile(grid(d.phylacine_name.iloc[0])) as mf,mf.open() as r:
 T=r.transform;H,W=r.shape;S=H*W
if 'ranges' in sys.argv:
 cells=[]
 for s in d.itertuples():
  with rio.io.MemoryFile(grid(s.phylacine_name)) as mf,mf.open() as r:
   a=r.read(1)==1
   assert r.transform==T and a.sum()==s.range_cells
   cells.append(a.ravel())
 np.savez_compressed('ranges.npz',mask=cells,keys=d.accepted_key.to_numpy(str))
 print('ranges',len(cells),flush=True)
def summarize(name,layers):
 n=np.zeros(S);tot=n.copy();raw=n.copy()
 for x,y,v in layers:
  i=((np.array(transform(4326,6933,x,x*0)[0])-T.c)/T.a).astype(int)
  j=np.floor((np.array(transform(4326,6933,y*0,y)[1])-T.f)/T.e).astype(int)
  ok=np.isfinite(v)&(j[:,None]>=0)&(j[:,None]<H)&(i>=0)&(i<W)
  if not ok.any():continue
  k=(j[:,None]*W+i)[ok]
  wt=np.broadcast_to(np.cos(np.deg2rad(y))[:,None],v.shape)[ok]
  raw+=np.bincount(k,minlength=S)
  tot+=np.bincount(k,v[ok]*wt,minlength=S)
  n+=np.bincount(k,wt,minlength=S)
 val=tot/np.where(n>0,n,np.nan)
 print(name,raw.sum(),(n>0).sum(),np.nanpercentile(val,[0,5,50,95,100]),flush=True)
 np.savez(name+'.npz',value=val,n=raw)
def ras(files):
 for f in files:
  with rio.open(f) as r:
   assert r.crs.to_epsg()==4326
   b=r.transform
   for j in range(0,r.height,512):
    v=r.read(1,window=((j,min(j+512,r.height)),(0,r.width)),masked=True).filled(np.nan)
    if 'height' in f:v[(v<0)|(v>100)]=np.nan
    yield b.c+b.a*(np.arange(r.width)+.5),b.f+b.e*(j+np.arange(len(v))+.5),v
if 'height' in sys.argv:summarize('height',ras(['height.tif']))
if 'trees' in sys.argv:
 files=sorted(glob.glob('tiles/*.tif'))
 assert len(files)==2651,len(files)
 def tiles():
  from PIL import Image
  for path in files:
   with Image.open(path) as im:
    x,y=im.tag_v2[33922][3:5];delta=im.tag_v2[33550][0];u=(np.arange(360)+.5)*delta
    yield x+u,y-u,np.asarray(im)
 summarize('trees',tiles())
if 'lai' in sys.argv:
 def read(v,k):
  f=sorted(glob.glob('era/'+v+'_[0-9]*'))
  assert len(f)==k,(v,len(f))
  return np.mean([np.frombuffer(Blosc().decode(Path(p).read_bytes()),'<f4').reshape(721,1440) for p in f],axis=0)
 l=read('land_sea_mask',1);a=read('high_vegetation_cover',1);b=read('low_vegetation_cover',1)
 y=90-np.arange(721)/4;x=(np.arange(1440)/4+180)%360-180
 v=a*read('leaf_area_index_high_vegetation',12)+b*read('leaf_area_index_low_vegetation',12)
 v[l<.5]=np.nan
 summarize('lai',[(x,y,v)])
