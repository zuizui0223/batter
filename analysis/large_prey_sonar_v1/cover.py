import numpy as np,rasterio
from pathlib import Path
def local(lat,lon):
 vals=[]
 for x0 in np.unique(3*np.floor((lon+np.array([-.1,.1]))/3).astype(int)):
  for y0 in np.unique(3*np.floor((lat+np.array([-.05,.05]))/3).astype(int)):
   tile=('S' if y0<0 else 'N')+f'{abs(y0):02d}'+('W' if x0<0 else 'E')+f'{abs(x0):03d}'
   path='tiles/WorldCover_trees_30s_'+tile+'.tif'
   if not Path(path).exists():continue
   with rasterio.open(path) as f:
    x=x0+(np.arange(360)+.5)/120;y=y0+3-(np.arange(360)+.5)/120
    d=111.2*np.hypot((x-lon)*np.cos(np.radians(lat)),y[:,None]-lat)
    vals.extend(f.read(1)[d<=3])
 return np.nanmean(vals)
