"""Map annual GEDI differences and fixed-profile scenarios, no interpolation."""
from pathlib import Path
import numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.basemap import Basemap
from pyproj import Transformer
import rasterio
p=Path(__file__).resolve().parent/'results'
fig,axes=plt.subplots(2,2,figsize=(13,7.6),layout='constrained')
fields=[('delta','A  Annual RH98 difference, 2022 − 2020','Height difference (m)',1,3),('A22_I3_absolute_delta','B  Affine height change','Change in βFD/γFD (percentage points)',100,1.5),('B22_I3_absolute_delta','C  Upper-use loss','Change in βFD/γFD (percentage points)',100,1.5),('C22_I3_absolute_delta','D  Uniform redistribution','Change in βFD/γFD (percentage points)',100,1.5)]
with rasterio.open(p/'FD24_annual_GEDI_scenarios.tif') as ds:
 a=ds.transform;h,w=ds.height,ds.width;x=a.c+a.a*np.arange(w+1);y=a.f+a.e*np.arange(h+1);lon,_=Transformer.from_crs(6933,4326,always_xy=True).transform(x,np.zeros_like(x));_,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(np.zeros_like(y),y);valid=np.flatnonzero(np.isfinite(lat));r0,r1=valid[0],valid[-1]
 for ax,(field,title,label,scale,lim) in zip(axes.flat,fields):
  m=Basemap(projection='cyl',llcrnrlat=-62,urcrnrlat=62,llcrnrlon=-180,urcrnrlon=180,resolution='c',ax=ax);m.fillcontinents(color='#e9e9e9',lake_color='white',zorder=0);m.drawcoastlines(color='#999999',linewidth=.35,zorder=3);m.drawmapboundary(fill_color='white',linewidth=.5)
  z=np.ma.masked_invalid(ds.read(ds.descriptions.index(field)+1)[r0:r1]*scale);im=ax.pcolormesh(lon,lat[r0:r1+1],z,cmap='RdBu_r',shading='flat',zorder=2,vmin=-lim,vmax=lim);cb=fig.colorbar(im,ax=ax,location='bottom',pad=.04,shrink=.80,aspect=32,extend='both');cb.set_label(label,fontsize=9);ax.set_title(title,loc='left',fontsize=11,fontweight='bold')
fig.suptitle('FD24 | Annual GEDI-conditioned vertical functional diversity scenarios\n1,925 paired-support cells · fixed niche profiles · annual sampling differences, not observed ecological change',fontsize=13,fontweight='bold');fig.savefig(p/'FD24_preview.png',dpi=150,bbox_inches='tight');plt.close(fig)
