"""Map reference conditional scenario differences, no interpolation."""
from pathlib import Path
import numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.basemap import Basemap
from pyproj import Transformer
import rasterio
p=Path(__file__).resolve().parent/'results'
fig,axes=plt.subplots(2,2,figsize=(12.8,7.5),layout='constrained')
fields=[('I3_baseline_absolute','A  Baseline absolute-height FD','Rao beta/gamma (%)','magma',0,13),('A50_I3_absolute_delta','B  Height compression (50% canopy)','Change (percentage points)','RdBu_r',-10,10),('B50_I3_absolute_delta','C  Loss of upper space (50% canopy)','Change (percentage points)','RdBu_r',-10,10),('C50_I3_absolute_delta','D  Uniform redistribution of lost use','Change (percentage points)','RdBu_r',-10,10)]
with rasterio.open(p/'FD23_structure_scenarios.tif') as ds:
 a=ds.transform;h,w=ds.height,ds.width;x=a.c+a.a*np.arange(w+1);y=a.f+a.e*np.arange(h+1);lon,_=Transformer.from_crs(6933,4326,always_xy=True).transform(x,np.zeros_like(x));_,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(np.zeros_like(y),y);valid=np.flatnonzero(np.isfinite(lat));r0,r1=valid[0],valid[-1]
 for ax,(field,title,label,cmap,vmin,vmax) in zip(axes.flat,fields):
  m=Basemap(projection='cyl',llcrnrlat=-62,urcrnrlat=62,llcrnrlon=-180,urcrnrlon=180,resolution='c',ax=ax);m.fillcontinents(color='#e8e8e8',lake_color='white',zorder=0);m.drawcoastlines(color='#999999',linewidth=.35,zorder=3);m.drawmapboundary(fill_color='white',linewidth=.5)
  z=np.ma.masked_invalid(ds.read(ds.descriptions.index(field)+1)[r0:r1]*100);im=ax.pcolormesh(lon,lat[r0:r1+1],z,cmap=cmap,shading='flat',zorder=2,vmin=vmin,vmax=vmax);cb=fig.colorbar(im,ax=ax,location='bottom',pad=.04,shrink=.80,aspect=32,extend='both' if vmin<0 else 'max');cb.set_label(label,fontsize=10);ax.set_title(title,loc='left',fontsize=11,fontweight='bold')
fig.suptitle('FD23 | Forest structure scenarios and vertical functional diversity\n146-taxon roster · 4,042 cells · fixed niche profiles, not observed disturbance effects',fontsize=14,fontweight='bold');fig.savefig(p/'FD23_preview.png',dpi=155,bbox_inches='tight');plt.close(fig)
