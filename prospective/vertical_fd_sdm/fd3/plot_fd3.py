from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.basemap import Basemap
import rasterio
from pyproj import Transformer
p=Path(__file__).parent/'results'
fig,axes=plt.subplots(3,1,figsize=(11,12.8),layout='constrained')
with rasterio.open(p/'FD3_absolute_structure.tif') as ds:
 a=ds.transform;h,w=ds.height,ds.width;x=a.c+a.a*np.arange(w+1);y=a.f+a.e*np.arange(h+1);lon=x/abs(a.c)*180;_,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(np.zeros_like(y),y);valid=np.flatnonzero(np.isfinite(lat));r0,r1=valid[0],valid[-1];assert np.isfinite(lat[r0:r1+1]).all()
 panels=[('P3three_rel_fraction','A  Relative-height functional differentiation','magma',0,30,'Vertical share of FD (%)'),('P3three_abs_fraction','B  Absolute-height functional differentiation (5 m bins)','magma',0,30,'Vertical share of FD (%)'),('density_spatial_rel','C  Sensitivity to local foliage profiles (P4; not validated)','RdBu_r',-1,1,'Change in vertical share (percentage points)')]
 for ax,(band,title,cmap,vmin,vmax,label) in zip(axes,panels):
  m=Basemap(projection='cyl',llcrnrlat=-62,urcrnrlat=62,llcrnrlon=-180,urcrnrlon=180,resolution='c',ax=ax);m.fillcontinents(color='#ececec',lake_color='white',zorder=0);m.drawcoastlines(color='#999999',linewidth=.4,zorder=3);m.drawmapboundary(fill_color='white',linewidth=.5)
  z=np.ma.masked_invalid(ds.read(ds.descriptions.index(band)+1)[r0:r1]*100);im=ax.pcolormesh(lon,lat[r0:r1+1],z,cmap=cmap,shading='flat',zorder=2,vmin=vmin,vmax=vmax);cb=fig.colorbar(im,ax=ax,location='bottom',pad=.025,shrink=.66,aspect=42,extend='both' if band=='density_spatial_rel' else 'max');cb.set_label(label,fontsize=10);ax.set_title(title,loc='left',fontsize=13,fontweight='bold');m.drawparallels([-30,0,30],labels=[1,0,0,0],fontsize=8,linewidth=.2,color='#bbbbbb');m.drawmeridians([-120,-60,0,60,120],labels=[0,0,0,1],fontsize=8,linewidth=.2,color='#bbbbbb')
fig.suptitle('FD3 | Vertical functional-diversity scenarios\n245 species · 4,537 mapped cells · actual GEDI structure · no validated occupancy',fontsize=13,fontweight='bold');fig.savefig(p/'FD3_atlas_preview.png',dpi=160,bbox_inches='tight');plt.close(fig)
