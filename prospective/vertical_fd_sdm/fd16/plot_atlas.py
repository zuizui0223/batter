"""Plot the FD16 diagnostic GeoTIFF in longitude/latitude; no interpolation."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.basemap import Basemap
import rasterio
from pyproj import Transformer
p=Path(__file__).resolve().parent/'results'
fig,axes=plt.subplots(3,2,figsize=(13.6,10.7),layout='constrained')
fields=[('I3_fraction','A  Integrated vertical FD','Rao β/γ (%)','magma',100,15),('I3_p3_spread','B  Variation across six P3 assumptions','Range (percentage points)','cividis',100,5),('direct_archive_share','C  Directly observed taxa in source archives','Share of mapped taxa (%)','viridis',100,100),('inside_hull_share','D  Within training trait convex hull','Share of mapped taxa (%)','viridis',100,100),('fine_diet_share','E  Fine-order diet archive coverage','Share of mapped taxa (%)','viridis',100,60),('resolution_fraction_hi','F  Diet refinement: conditional outer upper bound','Maximum allowed β/γ (%)','magma',100,100)]
with rasterio.open(p/'FD16_evidence_atlas.tif') as ds:
    a=ds.transform; h,w=ds.height,ds.width;x=a.c+a.a*np.arange(w+1);y=a.f+a.e*np.arange(h+1);lon=x/abs(a.c)*180;_,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(np.zeros_like(y),y);valid=np.flatnonzero(np.isfinite(lat));r0,r1=valid[0],valid[-1]
    for ax,(field,title,label,cmap,scale,vmax) in zip(axes.flat,fields):
        m=Basemap(projection='cyl',llcrnrlat=-62,urcrnrlat=62,llcrnrlon=-180,urcrnrlon=180,resolution='c',ax=ax)
        m.fillcontinents(color='#e5e5e5',lake_color='white',zorder=0);m.drawcoastlines(color='#9c9c9c',linewidth=.35,zorder=3);m.drawmapboundary(fill_color='white',linewidth=.5)
        z=ds.read(ds.descriptions.index(field)+1)[r0:r1]*scale;z=np.ma.masked_invalid(z);im=ax.pcolormesh(lon,lat[r0:r1+1],z,cmap=cmap,shading='flat',zorder=2,vmin=0,vmax=vmax);cb=fig.colorbar(im,ax=ax,location='bottom',pad=.04,shrink=.77,aspect=36,extend='max' if np.ma.max(z)>vmax else 'neither');cb.set_label(label,fontsize=10);ax.set_title(title,loc='left',fontsize=12,fontweight='bold');m.drawparallels([-30,0,30],linewidth=.2,color='#cccccc');m.drawmeridians([-120,-60,0,60,120],linewidth=.2,color='#cccccc')
fig.suptitle('FD16 | Vertical functional diversity: scenario sensitivity and evidence gaps\n245-taxon source roster · 146-taxon common-domain roster · not calibrated prediction intervals',fontsize=15,fontweight='bold')
fig.savefig(p/'FD16_preview.png',dpi=170,bbox_inches='tight');plt.close(fig)
