from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.basemap import Basemap
import rasterio
from pyproj import Transformer
p=Path(__file__).parent/'results'
f=pd.read_csv(p/'cells.csv'); f=f[f.primary_support].copy()
fig,axes=plt.subplots(2,1,figsize=(10.5,9.1),layout='constrained')
with rasterio.open(p/'relative_FD_atlas.tif') as ds:
    a=ds.transform; h,w=ds.height,ds.width; x=a.c+a.a*np.arange(w+1); y=a.f+a.e*np.arange(h+1); lon=x/abs(a.c)*180;_,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(np.zeros_like(y),y);valid=np.flatnonzero(np.isfinite(lat));r0,r1=valid[0],valid[-1];assert np.isfinite(lat[r0:r1+1]).all()
    for ax,band,title,label,cmap,scale in [(axes[0],1,'A  Horizontal functional diversity (Rao Q)', 'Rao Q','viridis',1),(axes[1],4,'B  Vertical share of functional diversity',r'$100\times\beta/\gamma$ (%)','magma',100)]:
        m=Basemap(projection='cyl',llcrnrlat=-62,urcrnrlat=62,llcrnrlon=-180,urcrnrlon=180,resolution='c',ax=ax)
        m.fillcontinents(color='#e8e8e8',lake_color='white',zorder=0);m.drawcoastlines(color='#919191',linewidth=.4,zorder=3);m.drawmapboundary(fill_color='white',linewidth=.5)
        z=ds.read(band)[r0:r1]*scale;z=np.ma.masked_invalid(z);im=ax.pcolormesh(lon,lat[r0:r1+1],z,cmap=cmap,shading='flat',zorder=2,vmin=0);cb=fig.colorbar(im,ax=ax,location='bottom',pad=.035,shrink=.66,aspect=42);cb.set_label(label,fontsize=10);ax.set_title(title,loc='left',fontsize=13,fontweight='bold')
        m.drawparallels([-30,0,30],labels=[1,0,0,0],fontsize=8,linewidth=.2,color='#bbbbbb');m.drawmeridians([-120,-60,0,60,120],labels=[0,0,0,1],fontsize=8,linewidth=.2,color='#bbbbbb')
fig.suptitle('Relative-height functional diversity in bats | FD2 scenario atlas\n245 taxa · 4,537 cells with ≥5 species · scenario, not validated occupancy',fontsize=13,fontweight='bold')
fig.savefig(p/'atlas_preview.png',dpi=170,bbox_inches='tight');plt.close(fig)
