"""Preview the supported European portion of the two relative-height bands for one species."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import rasterio
from rasterio.transform import from_bounds
from rasterio.warp import reproject, Resampling

HERE=Path(__file__).resolve().parent
species="pipistrellus_pipistrellus"
extent=(-12,36,36,62)
west,east,south,north=extent
shape=(156,288)
transform=from_bounds(west,south,east,north,shape[1],shape[0])
fig,axs=plt.subplots(1,3,figsize=(11.0,3.95),sharex=True,sharey=True)
fig.subplots_adjust(left=.058,right=.91,top=.68,bottom=.27,wspace=.10)
fig.text(.057,.92,"One geographic cell, two forest layers",fontsize=18,weight="bold")
fig.text(.057,.83,"Common pipistrelle  ·  European window of the experimental climate × foraging model",fontsize=11)
norm=Normalize(0,1);cmap=plt.get_cmap("viridis")
with rasterio.open(HERE/(species+".tif")) as src:
    for ax,band,title in zip(axs,[1,6,7],["Climatic range score","Lower-layer score","Canopy-layer score"]):
        array=np.full(shape,np.nan,dtype="float32")
        reproject(src.read(band),array,src_transform=src.transform,src_crs=src.crs,src_nodata=src.nodata,
                  dst_transform=transform,dst_crs="EPSG:4326",dst_nodata=np.nan,resampling=Resampling.nearest)
        assert np.isfinite(array).any()
        ax.imshow(array,extent=extent,origin="upper",norm=norm,cmap=cmap,aspect="auto")
        ax.set_title(title,fontsize=10.8);ax.set_facecolor("#eeeeee")
        ax.set_xticks([0,15,30],["0°","15° E","30° E"]);ax.set_yticks([40,50,60],["40° N","50° N","60° N"])
        ax.tick_params(labelsize=8,length=2)
        for spine in ax.spines.values():spine.set_color("#aaaaaa")
cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=fig.add_axes([.929,.29,.013,.36]))
cb.ax.tick_params(labelsize=8)
fig.text(.058,.135,"Grey = outside model support. Layer scores sum to the climatic score; they are conditional on forest habitat.",fontsize=9)
fig.text(.058,.068,"Native cells are ~96 km. Vertical bands follow survey-relative detector layers. No local prey density or occupancy was measured.",fontsize=8.6)
fig.savefig(HERE/"raster_preview.png",dpi=165,facecolor="white");plt.close(fig)
