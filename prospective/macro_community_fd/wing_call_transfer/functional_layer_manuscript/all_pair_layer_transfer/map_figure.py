"""Geographic slices from the saved two-layer SDM on a shared scale."""
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from netCDF4 import Dataset
from pyproj import Transformer

HERE = Path(__file__).resolve().parent
SPECIES = ["artibeus_lituratus","carollia_perspicillata"]


def main():
    with Dataset(HERE/"bat_layer_sdm.nc") as ds:
        names = list(ds["species"][:])
        model = list(ds["model"][:]).index("canopy_BM")
        x,y=ds["x"][:],ds["y"][:]
        idx=[names.index(s) for s in SPECIES]
        layers=ds["relative_suitability"][model,idx,:,:,:]
        h=ds["horizontal_suitability"][idx]
    xy=Transformer.from_crs(4326,6933,always_xy=True)
    coast=json.loads((HERE.parent/"height_sdm/coastline.json").read_text())["South_America"]
    f,axs=plt.subplots(2,3,figsize=(10.7,7.1),layout="constrained")
    figdata=np.ma.concatenate([h[:,None],layers],axis=1)
    support=np.any(~np.ma.getmaskarray(h),axis=0)
    r,c=np.where(support)
    dx,dy=x[1]-x[0],y[0]-y[1]
    bounds=[x[c.min()]-1.5*dx,x[c.max()]+1.5*dx,y[r.max()]-1.5*dy,y[r.min()]+1.5*dy]
    coords=pd.read_csv(HERE/"sdm_forest_inputs.csv")
    for i,(s,row) in enumerate(zip(SPECIES,axs)):
        for j,ax in enumerate(row):
            ax.set_facecolor("#f4f3ec")
            for polygon in coast:
                a=np.asarray(polygon)
                ax.plot(*xy.transform(a[:,0],a[:,1]),color="#b0b6ad",linewidth=.55)
            im=ax.pcolormesh(x,y,figdata[i,j],shading="nearest",cmap="viridis",
                             norm=Normalize(0,1),rasterized=True)
            px,py=xy.transform(coords.lon.to_numpy(),coords.lat.to_numpy())
            ax.scatter(px,py,s=9,marker="o",facecolor="white",edgecolor="#343b3a",linewidth=.48)
            ax.set_xlim(*bounds[:2]);ax.set_ylim(*bounds[2:]);ax.set_aspect("equal")
            ax.set_xticks([]);ax.set_yticks([])
            if i==0:
                ax.set_title(["Horizontal","Lower forest layer","Upper forest layer"][j],fontsize=13)
            if j==0:
                ax.set_ylabel(s.replace("_"," ").capitalize(),fontstyle="italic",fontsize=12)
    f.colorbar(im,ax=axs,shrink=.7,label="Relative suitability (equal layer effort)")
    f.suptitle("How horizontal suitability is distributed between forest layers",fontsize=16)
    f.savefig(HERE/"layer_sdm_slices.png",dpi=170,facecolor="white")
    plt.close(f)


if __name__=="__main__":
    main()
