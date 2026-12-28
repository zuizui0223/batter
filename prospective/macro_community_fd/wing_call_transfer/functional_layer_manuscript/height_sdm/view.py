"""Render the offline map viewer and fixed-height scientific figure from the NetCDF."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.collections import LineCollection, PolyCollection
from netCDF4 import Dataset
import numpy as np
import pandas as pd
from pyproj import Transformer
from prepare import HERE

MODELS=["relative_suitability","height_only_suitability","uniform_height_suitability",
        "phylogeny_suitability","wing_call_phylogeny_suitability"]


def main():
    coast=json.loads((HERE/"coastline.json").read_text())
    cover=pd.read_csv(HERE/"map_coverage.csv").set_index("species")
    data={}
    yy=Transformer.from_crs(6933,4326,always_xy=True)
    with Dataset(HERE/"forest_height_sdm.nc") as ds:
        x,y=ds["x"][:],ds["y"][:]
        lat_edges=yy.transform(np.zeros(len(y)+1),y[0]+(np.arange(len(y)+1)-.5)*(y[1]-y[0]))[1]
        lon=ds["longitude"][:]
        half_lon=(lon[1]-lon[0])/2
        for si, sp in enumerate(ds["species"][:]):
            cube=ds[MODELS[0]][si].filled(np.nan)
            r,c=np.where(np.isfinite(cube).any(axis=0))
            bounds=np.column_stack([lon[c]-half_lon,lat_edges[r+1],lon[c]+half_lon,lat_edges[r]])
            models={}
            for k in MODELS:
                vals=ds[k][si].filled(np.nan)[:,r,c].T
                if np.isfinite(vals).any():
                    models[k]=np.where(np.isnan(vals),-1,np.rint(vals*100000)).astype(int).tolist()
            data[sp]=dict(region=cover.loc[sp,"region"],bounds=bounds.round(4).tolist(),
                          models=models,cells=len(r),voxels=int(cover.loc[sp,"voxels"]))
    payload=json.dumps(dict(species=data,coast=coast),separators=(",",":"))
    template=(HERE/"viewer_template.html").read_text(encoding="utf-8")
    (HERE/"height_sdm.html").write_text(template.replace("__PAYLOAD__",payload),encoding="utf-8")

    chosen=["pipistrellus_pipistrellus","saccopteryx_bilineata"]
    fig,axes=plt.subplots(2,3,figsize=(12,7.1),layout="constrained")
    cmap=plt.get_cmap("viridis")
    for row,sp in enumerate(chosen):
        one=data[sp];b=np.array(one["bounds"]);vals=np.array(one["models"][MODELS[0]])/1e5
        polys=[[(w,s),(e,s),(e,n),(w,n)] for w,s,e,n in b]
        norm=Normalize(0,vals.max())
        for column,layer in enumerate((0,5,9)):
            ax=axes[row,column]
            ax.add_collection(LineCollection(coast[one["region"]],colors="#77878d",linewidths=.5))
            valid=vals[:,layer]>=0
            patch=PolyCollection([p for p,k in zip(polys,valid) if k],array=vals[valid,layer],
                                 cmap=cmap,norm=norm,edgecolors="none")
            ax.add_collection(patch)
            ax.set(xlim=(b[:,0].min()-2,b[:,2].max()+2),ylim=(b[:,1].min()-2,b[:,3].max()+2),
                   aspect=1/np.cos(np.deg2rad(b[:,1].mean())),facecolor="#edf2f3")
            ax.set_title(f"{2+2*layer}–{4+2*layer} m above ground",fontsize=10)
            ax.tick_params(labelsize=8)
            if column==0:
                ax.set_ylabel(sp.replace("_"," ").capitalize()+"\nLatitude (°)",fontstyle="italic",fontsize=10)
        fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=axes[row,:],shrink=.63,label="Relative suitability")
    fig.suptitle("Forest bat distributions at three heights",fontsize=15)
    fig.supxlabel("Longitude (°)  ·  Colour scale shared across heights within each species",fontsize=10)
    fig.savefig(HERE/"height_slices.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    main()
