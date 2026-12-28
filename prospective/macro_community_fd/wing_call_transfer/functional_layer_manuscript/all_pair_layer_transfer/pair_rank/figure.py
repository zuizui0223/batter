"""Draw the two previously documented contrasting dyads on a common probability scale."""
import json

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from netCDF4 import Dataset
from pyproj import Transformer

from rank_forecast import BASE, OUT


def main():
    with Dataset(OUT/"pair_rank_sdm.nc") as ds:
        row, col = ds["grid_y"][:].data, ds["grid_x"][:].data
        names = list(zip(ds["species_a"][:],ds["species_b"][:]))
        model = list(ds["model"][:]).index("canopy_BM")
        p, refs = ds["p_b_higher"][model], ds["reference_forests"][:]
    with Dataset(BASE/"bat_layer_sdm.nc") as ds:
        x, y = ds["x"][:].data, ds["y"][:].data
    coastline = json.loads((BASE.parent/"height_sdm/coastline.json").read_text())["South_America"]
    projection = Transformer.from_crs(4326,6933,always_xy=True)
    colors = LinearSegmentedColormap.from_list("rank", ["#af4825","#f7f0d9","#167378"])
    fig, axes = plt.subplots(1,2,figsize=(9.3,4.9), layout="constrained")
    for ax, partner in zip(axes, ["carollia_perspicillata","uroderma_bilobatum"]):
        k = names.index(("artibeus_lituratus",partner))
        surface = np.full((len(y),len(x)),np.nan)
        surface[row,col] = (1-p[k]).filled(np.nan)
        for line in coastline:
            xy = np.asarray(line)
            ax.plot(*projection.transform(xy[:,0],xy[:,1]),color="#9da4a4",linewidth=.65)
        im = ax.pcolormesh(x,y,surface,cmap=colors,vmin=0,vmax=1,shading="nearest",rasterized=True)
        dx,dy = x[1]-x[0],y[0]-y[1]
        ax.set_xlim(x[col.min()]-dx,x[col.max()]+dx)
        ax.set_ylim(y[row.max()]-dy,y[row.min()]+dy)
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title("vs. "+partner.replace("_"," ").capitalize(),fontstyle="italic")
        ax.text(.5,-.04,f"{refs[k]} reference forests  |  {np.isfinite(surface).sum()} shared cells",
                ha="center",transform=ax.transAxes,fontsize=10)
    fig.suptitle("Probability that Artibeus lituratus has the higher upper-layer capture fraction",fontsize=13)
    fig.colorbar(im,ax=axes,location="bottom",shrink=.71,ticks=[0,.25,.5,.75,1],
                 label="New-forest probability under the canopy and phylogeny model")
    fig.savefig(OUT/"focal_rank_map.png",dpi=170,facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
