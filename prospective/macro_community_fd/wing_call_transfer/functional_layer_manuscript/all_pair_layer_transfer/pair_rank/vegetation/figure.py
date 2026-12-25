"""Show the geographic projections and the independently scored forest-level gains."""
import json

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from netCDF4 import Dataset
import numpy as np
import pandas as pd
from pyproj import Transformer

from profiles import OUT, BASE


def main():
    shores = json.loads((BASE.parent/"height_sdm/coastline.json").read_text())["South_America"]
    xy = Transformer.from_crs(4326,6933,always_xy=True)
    palette = LinearSegmentedColormap.from_list("upper",["#b44b2d","#fbf0cf","#13717a"])
    fig = plt.figure(figsize=(13,5),layout="constrained")
    grid = fig.add_gridspec(2,3,height_ratios=[1,.06],width_ratios=[1,1,1.2])
    maps = [fig.add_subplot(grid[0,i]) for i in range(2)]
    with Dataset(OUT/"structure_layer_sdm.nc") as ds:
        r,c = ds["row"][:].data,ds["col"][:].data
        x,y = ds["x"][:].data,ds["y"][:].data
        for n,ax in enumerate(maps):
            for line in shores:
                coord = np.asarray(line)
                ax.plot(*xy.transform(coord[:,0],coord[:,1]),color="#aab4b4",lw=.7,zorder=0)
            vals = ds["p_a_higher"][n].filled(np.nan)
            pixels = np.full((r.max()-r.min()+1,c.max()-c.min()+1),np.nan)
            pixels[r-r.min(),c-c.min()] = vals
            ax.imshow(pixels,extent=[x.min()-6000,x.max()+6000,y.min()-6000,y.max()+6000],origin="upper",
                      interpolation="nearest",cmap=palette,vmin=0,vmax=1)
            ax.set_xlim(x.min()-24000,x.max()+24000)
            ax.set_ylim(y.min()-24000,y.max()+24000)
            ax.set_axis_off()
            ax.set_title("A. lituratus vs.\n"+ds["pair_b"][n].replace("_"," ").capitalize(),fontstyle="italic")
    fig.colorbar(ScalarMappable(norm=Normalize(0,1),cmap=palette),cax=fig.add_subplot(grid[1,:2]),
                 orientation="horizontal",label="Probability that A. lituratus has the higher upper-layer capture fraction")
    ax = fig.add_subplot(grid[0,2])
    sites = pd.read_csv(OUT/"full_trait_forests.csv").query("scenario=='all_traits' and holdout=='five_together'")
    scores = sites.pivot(index="forest",columns="model",values="reverse_brier")
    ys = np.arange(len(scores))
    for model,offset,color,label in [("call_interaction",-.14,"#13717a","Peak frequency"),
                                     ("wing_interaction",.14,"#aa552f","Wing aspect ratio")]:
        vals = scores.traits_canopy_profile-scores[model]
        ax.scatter(vals,ys+offset,c=color,s=44,label=label)
    ax.axvline(0,color="#707979",lw=.9)
    ax.set_yticks(ys,[s.replace("_"," ") for s in scores.index])
    ax.invert_yaxis()
    ax.set_xlabel("Decrease in reversal Brier score")
    ax.set_title("Five forests held out together")
    ax.spines[["top","right"]].set_visible(False)
    ax.legend(loc="lower right",frameon=False,fontsize=8)
    fig.savefig(OUT/"structure_rank.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    main()
