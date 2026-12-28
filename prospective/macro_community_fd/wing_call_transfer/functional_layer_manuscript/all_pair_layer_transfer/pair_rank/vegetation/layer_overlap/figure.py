"""Plot local overlap maps and field evidence at fixed rank."""
import json

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from netCDF4 import Dataset
import numpy as np
import pandas as pd
from pyproj import Transformer

from overlap import OUT
from profiles import BASE
from structure_sdm import FOCAL


def main():
    shores = json.loads((BASE.parent/"height_sdm/coastline.json").read_text())["South_America"]
    proj = Transformer.from_crs(4326,6933,always_xy=True)
    fig = plt.figure(figsize=(13.4,5.4),layout="constrained")
    gs = fig.add_gridspec(2,3,width_ratios=[1,1,1.15],height_ratios=[1,.04])
    maps = [fig.add_subplot(gs[0,j]) for j in range(2)]
    palette = "viridis"
    norm = Normalize(.65,.90)
    with Dataset(OUT/"two_layer_overlap.nc") as ds:
        r,c,x,y = [ds[v][:].data for v in ["row","col","x","y"]]
        names = list(zip(ds["a"][:],ds["b"][:]))
        for ax,partner in zip(maps,FOCAL[1:]):
            index = names.index((FOCAL[0],partner))
            for line in shores:
                xy = np.asarray(line)
                ax.plot(*proj.transform(xy[:,0],xy[:,1]),color="#9ca6a6",lw=.7)
            grid = np.full((r.max()-r.min()+1,c.max()-c.min()+1),np.nan)
            grid[r-r.min(),c-c.min()] = ds["expected_overlap"][index].filled(np.nan)
            ax.imshow(grid,extent=[x.min()-6000,x.max()+6000,y.min()-6000,y.max()+6000],origin="upper",
                      cmap=palette,norm=norm,interpolation="nearest",zorder=2)
            ax.set_xlim(x.min()-24000,x.max()+24000)
            ax.set_ylim(y.min()-24000,y.max()+24000)
            ax.set_axis_off()
            ax.set_title("A. lituratus and\n"+partner.replace("_"," ").capitalize(),fontstyle="italic")
    fig.colorbar(ScalarMappable(norm=norm,cmap=palette),cax=fig.add_subplot(gs[1,:2]),orientation="horizontal",
                 label="Expected two-layer overlap in a supported cell (D)")
    ax = fig.add_subplot(gs[0,2])
    data = pd.read_csv(OUT/"stable_summary.csv").query("scope=='all' and state=='stable'")
    rows = data.set_index(["region","cutoff"]).loc[[("all",5),("all",10),("additional",5),("additional",10)]]
    y = np.array([3.4,2.6,1.2,.4])
    ax.hlines(y,rows.null_abs_change*100,rows.obs_abs_change*100,color="#89929b",lw=1.4)
    ax.scatter(rows.null_abs_change*100,y,color="#777e8f",s=52,label="Conditional null",zorder=3)
    ax.scatter(rows.obs_abs_change*100,y,color="#007e83",s=62,label="Recorded",zorder=3)
    ax.set_yticks(y,["All forests · ≥5","All forests · ≥10","Five forests · ≥5","Five forests · ≥10"])
    ax.set_ylim(-.65,4.0)
    ax.set_xlim(0,27)
    ax.set_xlabel("Absolute change in D (percentage points)")
    ax.set_title("Same pair, same upper-layer rank")
    ax.spines[["right","top"]].set_visible(False)
    ax.legend(frameon=False,loc="lower left",fontsize=9)
    fig.savefig(OUT/"overlap_and_rank.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    main()
