"""Show the roster-dependent learning curves alongside one mapped forest calibration."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd
from netCDF4 import Dataset

from common import OUT


def main():
    fig = plt.figure(figsize=(12.5,4.4),layout="constrained")
    grid = fig.add_gridspec(1,3,width_ratios=[1.45,1,1])
    ax = fig.add_subplot(grid[0,0])
    d = pd.read_csv(OUT/"curve.csv").query("draws==2048")
    ax.axhline(0,color="#69717b",lw=.9)
    for key,color,label in [("0","#006a70","Neither species"),("1","#487db3","One species"),("2","#95401f","Both species")]:
        g = d[d.atlantic_species==key]
        ax.plot(g.number,g.call_gain*1000,color=color,label=label,lw=2,marker="o",ms=4)
    ax.spines[["top","right"]].set_visible(False)
    ax.set(xlabel="Local forests added to training",ylabel="Reduction in CRPS (×1,000)",xticks=range(7))
    ax.legend(frameon=False,title="In Atlantic training set",loc="upper left")
    ax.set_title("A   What local data add",loc="left",weight="bold",fontsize=13)
    maps = []
    with Dataset(OUT/"local_layers.nc") as ds:
        lon,lat = ds["lon"][:],ds["lat"][:]
        donor = list(ds["donor"][:]).index("Amana")
        for n,title in enumerate(["B   Carollia perspicillata","C   Uroderma bilobatum"]):
            m = fig.add_subplot(grid[0,n+1])
            maps.append(m)
            delta = ds["overlap_change_from_atlantic"][donor,n]*100
            ok = ~np.ma.getmaskarray(delta)
            m.scatter(lon,lat,s=1,color="#dee1e3",edgecolors="none",rasterized=True)
            sc = m.scatter(lon[ok],lat[ok],c=delta[ok],s=2,cmap="BrBG",norm=TwoSlopeNorm(0,-3,3),
                           edgecolors="none",rasterized=True)
            m.set_title(title,loc="left",weight="bold",fontsize=12)
            m.set(xlabel="Longitude (°)",ylabel="Latitude (°)" if n==0 else "",aspect="equal")
            m.spines[["top","right"]].set_visible(False)
        fig.colorbar(sc,ax=maps,orientation="horizontal",shrink=.84,aspect=28,extend="both",
                     label="Change in overlap with A. lituratus (percentage points)")
    fig.savefig(OUT/"regional_calibration.png",dpi=170,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
