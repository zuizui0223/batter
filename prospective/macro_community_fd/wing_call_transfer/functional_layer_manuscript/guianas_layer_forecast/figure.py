"""Figure for the external sister-pair and community forecast."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import rasterio
from rasterio.warp import transform

from forecast import HERE, BASE

def main():
    plt.rcParams.update({"font.size":10,"font.family":"DejaVu Sans"})
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11.6,5.0),gridspec_kw={"width_ratios":[1.12,1]})
    with rasterio.open(HERE/"paired_forest_layers.tif") as ds, rasterio.open(
            BASE/"sister_species_layers/phyllostomus_layers.tif") as old:
        h=old.read(1)!=old.nodata
        fixed=ds.read(1)!=ds.nodata
        varying=ds.read(5)!=ds.nodata
        colors=["#e1e2de","#a4c9ac","#185f51"]
        grid=np.where(varying,2,np.where(fixed,1,np.where(h,0,np.nan)))
        rr,cc=np.where(h)
        i,j,k,l=rr.min()-1,rr.max()+2,cc.min()-1,cc.max()+2
        xx=(ds.transform.c+np.arange(k,l+1)*ds.transform.a).tolist()
        yy=(ds.transform.f+np.arange(i,j+1)*ds.transform.e).tolist()
        lon,_=transform(ds.crs,"EPSG:4326",xx,[0]*len(xx))
        _,lat=transform(ds.crs,"EPSG:4326",[0]*len(yy),yy)
        ax.pcolormesh(lon,lat,grid[i:j,k:l],cmap=ListedColormap(colors),vmin=-.5,vmax=2.5)
    sites=pd.read_csv(HERE/"site_support.csv")
    for name,g in sites.groupby("forest"):
        ext=name in ("Paracou","Iwokrama")
        ax.scatter(g.lon,g.lat,s=23 if ext else 25,c="#9c442f" if ext else "#293742",
                   marker="o" if ext else "^",edgecolors="white",linewidths=.4)
        if ext:
            off=(6,12) if name=="Paracou" else (-55,15)
            ax.annotate(name,(g.lon.mean(),g.lat.mean()),xytext=off,textcoords="offset points",
                        fontsize=9,arrowprops=dict(arrowstyle="-",color="#635d53"))
    ax.set(xlabel="Longitude (°)",ylabel="Latitude (°)",title="A   Where each model predicts")
    ax.legend(handles=[Patch(color=c,label=t) for c,t in zip(colors,["Shared horizontal range","Evergreen forest scenario",
                  "Within training canopy heights"])]+[Line2D([],[],color="#293742",marker="^",linestyle="none",label="Brazilian training forest")],
              fontsize=8,frameon=False,loc="lower left")
    s=pd.read_csv(HERE/"sister_forecasts.csv")
    s=s[s.model=="three_forests"].set_index(["target","observation"])
    old=pd.read_csv(BASE/"integrated_layer_transfer/sister_layers.csv")
    alternative=old.loc[(old.a=="phyllostomus_elongatus")&(old.cutoff==5)&(old.effort=="results_text"),"signed_gap"].item()
    old=old[(old.a=="phyllostomus_elongatus")&(old.cutoff==5)&(old.effort!="results_text")].set_index("forest")
    names=["BDFFP","Amanã","Catuaba","Paracou","Iwokrama"]
    vals=list(old.loc[["BDFFP","Amana","Catuaba"],"signed_gap"])+[
        s.loc[("Paracou_all","corrected"),"observed_gap"],s.loc[("Iwokrama_pooled","published_rate"),"observed_gap"]]
    fixed=s.iloc[0].predicted_gap
    bx.axvline(100*fixed,ls="--",lw=1.3,color="#296555",label="Prediction from three Brazilian forests")
    bx.scatter(100*np.array(vals[:3]),range(3),marker="^",color="#293742",s=46,zorder=3,label="Training forest")
    bx.scatter(100*np.array(vals[3:]),[3,4],color="#9c442f",s=46,zorder=3,label="External forest")
    ci=pd.read_csv(HERE/"count_uncertainty.csv").set_index("target").loc["Paracou_all"]
    bx.plot(100*np.array([ci.lower025,ci.upper975]),[3,3],color="#9c442f",lw=2)
    bounds=s.loc["Iwokrama_pooled"].loc[["min_compatible_corrected","max_compatible_corrected"],"observed_gap"]
    bx.plot(100*bounds.to_numpy(),[4.17,4.17],lw=3,color="#986e40")
    bx.scatter([100*alternative],[2],facecolors="white",edgecolors="#293742",s=34,zorder=3)
    bx.set(yticks=range(5),yticklabels=names,xlim=(0,100),ylim=(4.65,-.6),
           xlabel="Upper capture share of P. hastatus minus P. elongatus\n(percentage points)",title="B   Does the Brazilian gap transfer?")
    bx.grid(axis="x",alpha=.18);bx.legend(fontsize=8,frameon=False,loc="lower left",bbox_to_anchor=(0,-.40))
    fig.subplots_adjust(left=.07,right=.98,bottom=.25,top=.89,wspace=.32)
    fig.savefig(HERE/"external_forests.png",dpi=180)
    plt.close(fig)

if __name__=="__main__":
    main()
