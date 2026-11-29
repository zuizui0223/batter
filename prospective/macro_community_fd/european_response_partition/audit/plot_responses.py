"""Draw species estimates with the two pointwise cluster bootstrap intervals."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    data=pd.read_csv(args.results/"point.csv",dtype={"species_key":str})
    data["id"]=data["axis"]+":"+data.species_key
    for scheme in ["spatial","provider"]:
        x=pd.read_csv(args.results/f"{scheme}_intervals.csv")
        x=x.set_index("axis_species").loc[:,["q025","q975"]].add_suffix("_"+scheme)
        data=data.merge(x,left_on="id",right_index=True,validate="1:1")
    names=list(data[data.axis=="r50"].sort_values("estimate").species)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":12,
                         "axes.spines.top":False,"axes.spines.right":False,"axes.spines.left":False,
                         "axes.edgecolor":"#819097","pdf.fonttype":42})
    fig,axes=plt.subplots(1,2,figsize=(11.5,8),sharey=True)
    colors=["#235D72","#AD562A"]
    for ax,axis,title in zip(axes,["r50","pavd"],["Relative vegetation height (R50)","Lower-layer PAVD fraction"]):
        temp=data[data.axis==axis].set_index("species").loc[names]
        y=np.arange(len(names))
        ax.axvline(0,color="#72858A",lw=1.1,ls="--",zorder=1)
        ax.set_axisbelow(True)
        ax.grid(axis="y",color="#ECF0F1",lw=.8)
        for scheme,dy,color in zip(["spatial","provider"],[.115,-.115],colors):
            ax.hlines(y+dy,temp["q025_"+scheme],temp["q975_"+scheme],lw=2.4,color=color,zorder=3)
        ax.plot(temp.estimate,y,"o",color="#172B34",markersize=4.4,zorder=4)
        ax.set_xlim(-.27,.21)
        ax.set_xticks([-.2,-.1,0,.1,.2])
        ax.tick_params(axis="y",length=0,pad=10)
        ax.set_title(title,loc="left",fontweight="bold",fontsize=13,pad=13)
    axes[0].set_yticks(np.arange(len(names)),labels=names,fontstyle="italic")
    fig.subplots_adjust(top=.84,left=.269,bottom=.194,right=.976,wspace=.12)
    fig.text(.035,.953,"European bat records respond differently to forest structure",
             fontsize=19,fontweight="bold",color="#182E39")
    fig.text(.035,.906,"Joint fit for 14 taxa   •   48 spatial blocks   •   36 data providers",
             fontsize=12,color="#41565D")
    fig.text(.60,.120,"Relative log odds per 0.1 increase",ha="center",fontsize=12)
    handles=[Line2D([],[],color=colors[0],lw=2.5,label="Spatial block"),
             Line2D([],[],color=colors[1],lw=2.5,label="Data provider"),
             Line2D([],[],marker="o",linestyle="",color="#172B34",markersize=5,label="Full estimate")]
    fig.legend(handles=handles,loc="lower left",bbox_to_anchor=(.027,.034),ncol=3,frameon=False,
               fontsize=11,handlelength=1.8)
    fig.text(.035,.016,"Lines show pointwise 95% bootstrap intervals. Zero is the mean slope of the 14 taxa.",
             fontsize=10,color="#41565D")
    args.output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(args.output,dpi=155,facecolor="white")
    plt.close(fig)

if __name__=="__main__":
    main()
