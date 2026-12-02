"""Evolutionary model profiles and the independently compared Phyllostomus pair."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent


def main():
    profile=pd.read_csv(HERE/"half_life_profiles.csv")
    obs=pd.read_csv(HERE/"observed_sisters.csv").query("forest=='BDFFP'").iloc[0]
    other=pd.read_csv(HERE/"external_forecasts.csv").query("habitat=='all_paired' and model=='planar'").iloc[0]
    cap_a=(obs.high_a+.5)/(obs.high_a+.5+(obs.low_a+.5)*obs.effort_ratio)
    cap_b=(obs.high_b+.5)/(obs.high_b+.5+(obs.low_b+.5)*obs.effort_ratio)
    fig,(a,b)=plt.subplots(1,2,figsize=(10.2,4.15),gridspec_kw={"width_ratios":[1.28,1]})
    colors=["#245988","#ae541e"]
    for (method,g),color in zip(profile.groupby("method",sort=True),colors):
        g=g.sort_values("half_life_ma")
        x=np.arange(len(g))
        a.plot(x,g.relative_deviance,marker="o",markersize=4,linewidth=1.8,
               label={"acoustic":"Acoustic detections","capture":"Mist-net captures"}[method],color=color)
    a.set_xticks([0,1,3,5,7,9,11],["Indep.",".25","1","4","16","64","BM"])
    a.set_xlabel("OU half-life (millions of years)")
    a.set_ylabel("Loss of fit from best model (2 log likelihood)")
    a.legend(frameon=False)
    a.set_title("Evolution of canopy use",loc="left",fontweight="bold")
    for i,(p,q,count) in enumerate([(cap_a,cap_b,["0/9","7/7"]),(other.upper_elongatus_equal,other.upper_hastatus_equal,["0/91","6/10"])]):
        b.plot([i,i],[p,q],color="#c4cbd0",lw=2,zorder=1)
        for j,(value,c,name,raw) in enumerate(zip([p,q],colors,["P. elongatus","P. hastatus"],count)):
            b.scatter(i,value,color=c,s=65,label=name if i==0 else None,zorder=2)
            b.annotate(raw,(i,value),xytext=(8,0),textcoords="offset points",va="center",fontsize=9)
    b.set_xticks([0,1],["BDFFP","Amanã"])
    b.set_xlim(-.36,1.48)
    b.set_ylim(-.05,1.06)
    b.set_yticks([0,.25,.5,.75,1],["0","25","50","75","100"])
    b.set_ylabel("Effort-adjusted canopy share (%)")
    b.set_title("The same sister pair in two forests",loc="left",fontweight="bold")
    b.legend(frameon=False,loc="center",prop={"style":"italic","size":9})
    for ax in (a,b):
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",alpha=.18)
        ax.set_axisbelow(True)
    fig.tight_layout(w_pad=2.5)
    fig.savefig(HERE/"vertical_evolution.png",dpi=180)
    plt.close(fig)


if __name__=="__main__":
    main()
