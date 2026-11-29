"""Plot the two distinct forecast comparisons for each held-out region."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

REGIONS = ["Africa", "Australasia", "East_Asia", "Europe", "North_America", "South_America"]
LABELS = ["Africa", "Australasia", "East Asia", "Europe", "North America", "South America"]
COLORS = ["#17726d", "#b44b32"]

def plot(data, out):
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.65), sharey=True, layout="constrained")
    for axis, cohort, title in zip(ax, ["primary","broad"], ["234 wing-matched species","1,034 species"]):
        for i,r in enumerate(REGIONS):
            for j,(forecast,baseline) in enumerate([("C","T"),("CL","L")]):
                y = len(REGIONS)-1-i + (0.13 if j==0 else -0.13)
                gains=[]
                for grain in ["5","10"]:
                    m=data[cohort][grain]["regions"][r]
                    gains.append(100*(1-m[forecast]/m[baseline]))
                axis.plot(gains,[y,y],lw=1.35,color=COLORS[j],alpha=.8)
                for x,mark in zip(gains,["o","s"]):
                    axis.plot(x,y,marker=mark,markersize=5.7,markerfacecolor=COLORS[j] if mark=="o" else "white",
                              markeredgecolor=COLORS[j],markeredgewidth=1.25)
        axis.axvline(0,color="#41484b",lw=1,zorder=0)
        axis.set_title(title,loc="left",fontweight="bold",fontsize=12)
        axis.spines[["right","top","left"]].set_visible(False)
        axis.grid(axis="x",color="#e1e5e6",lw=.6)
        axis.xaxis.set_major_locator(MaxNLocator(nbins=6))
        axis.tick_params(axis="y",length=0)
        axis.set_ylim(-.55,len(REGIONS)-.45)
    left=min(a.get_xlim()[0] for a in ax)
    right=max(a.get_xlim()[1] for a in ax)
    for a in ax:a.set_xlim(left,right)
    ax[0].set_yticks(range(len(LABELS)),list(reversed(LABELS)))
    fig.supxlabel("Reduction in held-out strategy MSE (%)",fontsize=11)
    legend=[Line2D([],[],color=c,lw=3,label=t) for c,t in zip(COLORS,["Climate vs regional mean","Climate + latitude vs latitude"])]
    legend+=[Line2D([],[],linestyle="None",marker="o",color="#455258",label="5 × 5 cells"),
             Line2D([],[],linestyle="None",marker="s",color="#455258",markerfacecolor="white",label="10 × 10 cells")]
    fig.legend(handles=legend,loc="outside upper center",ncols=4,frameon=False,fontsize=9.6)
    fig.savefig(out,dpi=210,bbox_inches="tight",facecolor="white")
    plt.close(fig)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("scores",type=Path);p.add_argument("output",type=Path)
    a=p.parse_args();plot(json.loads(a.scores.read_text()),a.output)
