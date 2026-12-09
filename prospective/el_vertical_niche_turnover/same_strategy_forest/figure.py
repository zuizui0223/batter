"""Show which forest differences a two-layer SDM can represent."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
import numpy as np
import pandas as pd

from inputs import HERE
from map_comparison import arrays

names,q,lon,lat=arrays()
field=pd.read_csv(HERE/"forest_differences.csv")
cases=[("carollia_perspicillata","sturnira_tildae","S. tildae − C. perspicillata"),
       ("artibeus_lituratus","artibeus_obscurus","A. obscurus − A. lituratus")]
fig,ax=plt.subplots(1,3,figsize=(11.6,5.6),gridspec_kw={"width_ratios":[1.05,.95,.66]})
ax[2].axis("off")
palette=["#007f78","#254e83"]
for k,(a,b,label) in enumerate(cases):
    g=field[(field.a==a)&(field.b==b)].sort_values("delta")
    ids=np.arange(len(g))
    ax[k].axvspan(-5,5,color="#eceef0")
    ax[k].axvline(0,color="#77828a",lw=.8)
    ax[k].hlines(ids,0,g.delta,color=palette[k],alpha=.5,lw=2)
    ax[k].scatter(g.delta,ids,color=palette[k],s=28,zorder=3)
    at=g.forest.eq("PedrasGrandes").to_numpy()
    if at.any():
        ax[k].scatter(g.delta[at],ids[at],s=65,marker="x",color="#a23d2b",zorder=4)
    delta=100*(q[names.index(b)]-q[names.index(a)])
    cells=delta[np.isfinite(delta)]
    y=len(g)+.7
    ax[k].plot([cells.min(),cells.max()],[y,y],lw=5,solid_capstyle="round",color="#b97426")
    ax[k].plot(np.median(cells),y,"D",ms=6,color="#633700")
    ax[k].set(yticks=list(ids)+[y],yticklabels=[s.replace("_"," ") for s in g.forest]+["3D map"],xlim=(-53,53),
                xticks=[-50,-25,0,25,50],ylim=(-1,y+.8),xlabel="Upper-layer difference (pp)")
    ax[k].set_title(label,fontstyle="italic",fontsize=12,loc="left",pad=12)
    ax[k].tick_params(axis="y",length=0,labelsize=8)
    ax[k].spines[["left","top","right"]].set_visible(False)
ax[2].text(0,.90,"How to read",weight="bold",transform=ax[2].transAxes)
ax[2].text(0,.80,"Each point is an effort-adjusted\ndifference in capture share in\none forest. Grey marks ±5 pp.",va="top",fontsize=9,linespacing=1.6,transform=ax[2].transAxes)
ax[2].text(0,.57,"The brown bar spans predictions\nacross shared horizontal cells\nof the two-layer Brownian map.\nThe diamond marks the median.",va="top",fontsize=9,linespacing=1.6,transform=ax[2].transAxes)
ax[2].text(0,.25,"×   Upper and lower sampling\n     periods differed at this site.",va="top",fontsize=9,linespacing=1.6,color="#973a2b",transform=ax[2].transAxes)
fig.subplots_adjust(left=.12,right=.985,top=.9,bottom=.14,wspace=.61)
fig.savefig(HERE/"forest_and_map.png",dpi=180,bbox_inches="tight",facecolor="white")
