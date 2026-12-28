from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
geo=pd.read_csv(out/"regional_species.csv")
g=geo[(geo.region=="Europe")&(geo.guild=="OA")].pivot(index="name",columns="grain",values="change").sort_values(10)
sites=pd.read_csv(out/"held_forests.csv")
s=sites.query("test=='guild' and holdout=='forest' and method=='acoustic' and minimum==5 and support=='all'")
s=s.sort_values(["region","forest"]).reset_index(drop=True)
fig,axes=plt.subplots(1,2,figsize=(10.6,4.05),constrained_layout=True)
ax=axes[0]
for i,(_,r) in enumerate(g.iterrows()):
    ax.plot(100*r[[5,10]],[i,i],color="#afbabd",linewidth=1.5)
ax.scatter(g[5]*100,np.arange(len(g)),facecolors="white",edgecolors="#156b80",s=45,label="5 × 5 blocks",zorder=2)
ax.scatter(g[10]*100,np.arange(len(g)),color="#156b80",s=21,label="10 × 10 blocks",zorder=3)
ax.set_yticks(range(len(g)),[name.replace("_"," ").capitalize() for name in g.index],fontstyle="italic")
ax.set(xlabel="Northern minus southern range incidence (pp)",title="A. European open-air foragers",xlim=(-51,37))
ax.legend(frameon=False,loc="lower right",fontsize=8)
ax=axes[1]
palette={"South_America":"#147a6a","Europe":"#496f9b","North_America":"#ab5d42"}
for region,group in s.groupby("region"):
    ax.scatter(group.observed_pp,group.index,label=region.replace("_"," "),color=palette[region],s=34)
ax.set_yticks(range(len(s)),[f"{r.forest} ({r.pairs})" for r in s.itertuples()])
ax.set(xlabel="Open-air minus edge upper-layer records (pp)",title="B. Within-forest acoustic differences",xlim=(-18,91))
ax.legend(frameon=False,loc="upper right",fontsize=8)
for ax in axes:
    ax.axvline(0,color="#797f81",linewidth=.8,linestyle="--",zorder=0)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0)
    ax.set_axisbelow(True)
    ax.grid(axis="x",alpha=.12)
fig.savefig(out/"macro_comparison.png",dpi=180,bbox_inches="tight")
