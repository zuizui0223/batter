"""Publication figure. All axes use absolute percentage-point scales."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
s=pd.read_csv(HERE/"scores.csv")
s=s[(s.trait=="calls") & (s.baseline=="wing") & (s.split=="forest")
    & (s.method=="acoustic") & (s.endpoint=="activity")]
f=pd.read_csv(HERE/"feeding_summary.csv")
f=f[f.min_passes_each==1].set_index("towers")
plt.rcParams.update({"font.size":10,"axes.spines.right":False,"axes.spines.top":False,
                     "axes.spines.left":False,"font.family":"DejaVu Sans","svg.fonttype":"none"})
fig,(a,b)=plt.subplots(1,2,figsize=(10.9,4.9),gridspec_kw={"width_ratios":[1.55,1]},layout="constrained")
blue="#176881"
orange="#af4e24"
names=["Amana","Bavarian","Aargau","Thayatal","Belarus_E1","Greensboro"]
for i,(n,dy,col,mark) in enumerate([(5,-.13,blue,"o"),(10,.13,orange,"D")]):
    part=s[s.cutoff==n].set_index("forest").reindex(names)
    a.scatter(100*part.gap_gain,np.arange(len(names))+dy,color=col,marker=mark,s=45,label=f"Minimum {n} records",zorder=3)
    for j,row in enumerate(part.itertuples()):
        if np.isfinite(row.gap_gain):
            a.annotate(str(int(row.species)),(100*row.gap_gain,j+dy),xytext=(6,0),textcoords="offset points",va="center",fontsize=8)
a.set_yticks(range(6),["Amanã","Bavarian","Aargau","Thayatal","Belarus E1","Greensboro*"])
a.axhline(4.5,color=".8",lw=.8)
a.set(xlim=(-74,66),ylim=(5.65,-.75),xlabel="Reduction in species-pair error (percentage points)")
a.set_title("A   Adding calls to wings and phylogeny",loc="left",fontweight="bold",fontsize=11,pad=14)
a.legend(loc="upper center",bbox_to_anchor=(.5,-.18),ncol=2,frameon=False,fontsize=9)
loc=["both","green","red"]
for i,k in enumerate(loc):
    row=f.loc[k]
    b.plot(100*np.array([row.leave_one_night_min,row.leave_one_night_max]),[i,i],lw=3,color=blue)
    b.plot(100*row.mean_rate_difference,i,"o",color=blue,ms=7)
b.set(yticks=range(3),yticklabels=["Both towers","Green tower","Red tower"],ylim=(2.6,-.65),xlim=(-16,20),
      xlabel="Upper − lower buzzes per 100 passes")
b.set_title("B   Foraging attempts in Nouragues",loc="left",fontweight="bold",fontsize=11,pad=14)
for ax in (a,b):
    ax.axvline(0,color=".35",lw=.9,zorder=0)
    ax.grid(axis="x",color="#e4e8ea",lw=.65)
    ax.tick_params(axis="y",length=0)
fig.savefig(HERE/"validation.png",dpi=195,bbox_inches="tight",facecolor="white")
