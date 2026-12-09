"""Publication-sized comparison of trait slopes and actual forest replication."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
DATA = HERE / "results"
mask = pd.read_csv(DATA/"exposure_sensitivity.csv")
v = pd.read_csv(DATA/"exposure_models.csv").iloc[0]
rows = [v, mask.query("sample=='all' and overlap_covariance_weight==.5").iloc[0],
        mask.query("sample!='all' and overlap_covariance_weight==.5").iloc[0]]
fig,(a,b)=plt.subplots(1,2,figsize=(10.4,4.1),gridspec_kw={"width_ratios":[1.3,1]})
fig.subplots_adjust(left=.22,right=.97,top=.82,bottom=.22,wspace=.65)
for y,row in zip([2,1,0],rows):
    for dy,color,field in [(.09,"#12645f","ar"),(-.09,"#b85b32","pf")]:
        a.errorbar(row[field+"_m_per_doubling"],y+dy,xerr=1.96*row[field+"_se"],fmt="o",color=color,capsize=3)
a.axvline(0,color=".65",lw=1,zorder=0)
a.set_yticks([2,1,0],["Tree + mass + region\n307 species","Also range size + overlap¹\n307 species","Same foraging strategy¹\n185 species"])
a.set_ylim(-.52,2.5)
a.set_xlabel("Change in mean foliage height (m)\nper doubling of trait")
for label,color in [("Wing aspect ratio","#12645f"),("Peak frequency","#b85b32")]:
    a.plot([],[],marker="o",lw=0,color=color,label=label)
a.legend(frameon=False,loc="upper center",bbox_to_anchor=(.45,1.14),ncol=2,fontsize=8)
a.set_title("A   Forests within species ranges",loc="left",fontsize=11,weight="bold",pad=32)
s=pd.read_csv(DATA/"observed_coverage.csv").query("strategy=='same' and min_records==5 and min_forests==3").set_index("method")
x=np.arange(2)
consistent=s.loc[["capture","acoustic"],"one_order_only"].to_numpy()
reversed_=s.loc[["capture","acoustic"],"both_orders_seen"].to_numpy()
b.bar(x,consistent,width=.56,color="#457591",label="One order")
b.bar(x,reversed_,bottom=consistent,width=.56,color="#e4b55f",label="Both orders")
for i in range(2):
    b.text(i,consistent[i]/2,str(consistent[i]),ha="center",va="center",color="white",weight="bold")
    b.text(i,consistent[i]+reversed_[i]/2,str(reversed_[i]),ha="center",va="center",weight="bold")
b.set_xticks(x,["Capture","Acoustic"])
b.set_ylabel("Species pairs in ≥3 forests")
b.set_ylim(0,31)
b.set_title("B   Observed upper-layer ranks",loc="left",fontsize=11,weight="bold",pad=32)
b.legend(frameon=False,loc="upper center",bbox_to_anchor=(.5,1.14),ncol=2,fontsize=8)
for ax in [a,b]:
    ax.spines[["right","top"]].set_visible(False)
fig.text(.025,.02,"¹ Equal covariance weights for the phylogeny and shared forest cells. Intervals are conditional normal approximations (±1.96 SE).",fontsize=8)
fig.savefig(HERE/"macro_scale.png",dpi=190,bbox_inches="tight",facecolor="white")
