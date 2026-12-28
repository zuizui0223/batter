"""Same wing score, original and northern European forest-record responses."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
data=pd.read_csv(out/"vertical_cluster_intervals.csv").query("labels=='original' and scheme=='block'")
levels=["europe","north","north_minus_europe"]
fig,ax=plt.subplots(figsize=(7.4,3.4),layout="constrained")
for scope,shift,label,color in [("all",.12,"All matched species (9)","#146458"),("core",-.12,"Without N. leisleri (8)","#9b5019")]:
    d=data[data.scope.eq(scope)].set_index("outcome").loc[levels]
    ax.errorbar(d.slope,np.arange(3)+shift,xerr=np.array([d.slope-d.low,d.high-d.slope]),fmt="o",label=label,color=color,capsize=3)
ax.axvline(0,color="#555555",lw=.9)
ax.set_yticks(range(3),["Original European region","Northern region","North minus original"])
ax.set_ylim(-.45,2.55)
ax.set_xlabel("Change in R50 response per SD of the wing-model score")
ax.legend(loc="upper left",bbox_to_anchor=(0,1.20),ncol=2,frameon=False,fontsize=9)
ax.spines[["right","top"]].set_visible(False)
fig.savefig(out/"vertical_response_transfer.png",dpi=220,bbox_inches="tight")
