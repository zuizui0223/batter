"""Compare mapped overlap and observed within-forest layer contrasts for every congeneric pair."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
m = pd.read_csv(HERE/"map_pairs.csv")
field = pd.read_csv(HERE/"forest_pairs.csv").query("min_count >= 5")
congeners = m[m.a.str.split("_").str[0]==m.b.str.split("_").str[0]].sort_values(["region","overlap"])
palette = dict(Aargau="#004488",Amana="#117733",BDFFP="#44aa99",Bavarian="#aa4499",
               Belarus_E1="#cc6677",Thayatal="#aa6600")
fig,(left,right) = plt.subplots(1,2,figsize=(10.0,6.1),sharey=True,gridspec_kw={"width_ratios":[1,1.2]})
labels = []
for j,row in enumerate(congeners.itertuples()):
    g, first = row.a.split("_")
    second = row.b.split("_")[1]
    labels.append(f"{g.capitalize()}  {first} / {second}")
    left.plot(row.overlap,j,"o",color="#315a73",ms=6)
    sub=field[(field.a==row.a)&(field.b==row.b)]
    for offset,r in zip(np.linspace(-.15,.15,len(sub)),sub.itertuples()):
        right.scatter(r.observed_gap,j+offset,color=palette[r.forest],s=37,label=r.forest,edgecolors="white",linewidths=.5)
left.set(yticks=range(len(labels)),yticklabels=labels,xlim=(0,1.04),xlabel="Height-profile overlap (0–1)",title="3D map on shared height bands")
right.axvline(0,color="#555555",lw=1)
right.set(xlim=(-1.02,1.02),xlabel="Layer position of second species minus first",title="Recordings in the same forest")
left.invert_yaxis()
for ax in (left,right):
    ax.grid(axis="x",color=".9")
    ax.set_axisbelow(True)
    ax.spines[["top","right"]].set_visible(False)
handles,legend = right.get_legend_handles_labels()
key = dict(zip(legend,handles))
fig.legend([key[k] for k in sorted(key)],sorted(key),loc="lower center",ncol=6,frameon=False,fontsize=8)
fig.subplots_adjust(left=.36,bottom=.18,right=.98,wspace=.1)
fig.savefig(HERE/"congeneric_pairs.png",dpi=170)
plt.close(fig)
