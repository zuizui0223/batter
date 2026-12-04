from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

OUT = Path(__file__).resolve().parent
sites = pd.read_csv(OUT/"marker_support.csv")
sites = sites[sites.landscape != "Marker_tower"].copy()
sites["habitat"] = sites.landscape.where(sites.landscape != "Nouragues", sites.layer)
groups = sites.groupby("habitat")[["sets","varying_sets"]].sum().loc[["above","below","Marker","Sabah"]]
fig, ax = plt.subplots(figsize=(8,3.6))
names = ["Nouragues · above canopy","Nouragues · below canopy","Marker · natural forest ground","Sabah · riparian forest"]
for i, ((_,row), label) in enumerate(zip(groups.iterrows(),names)):
    ax.barh(i,row.sets,color="#dbe5ea",height=.58)
    ax.barh(i,row.varying_sets,color="#167a76",height=.58)
    ax.text(row.sets+5,i,f"{row.varying_sets} / {row.sets}",va="center",fontsize=10)
ax.set(yticks=range(len(names)), yticklabels=names, xlim=(0,530), xlabel="Matched species-by-recorder ten-minute sets")
ax.invert_yaxis()
ax.spines[["top","right","left"]].set_visible(False)
ax.tick_params(axis="y",length=0)
ax.set_title("Where did prior heterospecific frequency overlap vary?",loc="left",fontweight="bold")
ax.text(0,-.31,"Teal = both buzz outcomes and varying exposure. Grey = both buzz outcomes only.",
        transform=ax.transAxes,fontsize=9,color="#40535b")
fig.subplots_adjust(left=.31,bottom=.28,right=.99,top=.86)
fig.savefig(OUT/"exposure_support.png",dpi=170,facecolor="white")
plt.close(fig)
