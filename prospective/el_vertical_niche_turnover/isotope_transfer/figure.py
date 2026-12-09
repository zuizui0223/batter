"""Render the two pre-specified comparisons; run after analysis.py."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mtick
import pandas as pd

here = Path(__file__).resolve().parent
df = pd.read_csv(here/"summary.csv").query("test=='primary'").set_index("forest")
sites = ["La_Selva", "Tiputini"]
fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.15), sharey=True)
layers = [
    ("All eligible pairs", [("agreement", "Other forests", "#195d62", "o")]),
    ("Pairs with known body mass", [("donor_on_mass", "Other forests", "#195d62", "o"),
                                    ("mass", "Body mass", "#b3562a", "D")]),
]
for ax, (title, series) in zip(axes, layers):
    ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=12)
    for j, (col, label, color, marker) in enumerate(series):
        for i, site in enumerate(sites):
            y = 1-i + (.105*(1-2*j) if len(series)>1 else 0)
            x = df.loc[site,col]
            ax.plot(x,y,marker=marker,color=color,ls="none",ms=7, label=label if i==0 else None)
            ax.annotate(f"{100*x:.1f}%",(x,y),xytext=(8,0),textcoords="offset points",va="center",
                        fontsize=9,color=color)
    ax.axvline(.5,color="#7f8790",lw=1,ls="--")
    ax.set(xlim=(.4,1.02),ylim=(-.4,1.4),xticks=[.4,.5,.6,.7,.8,.9,1],
           yticks=[1,0],yticklabels=["La Selva","Tiputini"],xlabel="Pair-order agreement")
    ax.xaxis.set_major_formatter(mtick.PercentFormatter(1,0))
    ax.spines[["top","right","left"]].set_visible(False)
    ax.tick_params(axis="y",length=0,pad=6)
    ax.tick_params(axis="x",labelsize=8)
    ax.legend(loc="upper left",bbox_to_anchor=(0,-.33),frameon=False,ncol=2,fontsize=9,handlelength=1)
fig.subplots_adjust(left=.11,right=.99,bottom=.32,top=.8,wspace=.18)
fig.savefig(here/"rank_transfer.png",dpi=200,bbox_inches="tight",facecolor="white")
