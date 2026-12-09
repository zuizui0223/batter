"""Render the two actual capture contrasts and the conditional map for a projected forest."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from netCDF4 import Dataset
from matplotlib.ticker import PercentFormatter

HERE=Path(__file__).resolve().parent


def main():
    fig=plt.figure(figsize=(11,6.1),layout="constrained")
    grid=fig.add_gridspec(2,3,width_ratios=[1.55,1,1])
    for row,(file,forests,names,title) in enumerate([
        ("capture_inventory.csv",["Paracou","RioDoce"],["chiroderma_villosum","sturnira_lilium"],"A   Repeated rank, opposite to wing prediction"),
        ("southern_inventory.csv",["Paranapiacaba","PedrasGrandes"],["artibeus_lituratus","sturnira_lilium"],"B   Same pair, opposite ranks across forests")]):
        ax=fig.add_subplot(grid[row,0])
        df=pd.read_csv(HERE/file)
        for j,sp in enumerate(names):
            s=df[df.species==sp].set_index("forest").loc[forests]
            n=s.low+s.high
            cap=n.clip(upper=30)
            q=1/(1+s.effort_ratio*(cap*s.low/n+.5)/(cap*s.high/n+.5))
            ax.plot([0,1],q,marker="o",lw=2.2,color=["#294f63","#ad522e"][j],
                    label=f"{sp[0].upper()}. {sp.split('_')[1]}  ·  AR {s.AR.iloc[0]:.2f}")
        ax.set(xlim=(-.18,1.18),ylim=(-.04,1.05),xticks=[0,1],xticklabels=[f.replace("RioDoce","Rio Doce").replace("PedrasGrandes","Pedras Grandes") for f in forests])
        ax.yaxis.set_major_formatter(PercentFormatter(1))
        ax.set_ylabel("Upper capture fraction")
        ax.set_title(title,loc="left",fontsize=10)
        ax.legend(loc="lower center",bbox_to_anchor=(.5,-.36),ncol=1,frameon=False,fontsize=8)
        ax.spines[["top","right"]].set_visible(False)
    with Dataset(HERE/"plant_forest_layers.nc") as ds:
        k=list(ds["site"][:]).index("Catuaba")
        sp=list(ds["species"][:])
        for row,name in enumerate(["chiroderma_villosum","sturnira_lilium"]):
            for col,layer in enumerate(["Lower","Upper"]):
                ax=fig.add_subplot(grid[row,col+1])
                data=ds["relative_suitability"][2,col,sp.index(name),k]
                ax.set_facecolor("#e4e4e4")
                im=ax.imshow(data,vmin=0,vmax=1,origin="lower",extent=[-2.5,2.5,-2.5,2.5],cmap="viridis")
                ax.set_title(f"{name.split('_')[0][0].upper()}. {name.split('_')[1]} · {layer}",fontsize=10)
                ax.set_xticks([-2,0,2]);ax.set_yticks([-2,0,2])
                if row: ax.set_xlabel("East (km)")
                if not col: ax.set_ylabel("North (km)")
        fig.colorbar(im,ax=fig.axes[2:],shrink=.65,label="Relative layer suitability")
    fig.suptitle("Field rankings and a two-layer projection for Catuaba",fontsize=15,fontweight="bold")
    fig.savefig(HERE/"field_and_layers.png",dpi=170,bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
