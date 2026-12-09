"""Compare observed assignments, geographic overlap, and geographic rank reversals."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent


def main():
    tab=pd.read_csv(HERE/"horizontal_vs_layer_scores.csv")
    cut=tab[(tab.cut==5)&(tab.forest=="Paracou")&(tab.a=="phyllostomus_elongatus")
            &tab.roster.isin(["flat","observed","joint_HME3"])].set_index("model")
    order=["common_layer","BM_mass","wing_voice","other_forest_same_pair"]
    labels=["Horizontal only","Phylogeny + mass","+ wing and call","Same pair in other forests"]
    fig,axes=plt.subplots(1,3,figsize=(12.9,4.1),layout="constrained")
    ax=axes[0];y=np.arange(4)
    ax.barh(y,cut.loc[order,"expected_upper_b"],color=["#b9c3c8","#829ba5","#087e80","#37734f"])
    ax.axvline(cut.observed_upper_b.iloc[0],color="#993c36",linestyle="--")
    ax.set(yticks=y,yticklabels=labels,xlim=(0,25),xlabel="Expected number of P. hastatus\namong 23 upper captures")
    ax.invert_yaxis()
    for i,v in enumerate(cut.loc[order,"expected_upper_b"]): ax.text(v+.3,i,f"{v:.1f}",va="center",fontsize=9)
    ax.text(21.8,1.8,"Observed 22",rotation=90,ha="right",va="center",color="#993c36",fontsize=8)
    ax.set_title("A  Same forest, same captures",loc="left",fontweight="bold",fontsize=11)
    sc=pd.read_csv(HERE/"layer_overlap.csv")
    ax=axes[1]
    pairs=sc[sc.model.eq("observed_donors") & sc.cells.gt(0)].sort_values("a").reset_index(drop=True)
    for i,d in pairs.iterrows():
        ax.plot([d.two_layer_D,d.horizontal_D],[i,i],color="#7f8d92",lw=2)
        ax.scatter(d.horizontal_D,i,facecolor="white",edgecolor="#343f42",s=72,label="Horizontal" if i==0 else None,zorder=3)
        ax.scatter(d.two_layer_D,i+.035,marker="D",s=48,color="#087e80",label="Two layers" if i==0 else None,zorder=4)
        ax.text(d.two_layer_D,i+.21,f"{d.two_layer_D:.3f}",ha="center",fontsize=9)
    ax.set(yticks=range(len(pairs)),yticklabels=[f"{r.a.split('_')[0].title()}\n({r.cells} cells)" for r in pairs.itertuples()],
           xlim=(.29,1.06),ylim=(len(pairs)-.12,-.5),xlabel="Overlap on each pair's shared forest cells")
    ax.legend(frameon=False,loc="lower left",fontsize=8)
    ax.set_title("B  Observed layer allocations",loc="left",fontweight="bold",fontsize=11)
    ax=axes[2]; p=pd.read_csv(HERE/"genetics/pteronotus_layers.csv")
    for j,(f,condition,label) in enumerate([("BDFFP","primary","Brazil, primary forest"),("Nouragues","published_counts","French Guiana, all passes"),("Nouragues","matched_files_and_paired_hours","Same site, matched hours")]):
        r=p[(p.forest==f)&(p["sample"]==condition)].iloc[0]
        ax.plot([0,1],[r.alitonus_upper*100,r.rubiginosus_upper*100],marker="o",
                color=["#97503d","#087e80","#56969e"][j],ls="--" if j==2 else "-",label=label)
    ax.set(xticks=[0,1],xticklabels=["P. alitonus","P. rubiginosus*"],xlim=(-.15,1.15),ylim=(-3,85),ylabel="Passes in upper stratum (%)")
    ax.legend(frameon=False,fontsize=8,loc="upper left")
    ax.set_title("C  A rank that changes by forest",loc="left",fontweight="bold",fontsize=11)
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.tick_params(labelsize=9)
    fig.savefig(HERE/"sister_vertical_results.png",dpi=190)
    plt.close(fig)


if __name__=="__main__":
    main()
