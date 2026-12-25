"""Observed directional alignment and forest-matched geographic transfer."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from separation import HERE


def main():
    obs = pd.read_csv(HERE/"observed_tests.csv")
    region = pd.read_csv(HERE/"regional_forests.csv")
    fig,(ax,bx) = plt.subplots(1,2,figsize=(10.7,4.5),layout="constrained",gridspec_kw={"width_ratios":[1,1.4]})
    labels = [(5,"all","All pairs, 5+ captures"),(10,"all","All pairs, 10+ captures"),
              (5,"same_strategy","Same foraging strategy"),(5,"same_genus","Same genus"),
              (5,"equal_effort","Equal net effort"),(5,"additional_five","Five-forest subset")]
    ax.axvline(0,color="#7a8189",lw=.8)
    for i,(cut,scope,label) in enumerate(labels):
        x = 100*obs.loc[(obs.cutoff==cut)&(obs.scope==scope),"aligned_excess"].item()
        ax.hlines(i,0,x,color="#a2b4b8")
        ax.scatter(x,i,color="#086f74",s=34,zorder=3)
        ax.text(x+.16,i,f"{x:.1f}",va="center",fontsize=9)
    ax.set(yticks=range(len(labels)),yticklabels=[v[2] for v in labels],xlim=(-.2,7.3),ylim=(len(labels)-.45,-.65),
           xlabel="Mean change aligned with prediction\nabove the conditional null (percentage points)")
    ax.set_title("A   Observed separation",loc="left",weight="bold")
    d = region[region.target=="other_eight"].pivot(index="forest",columns="training",values="gain").sort_index()*100
    y = np.arange(len(d))
    bx.axvline(0,color="#7a8189",lw=.8)
    bx.hlines(y,d.regional_reference,d.other_three,color="#b9c0c6",lw=1.6)
    bx.scatter(d.regional_reference,y,label="3 Atlantic forests",marker="s",s=29,color="#a4482e",zorder=3)
    bx.scatter(d.other_three,y,label="3 from test region",s=34,color="#086f74",zorder=3)
    bx.set(yticks=y,yticklabels=d.index.str.replace("_"," "),ylim=(len(d)-.45,-1.5),
           xlabel="Improvement from adding call × vegetation\n(100 × reduction in CRPS)")
    bx.legend(loc="upper left",ncols=2,fontsize=8,frameon=False,handlelength=1.25,columnspacing=1.2)
    bx.set_title("B   Same eight test forests",loc="left",weight="bold")
    for axis in (ax,bx):
        axis.spines[["right","left","top"]].set_visible(False)
        axis.tick_params(axis="y",length=0)
        axis.grid(axis="x",alpha=.13)
    fig.savefig(HERE/"directional_separation.png",dpi=175,facecolor="white")
    plt.close(fig)


if __name__=="__main__":
    main()
