"""Observed forest contrasts and the resource-composition test derived from this comparison."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from matched_forests import FOCAL, HERE, panel, tables


def main():
    s,_ = tables()
    local = s.query("forest == 'SaltoMorato'")
    data = pd.concat([panel(50,5),local[local.n>=5]],ignore_index=True)
    fig,(ax,bx) = plt.subplots(1,2,figsize=(10.8,4.45),gridspec_kw={"width_ratios":[1.08,1]})
    forests = ["BDFFP","Guacharacal","Paracou","Paranapiacaba","PedrasGrandes","RioDoce","SaltoMorato"]
    labels = ["BDFFP","Guacharacal","Paracou","Paranapiacaba","Pedras Grandes*","Rio Doce","Salto Morato"]
    rng = np.random.default_rng(1041207)
    for i,f in enumerate(forests):
        t = data[data.forest.eq(f)].set_index("species").loc[FOCAL]
        hi,lo,e = [t[k].to_numpy()[:,None] for k in ["high","low","effort_ratio"]]
        p = rng.beta(hi+.5,lo+.5,size=(2,50000))
        h = p/(p+e*(1-p))
        gap=100*(h[0]-h[1])
        low,med,high = np.quantile(gap,[.025,.5,.975])
        color = "#1e7081" if f=="SaltoMorato" else "#404955"
        ax.errorbar(med,i,xerr=[[med-low],[high-med]],fmt="o",color=color,capsize=3)
    ax.axvline(0,color="0.65",lw=1)
    ax.invert_yaxis()
    ax.set(yticks=range(len(labels)),yticklabels=labels,xlabel="Upper-net fraction difference (percentage points)",
           title="A   Focal pair across forests",xlim=(-100,100))
    ax.text(0,-.24,"Positive: A. lituratus above S. lilium\n*Lower and upper nets sampled in different years.",
            transform=ax.transAxes,fontsize=9,va="top")

    diet = pd.read_csv(HERE/"salto_diet_genus.csv").set_index("species")
    supply = pd.read_csv(HERE/"amana_genus_supply.csv").query("habitat=='tf' and transect=='matrix'").set_index("genus")
    x = np.linspace(0,32,320)
    for pair,label,color in [(FOCAL,"A. lituratus v. S. lilium","#1e7081"),
                             (["carollia_perspicillata","sturnira_tildae"],"C. perspicillata v. S. tildae","#ad5823")]:
        t=diet.loc[pair]
        upper=t.cecropia*supply.at["cecropia","mean_fruiting_plants"]+t.ficus*supply.at["ficus","mean_fruiting_plants"]
        lower=t.vismia.to_numpy()[:,None]*x+t.piper.to_numpy()[:,None]
        predicted=np.log(upper.to_numpy()[:,None]/lower)
        bx.plot(x,predicted[0]-predicted[1],label=label,color=color,lw=2)
    bound=pd.read_csv(HERE/"resource_rank_bounds.csv").query("a=='carollia_perspicillata' and b=='sturnira_tildae'").iloc[0]
    bx.axhline(0,color="0.6",lw=1)
    bx.scatter(bound.vismia_per_piper_boundary_at_TF_upper,0,s=24,color="#ad5823",zorder=3)
    bx.annotate("14.9",(bound.vismia_per_piper_boundary_at_TF_upper,0),xytext=(8,-16),textcoords="offset points",fontsize=9)
    bx.set(title="B   Predicted rank under fixed diets",xlabel="Lower-layer fruiting Vismia per Piper",
           ylabel="Between-species log resource-ratio difference",xlim=(0,32))
    bx.text(0,-.24,"Upper Cecropia : Ficus held at the Amanã interior mix.\nMeasured interior Vismia : Piper = 0 : 3.25.",
            transform=bx.transAxes,fontsize=9,va="top")
    bx.legend(frameon=False,fontsize=9,loc="center right")
    for axes in [ax,bx]:
        axes.spines[["top","right"]].set_visible(False)
        axes.title.set_fontsize(12)
    fig.subplots_adjust(left=.145,right=.99,bottom=.29,top=.89,wspace=.39)
    fig.savefig(HERE/"reversals_and_resources.png",dpi=170)
    plt.close(fig)


if __name__=="__main__":
    main()
