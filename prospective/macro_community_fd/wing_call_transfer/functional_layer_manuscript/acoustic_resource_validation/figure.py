"""Draw the acoustic error decomposition and the independent food prediction checks."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                     "font.family":"DejaVu Sans"})
blue="#176881"; orange="#ad4c24"; grey="#515c66"
f,axes=plt.subplots(1,3,figsize=(12.6,4),layout="constrained")
s=pd.read_csv(HERE/"component_scores.csv").query("domain=='original' and split=='forest' and source=='core'")
a,b,c=axes
for m,offset,color,label in [("mean_bias_sq",-.14,blue,"Forest mean"),("centered_mse",.14,orange,"Species contrasts")]:
    z=s.pivot(index=["forest","cutoff"],columns="model",values=m)
    gains=(z.wing-z["all"]).groupby("cutoff").mean()
    a.bar(np.arange(len(gains))+offset,gains,width=.26,color=color,label=label)
a.axhline(0,color=grey,lw=.8)
a.set(xticks=[0,1],xticklabels=["5 records\n5 forests","10 records\n4 forests"],ylabel="Reduction in squared allocation error")
a.set_title("A   What do calls improve?",loc="left",fontweight="bold")
a.legend(loc="upper center",bbox_to_anchor=(.5,-.19),ncol=2,frameon=False,fontsize=8)
r=pd.read_csv(HERE/"resource_scores.csv").query("cutoff==5")
names=["frozen","forest_prey","plot_prey"]
for beta,marker,col,label in [(.5,"o",blue,"Half response"),(1,"D",orange,"Full response")]:
    z=r[r.beta==beta].set_index("scenario").loc[names]
    b.plot(range(3),100*z.gap_mae,marker=marker,color=col,label=label)
b.set(xticks=range(3),xticklabels=["Traits","Forest\nprey","Plot\nprey"],ylabel="Species-pair error (percentage points)")
b.set_title("B   Italian forest, 16 plots",loc="left",fontweight="bold")
b.legend(loc="upper center",bbox_to_anchor=(.5,-.19),ncol=2,frameon=False,fontsize=8)
p=pd.read_csv(HERE/"pair_count_sensitivity.csv").query("cutoff==5 and beta==.5")
for obs,marker,col,label in [("obs_gap","o",blue,"0.5 per layer"),("raw_gap","D",orange,"Raw share")]:
    g=p[p.observation==obs].pivot(index="min_each",columns="scenario",values="gap_mae")
    c.plot(np.arange(len(g)),100*(g.frozen-g.plot_prey),marker=marker,color=col,label=label)
c.axhline(0,color=grey,lw=.8)
c.set(xticks=range(3),xticklabels=["1 pass\n16 plots","5 passes\n9 plots","10 passes\n5 plots"],
      ylabel="Reduction in pair error (percentage points)")
c.set_title("C   Dependence on local counts",loc="left",fontweight="bold")
c.legend(loc="upper center",bbox_to_anchor=(.5,-.19),ncol=2,frameon=False,fontsize=8)
for ax in axes:ax.grid(axis="y",alpha=.17)
f.savefig(HERE/"acoustic_food_validation.png",dpi=200,facecolor="white")

# Likelihood profiles and repeated forest observations answer different questions.
fig,(left,right)=plt.subplots(1,2,figsize=(11.0,4.2),layout="constrained",
                              gridspec_kw={"width_ratios":[1.3,1]})
curves=pd.read_csv(HERE/"expanded_half_life.csv")
for method,col,label in [("capture",orange,"Capture · 51 species"),("acoustic",blue,"Acoustic · 44 species")]:
    v=curves[curves.method==method].sort_values("half_life_ma")
    left.plot(np.arange(len(v)),v.relative_deviance,marker="o",ms=4,color=col,label=label)
labels=["Indep.",".25",".5","1","2","4","8","16","32","64","128","BM"]
left.set(xticks=np.arange(len(labels)),xticklabels=labels,xlabel="OU half-life (million years) and limiting models",
         ylabel="Twice log-likelihood loss from best fit")
left.tick_params(axis="x",labelsize=8)
left.set_title("A   Phylogenetic structure in layer use",loc="left",fontweight="bold")
left.legend(frameon=False)
pairs=pd.read_csv(HERE/"expanded_sister_coverage.csv").query("minimum_records>=5 and both_have_markers")
for j,(forest,sp,label) in enumerate([("BDFFP","phyllostomus_elongatus","BDFFP"),("Amana","phyllostomus_elongatus","Amanã"),
        ("Catuaba","phyllostomus_elongatus","Catuaba"),("Amana","diclidurus_albus","Amanã (Diclidurus)"),
        ("Amana","chrotopterus_auritus","Amanã (Chrotopterus / Vampyrum)")]):
    pt=pairs[(pairs.forest==forest)&(pairs.a==sp)].iloc[0]
    right.plot(100*pt.signed_gap_b_minus_a,j,"o",color=blue if j<3 else grey,ms=7)
    right.text(-2,j,label,ha="right",va="center",fontsize=8)
    if forest=="Catuaba":
        adjusted=lambda hi,lo:(hi+.5)/(hi+.5+.625*(lo+.5))
        other=100*(adjusted(pt.high_b,pt.low_b)-adjusted(pt.high_a,pt.low_a))
        right.plot(other,j,"o",mfc="white",mec=blue,ms=7)
right.axhline(2.5,color=".83",lw=.8)
right.axvline(0,color=".6",lw=.8)
right.set(xlim=(-3,100),ylim=(4.65,-.65),yticks=[],xlabel="Upper-share difference (percentage points)")
right.set_title("B   Sister pairs in the same forest",loc="left",fontweight="bold")
for ax in [left,right]:ax.grid(axis="y" if ax is left else "x",alpha=.17)
fig.savefig(HERE/"evolution_context.png",dpi=195,facecolor="white",bbox_inches="tight")
