"""Observed upper-stratum contrast and fixed-roster validation in the two external forests."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
s = pd.read_csv(HERE/"sister_overlap.csv").query("a=='phyllostomus_elongatus'")
m = pd.read_csv(HERE/"matched_forests.csv").query("roster=='same_species_both_forests'")
plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False})
fig, (left,right) = plt.subplots(1,2,figsize=(10,4.1),layout="constrained")
for i,(site,setting,counts) in enumerate([("BDFFP","reported","0/9, 7/7"),("Amana","reported","0/91, 6/10"),
                                           ("Catuaba","methods_table","2/5, 5/6")]):
    r=s[s.forest.eq(site)&s.effort.eq(setting)].iloc[0]
    left.plot([r.q_a,r.q_b],[i,i],color="#829092",lw=2)
    left.scatter(r.q_a,i,color="#007584",s=55,label="P. elongatus" if i==0 else None,zorder=3)
    left.scatter(r.q_b,i,color="#ac4a28",s=55,label="P. hastatus" if i==0 else None,zorder=3)
    left.text(.99,i+.25,counts,ha="right",fontsize=8,color="#404348")
left.set(yticks=[0,1,2],yticklabels=["BDFFP","Amanã","Catuaba*"],ylim=(2.5,-.6),xlim=(0,1.02),
         xlabel="Effort-adjusted upper-stratum share",title="Where the two sisters were captured")
left.legend(frameon=False,ncol=2,loc="upper center",bbox_to_anchor=(.5,-.14))
for i,(site,setting) in enumerate([("Amana","reported"),("Catuaba","methods_table"),("Catuaba","results_text")]):
    r=m[m.forest.eq(site)&m.effort.eq(setting)].iloc[0]
    right.plot([r.expected_zero_mae,r.other_forest_mae],[i,i],c="#829092",lw=2)
    right.scatter(r.expected_zero_mae,i,c="#666970",marker="s",label="Zero gap" if i==0 else None,zorder=3)
    right.scatter(r.other_forest_mae,i,c="#673b8d",s=55,label="Other-forest data" if i==0 else None,zorder=3)
right.set(yticks=[0,1,2],yticklabels=["Amanã","Catuaba*","Catuaba†"],ylim=(2.5,-.6),xlim=(0,.45),
          xlabel="Mean absolute error in species-pair gap",title="Transfer for the same seven species")
right.legend(frameon=False,ncol=2,loc="upper center",bbox_to_anchor=(.5,-.14))
fig.savefig(HERE/"forest_transfer.png",dpi=180)
