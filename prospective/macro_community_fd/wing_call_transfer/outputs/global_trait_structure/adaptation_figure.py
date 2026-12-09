"""Plot observed and null held-out improvements in the same units."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
scores=pd.read_csv(out/"forest_guild_scores_family.csv").query("penalty==1 and selection=='all'")
fig,axes=plt.subplots(1,2,figsize=(9.2,3.8),sharex=True,sharey=True)
draws={tag:pd.read_csv(out/f"predictive_null_draws_{tag}.csv").gain for tag in ["original","common_external"]}
bins=np.arange(np.floor(min(v.min() for v in draws.values())/.04)*.04,.67,.04)
for axis,tag,title in zip(axes,["original","common_external"],["Project guild labels · 62 species","External guild labels · 32 species"]):
    null=draws[tag]
    axes_scores=scores[scores.roster.eq(tag)].set_index("model")
    axis.hist(null,bins=bins,color="#bccbd5",edgecolor="white",label="Wing gain under phylogenetic null")
    for model,color,style in [("wing","#166534","-"),("forest","#9a3412","--")]:
        v=axes_scores.loc[model,"gain_nats"]
        axis.axvline(v,color=color,lw=2,ls=style,label=f"{model.capitalize()} gain ({v:+.3f})")
    axis.axvline(0,color="#475569",lw=.7)
    axis.set_title(title,fontsize=11)
    axis.legend(loc="upper left",fontsize=7,frameon=True,facecolor="white",edgecolor="none")
    axis.spines[["right","top"]].set_visible(False)
axes[0].set_ylabel("Null draws")
fig.supxlabel("Improvement over the baseline in held-out log loss (nats)",fontsize=10)
fig.suptitle("Foraging guild prediction in held-out regions and families",fontsize=13)
fig.tight_layout()
fig.savefig(out/"adaptation_transfer.png",dpi=220,bbox_inches="tight")
