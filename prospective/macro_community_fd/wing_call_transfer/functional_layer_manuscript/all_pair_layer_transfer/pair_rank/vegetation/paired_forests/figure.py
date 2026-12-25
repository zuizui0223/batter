"""Plot the two prespecified species pairs and the matched evaluation-support diagnostic."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from paired_change import CONTROL, OUT, training, write


def focal_rates():
    field,_ = training()
    field = field.set_index(["forest","condition","species"])
    d = pd.read_csv(OUT/"focal_dyads.csv")
    sites = pd.concat([d[[f"s{i}",f"c{i}","a","b"]].rename(columns={f"s{i}":"forest",f"c{i}":"condition"})
                       for i in [1,2]]).drop_duplicates()
    rows = []
    for r in sites.itertuples():
        a,b = [field.loc[(r.forest,r.condition,s)] for s in [r.a,r.b]]
        assert a.effort_ratio == b.effort_ratio
        qa,qb = [v.high/(v.high+v.low*v.effort_ratio) for v in [a,b]]
        rows.append((r.forest,r.condition,r.a,r.b,a.profile,a.effort_ratio,int(a.high),int(a.records),
                     int(b.high),int(b.records),qa,qb,100*(qa-qb)))
    frame = pd.DataFrame(rows,columns=("forest condition a b profile upper_lower_effort a_high a_records b_high "
                                       "b_records a_equal_effort b_equal_effort gap_pp").split())
    write(frame.sort_values(["profile","forest","condition","b"]),"focal_forest_counts.csv")
    return frame


def main():
    frame = focal_rates()
    sites = frame[["forest","profile"]].drop_duplicates().sort_values("profile").forest.tolist()
    fig,(ax,bx) = plt.subplots(1,2,figsize=(12,5.2),gridspec_kw={"width_ratios":[1.25,1]},layout="constrained")
    colors = ["#116c72","#bb591b"]
    for other,color,marker,delta,label in [("carollia_perspicillata",colors[0],"o",-.14,"C. perspicillata"),
                                          ("uroderma_bilobatum",colors[1],"D",.14,"U. bilobatum")]:
        sub = frame[frame.b==other]
        y = sub.forest.map({v:i for i,v in enumerate(sites)}).to_numpy()+delta
        y += sub.condition.map({"pooled":0,"logged":-.055,"unlogged":.055}).fillna(0).to_numpy()
        ax.scatter(sub.gap_pp,y,c=color,marker=marker,label=label,s=45,alpha=.85)
    ax.axvline(0,color="#49535a",linewidth=.8)
    ax.set_yticks(range(len(sites)),[s.replace("_"," ") for s in sites])
    ax.set_xlabel("Upper-layer capture difference (percentage points)\nA. lituratus minus the comparison species")
    ax.set_title("Observed in the same forest")
    ax.legend(loc="upper left",bbox_to_anchor=(0,1.01),frameon=False,fontsize=9)
    ax.grid(axis="y",alpha=.15)
    scores = pd.read_csv(OUT/"transfer_losses.csv").query("metric=='log_loss'")
    order = ["all_pairs_nine_train","external_pairs_nine_train","external_pairs_six_train"]
    for name,color,shift,label in [(CONTROL,colors[0],-.12,"vs. model without interaction"),
                                   ("BM",colors[1],.12,"vs. phylogeny only")]:
        v = scores[scores.baseline==name].set_index("stage").loc[order]
        bx.scatter(v.improvement,np.arange(3)+shift,color=color,s=60,label=label)
    bx.set_yticks(range(3),["All forest pairs\n9 training forests","Five-forest subset\n9 training forests",
                            "Same five-forest subset\n6 training forests"])
    bx.set_ylim(2.65,-.5)
    bx.axvline(0,color="#49535a",linewidth=.8)
    bx.set_xlabel("Reduction in conditional log loss (nats)\nPositive values favor the frequency interaction")
    bx.set_title("Prediction of within-pair change")
    bx.legend(loc="lower left",frameon=False,fontsize=9)
    for a in (ax,bx):
        a.spines[["top","right"]].set_visible(False)
    fig.savefig(OUT/"within_pair_change.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    main()
