"""Sensitivity summaries. Comparisons share bat species, panels and forest sets."""
import pandas as pd
import numpy as np
from features import OUT,KEY,PRE,save,prepare,table
from models import CTRL,augment,slope

def stats(v):
    n=v.outcome.value_counts()
    return dict(rows=len(v),pairs=v.groupby(KEY).ngroups,forests=v.target.nunique(),
                reverse=n.get("reverse",0),retained=n.get("retain",0),ties=n.get("tie",0),
                raw=v.score.mean(),weighted=np.average(v.score,weights=v.weight),
                forest_balanced=v.groupby("target").score.mean().mean(),
                pair_balanced=v.groupby(KEY).score.mean().mean(),age=v.age.mean(),
                min_age=v.age.min(),max_age=v.age.max())

def summary():
    z=augment(table(prepare()))
    assert len(z)==162 and z.groupby(KEY).ngroups==100 and len(set(z.a)|set(z.b))==30
    assert z.same_guild.notna().all()
    assert z[z.outcome=="reverse"].groupby(KEY).ngroups==67
    assert sum({"reverse","retain"}<=set(g.outcome) for _,g in z.groupby(KEY))==8
    lo=z.groupby("different").age.min().max()
    hi=z.groupby("different").age.max().min()
    quality=(z.donor_n>=10)&(z.target_n>=10)
    clean=z.flag==0
    sets={"all":z,"one_history":z[z.n_donors==1],"more_history":z[z.n_donors>1],
          "no_lituratus":z[~z[KEY].eq("artibeus_lituratus").any(axis=1)],
          "no_flags":z[clean],"ten_or_more":z[quality],"ten_clean":z[quality&clean],
          "age_overlap":z[z.age.between(lo,hi)],"gedi":z.dropna(subset=["profile"])}
    sets.update({"forest_"+k:g for k,g in z.groupby("target")})
    rows=[]
    for name,v in sets.items():
        rows.append(dict(sample=name,groups="all",**stats(v)))
        for k,g in v.groupby("different"):
            rows.append(dict(sample=name,groups="different" if k else "same",**stats(g)))
    save(rows,"strata")
    rows=[]
    for name in ["all","one_history","more_history","no_lituratus","no_flags","ten_or_more","age_overlap","gedi"]:
        v=sets[name]
        rows.append(dict(sample=name,n=len(v),raw=slope(v,[],"different"),
                adjusted=slope(v,CTRL,"different"),adjusted_age=slope(v,CTRL+["age"],"different")))
    save(rows,"guild_adjustment")
    # Within exactly the same ordered target and donor combination.
    rows=[]
    for (f,d),v in z.groupby(["target","donors"]):
        if v.different.nunique()!=2:
            continue
        q=v.groupby("different").score.agg(["size","mean"])
        rows.append(dict(target=f,donors=d,n_same=q.loc[0,"size"],n_different=q.loc[1,"size"],
                         same=q.loc[0,"mean"],different=q.loc[1,"mean"],delta=q.loc[1,"mean"]-q.loc[0,"mean"]))
    save(rows,"matched_forests")
    v=pd.DataFrame(rows)
    print("Matched settings",len(v),v.n_same.sum()+v.n_different.sum(),(v.delta>1e-8).sum(),v.delta.mean())
    # Outside the requested subset, history reversal is scored against history, not for the wing.
    u=pd.read_csv(PRE/"results/forecasts.csv")
    guild=pd.read_csv(OUT.parent/"inputs/guild.csv").drop_duplicates("sp").set_index("sp").detail
    assert u[KEY].apply(lambda t:t.map(guild)).notna().all().all()
    u["different"]=u.a.map(guild)!=u.b.map(guild)
    u["weight"]=1/(1+u.n_donors)
    rows=[]
    for (k,m),v in u[u.directions!="history_tied"].groupby(["directions","different"]):
        rows.append(dict(wing_vs_history=k,different=m,rows=len(v),pairs=v.groupby(KEY).ngroups,
                    reversal_score=np.average(100-v.score_history,weights=v.weight)))
    save(rows,"selection")
    t=pd.read_csv(OUT/"precision.csv")
    assert np.allclose(z.score,50*(1+t.wing_oriented_vote))
    assert t[KEY+["target"]].equals(z[KEY+["target"]])
    out=[]
    for name in ["all","no_flags","ten_or_more","ten_clean"]:
        v=t.iloc[sets[name].index]
        r=v[v.outcome=="reverse"]
        a=r.p_joint_reverse
        out.append(dict(sample=name,n=len(v),reversals=len(r),median=a.median(),p80=(a>=.8).sum(),
                        p90=(a>=.9).sum(),p95=(a>=.95).sum(),**r.contributions.value_counts().to_dict()))
    save(out,"confidence")
    print("Within-pair subset",len(z.groupby(KEY).filter(lambda g:{"retain","reverse"}<=set(g.outcome))))

if __name__=="__main__":
    summary()
