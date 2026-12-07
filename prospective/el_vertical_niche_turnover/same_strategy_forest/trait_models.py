"""Paired, target-forest and both-species holdout on within-strategy differences."""
import numpy as np
import pandas as pd
from inputs import HERE, PAIR, PAPER, database, write
from forest_pairs import SITE, comparisons, history, recurrent, score

MODELS={"BM_mass":[0],"add_wing":[0,1],"add_voice":[0,2],"add_both":[0,1,2]}


def trait_table(sp,source):
    if source=="reported":
        t=pd.read_csv(PAIR/"pair_rank/vegetation/reported_traits.csv").merge(pd.read_csv(PAPER/"mass_audit.csv"),on="species",validate="one_to_one")
        t=t.rename(columns={"aspect.ratio":"wing","peak.f":"voice","analysis_mass_g":"mass"})
    else:
        t=sp.rename(columns={"aspect_ratio":"wing","peak_frequency":"voice","body_mass":"mass"})
    t=t.set_index("species")[["mass","wing","voice"]].dropna()
    return t[(t>0).all(axis=1)]


def fit(data,sp,source,setting,penalties):
    arch=np.load(PAIR/"node_ages.npz")
    tips=list(arch["names"])
    K=np.mean([1-a/a.max() for a in arch["ages_ma"]],axis=0)
    t=trait_table(sp,source)
    ok=set(t.index)&set(tips)
    trainable=data[data.a.isin(ok)&data.b.isin(ok)].copy()
    evals=recurrent(trainable)
    rows=[]
    missing=[]
    for (method,forest),g in evals.groupby(["method","forest"]):
        other=trainable[(trainable.method==method)&(trainable.forest!=forest)]
        for r in g.itertuples():
            train=other[~other.a.isin([r.a,r.b])&~other.b.isin([r.a,r.b])]
            active=sorted(set(train.a)|set(train.b))
            if len(active)<2:
                missing.append((setting,method,forest,r.a,r.b,"insufficient training species"))
                continue
            scales=np.log(t.loc[active]).std(ddof=0).to_numpy()
            if min(scales)<=1e-12:
                missing.append((setting,method,forest,r.a,r.b,"constant training trait"))
                continue
            assert not ({r.a,r.b}&set(active)) and forest not in set(train.forest)
            i,j=tips.index(r.a),tips.index(r.b)
            tt=np.log(t)
            feat=(tt.loc[train.b].values-tt.loc[train.a].values)/scales
            focal=(tt.loc[r.b].values-tt.loc[r.a].values)/scales
            weight=1/train.groupby("forest").a.transform("size").to_numpy()
            # Use the exact active-species covariance. kriging gives the expected
            # held-species difference directly; no held outcomes enter.
            idx=[tips.index(x) for x in active]
            B=np.linalg.cholesky(K[np.ix_(idx,idx)])
            basis={name:row for name,row in zip(active,B)}
            phi=np.vstack([basis[n] for n in train.b])-np.vstack([basis[n] for n in train.a])
            xphy=np.linalg.solve(B,K[j,idx]-K[i,idx])
            ratio=max(t.loc[r.a,"mass"],t.loc[r.b,"mass"])/min(t.loc[r.a,"mass"],t.loc[r.b,"mass"])
            for model,cols in MODELS.items():
                X=np.column_stack((feat[:,cols],phi))
                x=np.r_[focal[cols],xphy]
                cross=X.T@(weight[:,None]*X)
                rhs=X.T@(weight*train.delta.to_numpy())
                for penalty in penalties:
                    pred=x@np.linalg.solve(cross+np.eye(len(x))*penalty,rhs)
                    rows.append((setting,method,r.a,r.b,forest,model,penalty,ratio,r.delta,float(np.clip(pred,-100,100)),
                                 len(active),train.forest.nunique(),len(train)))
    return (pd.DataFrame(rows,columns=["setting",*SITE,"model","penalty","mass_ratio","delta","pred","train_species","train_forests","train_rows"]),
            pd.DataFrame(missing,columns=["setting","method","forest","a","b","reason"]))


def main():
    field,sp=database()
    allfits=[]
    misses=[]
    out=[]
    folds=[]
    omitted=[]
    for label,source,opts,penalties in [("primary","db",{},[.3,1,3]),("source_matched","reported",{},[1]),
                                          ("campaign_audit","db",{"clean":True},[1]),("min10","db",{"cut":10},[1])]:
        data,_=comparisons(field,**opts)
        fits,mis=fit(data,sp,source,label,penalties)
        misses.append(mis)
        allfits.append(fits)
        hist=history(data)[SITE+["pred","gap_pred"]].rename(columns={"pred":"history"})
        scores=fits.merge(hist,on=SITE,validate="many_to_one")
        for (m,model,penalty),g in scores.groupby(["method","model","penalty"]):
            for ss,h in [("all",g),("mass_ratio_125",g[g.mass_ratio<=1.25])]:
                if h.empty: continue
                out.append(dict(setting=label,subset=ss,method=m,model=model,penalty=penalty,**score(h.drop(columns="gap_pred"))))
                if model=="BM_mass":
                    out.append(dict(setting=label,subset=ss,method=m,model="other_forests",penalty=penalty,**score(h.assign(pred=h.history))))
            if label=="primary" and penalty==1:
                for forest,h in g.groupby("forest"):
                    folds.append(dict(method=m,forest=forest,model=model,**score(h.drop(columns="gap_pred"))))
                genera=sorted({s.split("_")[0] for s in set(g.a)|set(g.b)})
                for kind,items in [("forest",sorted(g.forest.unique())),("genus",genera)]:
                    for key in items:
                        h=g[g.forest!=key] if kind=="forest" else g[~g.a.str.startswith(key+"_")&~g.b.str.startswith(key+"_")]
                        if len(h):
                            omitted.append(dict(method=m,model=model,kind=kind,omitted=key,**score(h.drop(columns="gap_pred"))))
    write(pd.concat(allfits,ignore_index=True),"trait_predictions")
    write(pd.concat(misses,ignore_index=True),"unscorable_folds")
    write(pd.DataFrame(out),"trait_summary")
    write(pd.DataFrame(folds),"trait_by_forest")
    write(pd.DataFrame(omitted),"trait_omissions")


if __name__=="__main__":
    main()
