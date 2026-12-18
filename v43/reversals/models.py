"""Explain reversal score and test out-of-forest predictions on the same cases."""
import numpy as np
import pandas as pd
from scipy.special import expit
from features import prepare,table,save,KEY,OUT

BASE=["history","wing"]
COUNTS=["donor_precision","target_precision"]
CTRL=BASE+COUNTS
EXTRA=["age","different","fruit_pair","genus","diet_distance","distance","effort","bc",
       "canopy","profile","center_change","mid_change","resource","extra_gap"]
NAMES={"history":"history","wing":"wing","counts":"counts","different":"guild",
       "fruit_pair":"fruit","extra_gap":"other_records","geo_effort":"geo_effort"}
PLANS={"history":([],["history"]),"wing":([],["wing"]),"both":([],BASE),
       "add_wing":(["history"],BASE),"add_history":(["wing"],BASE),
       "counts":(BASE,CTRL),"count_only":([],COUNTS),
       "geo_effort":(BASE,BASE+["distance","effort"])}
PLANS.update({NAMES.get(col,col):(BASE,BASE+[col]) for col in EXTRA})
PLANS.update({"age_guild":(BASE+["age"],BASE+["age","different"]),
              "age_diet":(BASE+["age"],BASE+["age","diet_distance"]),
              "age_profile":(BASE+["age"],BASE+["age","profile"]),
              "age_profile_guild":(BASE+["age","profile"],BASE+["age","profile","different"]),
              "age_guild_profile":(BASE+["age","different"],BASE+["age","different","profile"]),
              "full_vs_basic":(BASE,BASE+["age","different","profile"]),
              "guild_counts":(CTRL,CTRL+["different"]),
              "profile_adjusted":(CTRL+["distance","effort"],CTRL+["distance","effort","profile"]),
              "guild_profile":(BASE+["different"],BASE+["different","profile"]),
              "guild_other":(BASE+["different"],BASE+["different","extra_gap"])})

def augment(z):
    return z.assign(different=1-z.same_guild)

def slope(z,control,x):
    cols=control+[x]
    u=z.dropna(subset=cols)
    w=np.sqrt(u.weight.to_numpy())
    A=np.column_stack([np.ones(len(u)),u[cols].to_numpy()])*w[:,None]
    if np.linalg.matrix_rank(A)<len(cols)+1:
        return np.nan
    return np.linalg.lstsq(A,u.score.to_numpy()*w,rcond=None)[0][-1]


def regress(z):
    rows=[]
    for k in CTRL+EXTRA:
        cc=[a for a in CTRL if a!=k]
        for controls in [cc]+([cc+["distance","effort"]] if k in ["bc","profile","canopy","mid_change","center_change","different"] else []):
            u=z.dropna(subset=controls+[k])
            length=10. if k=="age" else 1.
            if k in ["bc","diet_distance","resource","mid_change"]:
                length=.1
            if k=="extra_gap":
                length=10.
            if k=="canopy":
                length=5.
            def assess(g):
                return slope(g,controls,k)*length
            forest=[assess(u[u.target!=f]) for f in sorted(set(u.target))]
            species=[assess(u[(u.a!=a)&(u.b!=a)]) for a in sorted(set(u.a)|set(u.b))]
            # Same scale for the unadjusted and adjusted estimates.
            rows.append(dict(variable=k,step=length,adjusted_for="|".join(controls),cases=len(u),
                pairs=u.groupby(KEY).ngroups,targets=u.target.nunique(),simple=slope(u,[],k)*length,
                adjusted=assess(u),forest_min=np.nanmin(forest),forest_max=np.nanmax(forest),
                species_min=np.nanmin(species),species_max=np.nanmax(species)))
    return pd.DataFrame(rows)


def fit(train,test,cols):
    # Fractional response represents shared panel means, with ties split 50:50.
    w=train.weight.to_numpy()
    y=train.score.to_numpy()/100
    if len(cols)==0:
        return np.full(len(test),np.average(y,weights=w))
    x=train[cols].to_numpy()
    mu=np.average(x,axis=0,weights=w)
    sd=np.sqrt(np.average((x-mu)**2,axis=0,weights=w))
    sd[sd<1e-10]=1
    a=np.column_stack([np.ones(len(x)),(x-mu)/sd])
    b=np.column_stack([np.ones(len(test)),(test[cols].to_numpy()-mu)/sd])
    R=np.diag([0.]+[1.]*len(cols))
    beta=np.zeros(a.shape[1])
    assert 0<np.average(y,weights=w)<1
    for _ in range(50):
        p=expit(a@beta)
        grad=a.T@(w*(p-y))+R@beta
        if np.max(abs(grad))<1e-9:
            return expit(b@beta)
        H=a.T@((w*p*(1-p))[:,None]*a)+R
        beta-=np.linalg.solve(H,grad)
    raise ArithmeticError("Fit failed")


def model_scores(test,pred,ref,label,block):
    p,r=pred,ref
    y=test.score.to_numpy()/100
    loss=lambda q:q**2-2*q*y+y
    acc=lambda q:50+50*(2*y-1)*np.sign(q-.5)
    result=test[KEY+["target","score","weight"]].copy()
    result["block"]=block
    result["model"]=label
    result["baseline_p"]=r
    result["p"]=p
    result["baseline_loss"]=loss(r)
    result["loss"]=loss(p)
    result["gain"]=loss(r)-loss(p)
    result["acc"]=acc(p)
    result["acc_gain"]=acc(p)-acc(r)
    return result


def cross(pool,z):
    # Exclude the test forest BEFORE identifying disagreements and computing donors.
    pieces=[]
    for f,test in z.groupby("target"):
        train=augment(table(pool,[f]))
        assert f not in set(train.target) and not any(f in s.split("|") for s in train.donors)
        for label,(base,cols) in PLANS.items():
            t=test.dropna(subset=cols)
            if not len(t):
                continue
            u=train.dropna(subset=cols)
            assert len(u)>2
            a=model_scores(t,fit(u,t,cols),fit(u,t,base),label,"forest")
            a["n_train"]=len(u)
            pieces.append(a)
        # Demand disjoint focal species in the calibration set, keeping other-forest test history.
        for label in ["guild","both","counts","other_records","fruit","profile","age","age_guild","age_profile","full_vs_basic","diet_distance"]:
            base,cols=PLANS[label]
            u=train.dropna(subset=cols)
            for j,r in test.dropna(subset=cols).iterrows():
                t=test.loc[[j]]
                g=u[~u.a.isin([r.a,r.b])&~u.b.isin([r.a,r.b])]
                if len(g)<3 or not (0<g.score.mean()<100):
                    continue
                a=model_scores(t,fit(g,t,cols),fit(g,t,base),label,"forest_species")
                a["n_train"]=len(g)
                pieces.append(a)
    result=pd.concat(pieces,ignore_index=True)
    assert not result.duplicated(["model","block","a","b","target"]).any()
    return result


def scores(z):
    fields=["baseline_loss","loss","gain","acc","acc_gain"]
    rows=[]
    for (block,label),g in z.groupby(["block","model"]):
        fields_by_f=g.groupby("target")[fields].mean()
        target_gain=fields_by_f.gain
        for name,w in [("original",g.weight),("forest",1/g.groupby("target").weight.transform("size"))]:
            row=dict(block=block,model=label,weighting=name,rows=len(g),pairs=g.groupby(KEY).ngroups,
                     targets=len(fields_by_f),wins=(target_gain>1e-10).sum(),min_train=g.n_train.min(),
                     **dict(zip(fields,np.average(g[fields],axis=0,weights=w))))
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    pool=prepare()
    z=augment(table(pool))
    slopes=regress(z)
    save(slopes,"effects")
    print(slopes.round(3).to_string(index=False),flush=True)
    folds=cross(pool,z)
    save(folds[["model","block","a","b","target","n_train","baseline_p","p","gain"]],"probabilities")
    save(folds.groupby(["block","model","target"]).agg(n=("score","size"),gain=("gain","mean"),
                                    baseline=("baseline_loss","mean"),loss=("loss","mean")).reset_index(),"cv_forest")
    s=scores(folds)
    save(s,"cv")
    print(s.pivot(index=["block","model"],columns="weighting",values="gain").round(5).to_string())

if __name__=="__main__":
    main()
