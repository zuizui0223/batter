"""Hold out whole landscapes; compare conditional layer allocation and species-pair separation."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit, logit
from scipy.stats import spearmanr

HERE=Path(__file__).resolve().parent
CLIMATE=["temp_dev","rain_dev"]
FLIGHT=["log_AR","log_WL_N_m2"]
VOICE=["log_PF","log_duration","log_Band"]
MODE=["mode_trawl","mode_glean","mode_flutter"]
PREY=["rank_lepidoptera","rank_diptera"]
FOOD=["det_fruit","det_nect","det_inv"]
SUITES={"capture":{"resource":FOOD,"wings":FLIGHT,"joint":FOOD+FLIGHT},
        "acoustic":{"strategy":MODE,"wings_voice":FLIGHT+VOICE,"prey_rank":PREY,
                    "joint":MODE+PREY+FLIGHT+VOICE}}
MODELS=["phylogeny_mass","climate","ecology","additive","interaction"]


def inputs():
    tree=np.load(HERE/"phylogeny.npz")
    t=pd.read_csv(HERE/"traits.csv")
    t["tip"]=t.species.map(dict(zip(tree["names"],range(len(tree["names"])))))
    t["mode"]=t.guild.map({"OA":"aerial","EA":"aerial","ET":"trawl","NG":"glean","NF":"flutter"})
    for category in ["trawl","glean","flutter"]:
        t["mode_"+category]=t["mode"].eq(category).astype(float).where(t["mode"].notna())
    for k in ["adult_mass_g","AR","WL_N_m2","PF","duration","Band"]:
        t["log_"+k]=np.log(t[k].where(t[k]>0))
    f=pd.read_csv(HERE/"field.csv").merge(t,on="species",validate="many_to_one")
    return climate_deviation(f),t,tree["cov"]


def climate_deviation(f):
    f=f.copy()
    f["temp_dev"]=((f.temp-f.temp_mean)/f.temp_sd.clip(lower=1)).clip(-3,3)
    f["rain_dev"]=((np.log1p(f.rain)-f.lograin_mean)/f.lograin_sd.clip(lower=.10)).clip(-3,3)
    return f


def eligible(f,method,cols,threshold):
    return f.loc[f.method.eq(method)&(f.low+f.high>=threshold)&f.climate_cells.ge(5)].dropna(
        subset=["tip","log_adult_mass_g",*cols,*CLIMATE]).copy()


def features(f, model, eco, centers):
    x=f[["log_adult_mass_g"]].copy()
    if model in ("climate","additive","interaction"):
        x[CLIMATE]=f[CLIMATE]
    if model in ("ecology","additive","interaction"):
        x[eco]=f[eco]
    if model=="interaction":
        for k in eco:
            for c in CLIMATE:
                x[k+"_"+c]=(f[k]-centers[k])*(f[c]-centers[c])
    return x.to_numpy()


def fitted(train,model,eco,cov):
    u=np.sort(train.tip.unique().astype(int))
    L=np.linalg.cholesky(cov[np.ix_(u,u)])
    centers=train[eco+CLIMATE].mean()
    X=features(train,model,eco,centers)
    mean=X.mean(axis=0); sd=X.std(axis=0); keep=sd>1e-8
    def design(rows):
        vals=(features(rows,model,eco,centers)[:,keep]-mean[keep])/sd[keep]
        phy=np.linalg.solve(L,cov[np.ix_(rows.tip.astype(int),u)].T).T
        return np.column_stack([np.ones(len(rows)),vals,phy])
    x=design(train)
    y=(train.high/(train.high+train.low)).to_numpy()
    offset=np.log(train.effort_ratio.to_numpy())
    w=1/train.groupby("forest").forest.transform("size").to_numpy()
    w=w*len(train)/w.sum()
    def loss(b):
        eta=x@b+offset
        pen=b.copy();pen[0]=0
        return w@(np.logaddexp(0,eta)-y*eta)+.5*(pen@pen),x.T@(w*(expit(eta)-y))+pen
    fit=minimize(loss,np.zeros(x.shape[1]),jac=True,method="L-BFGS-B",
                 options={"ftol":1e-14,"gtol":1e-8,"maxiter":1000})
    if not fit.success or np.max(np.abs(fit.jac))>=1e-3:
        # L-BFGS line search can stop at roundoff on nearly stationary fits.
        fit=minimize(loss,fit.x,jac=True,method="BFGS",options={"gtol":1e-7,"maxiter":1000})
    assert fit.success and np.max(np.abs(fit.jac))<1e-3
    return lambda test: design(test)@fit.x


def equal_effort_obs(frame):
    return expit(np.log((frame.high+.5)/(frame.low+.5))-np.log(frame.effort_ratio))


def metrics(held,log_odds):
    e=log_odds+np.log(held.effort_ratio.to_numpy())
    obs=held.high/(held.low+held.high)
    loss=np.mean(np.logaddexp(0,e)-obs*e)
    ij=np.triu_indices(len(held),1)
    def differences(values):
        v=np.asarray(values);return v[ij[0]]-v[ij[1]]
    obs_diff=differences(equal_effort_obs(held));pred_diff=differences(expit(log_odds))
    return dict(logloss=loss,separation_mae=np.abs(abs(obs_diff)-abs(pred_diff)).mean(),
                signed_gap_mae=np.abs(obs_diff-pred_diff).mean())


def observed_pairs(f):
    pairs=[]
    for method,suites in SUITES.items():
        for name,cols in suites.items():
            if name=="joint": continue
            for place,g in eligible(f,method,cols,5).groupby("forest"):
                if len(g)<4: continue
                for a,b in combinations(g.index,2):
                    first,second=g.loc[a],g.loc[b]
                    if name=="strategy":
                        distance=float(first["mode"]!=second["mode"])
                    elif name=="resource":
                        # Half L1 on all ten reported diet components, percentage scale.
                        fields=[c for c in f if c.startswith("det_")]
                        if first[fields].isna().any() or second[fields].isna().any():continue
                        distance=(first[fields]-second[fields]).abs().sum()/200
                    elif name=="prey_rank":
                        fields=[c for c in f if c.startswith("rank_")]
                        distance=(first[fields]-second[fields]).abs().sum()/2
                    else:
                        # Standardize within the forest; drop dimensions without between-species variation.
                        sd=g[cols].std(ddof=0).replace(0,np.nan)
                        distance=np.sqrt((((first[cols]-second[cols])/sd)**2).astype(float).mean())
                    sep=abs(np.diff(equal_effort_obs(g.loc[[a,b]])))[0]
                    pairs.append(dict(method=method,axis=name,forest=place,a=first.species,b=second.species,
                                      distance=distance,separation=sep))
    p=pd.DataFrame(pairs)
    p.to_csv(HERE/"observed_pairs.csv",index=False,float_format="%.8g")
    rows=[]
    for (method,axis,forest),g in p.groupby(["method","axis","forest"]):
        rho=(spearmanr(g.distance,g.separation).statistic if g.distance.nunique()>1 and g.separation.nunique()>1 else np.nan)
        delta=np.nan
        if axis=="strategy" and g.groupby("distance").size().reindex([0.,1.],fill_value=0).min()>=2:
            delta=g.loc[g.distance.eq(1),"separation"].mean()-g.loc[g.distance.eq(0),"separation"].mean()
        rows.append(dict(method=method,axis=axis,forest=forest,pairs=len(g),rho=rho,different_minus_same=delta))
    pd.DataFrame(rows).to_csv(HERE/"pair_associations.csv",index=False,float_format="%.9g")


def main():
    f,t,cov=inputs(); detail=[];coverage=[];predictions=[]
    for method,suites in SUITES.items():
        for suite,cols in suites.items():
            for threshold in [5,10]:
                roster=eligible(f,method,cols,threshold)
                for place in f.loc[f.method.eq(method),"forest"].unique():
                    held=roster[roster.forest.eq(place)]
                    for disjoint in [False, True]:
                        train=roster[~roster.forest.eq(place)]
                        if disjoint:train=train[~train.species.isin(held.species)]
                        key=dict(method=method,suite=suite,cutoff=threshold,exclude_test_species=disjoint,forest=place)
                        ok=len(held)>=2 and train.species.nunique()>=3 and train.forest.nunique()>=2
                        coverage.append(dict(**key,train_species=train.species.nunique(),train_forests=train.forest.nunique(),
                                             held_species=len(held),admitted=ok))
                        if not ok:continue
                        for model in MODELS:
                            eta=fitted(train,model,cols,cov)(held)
                            detail.append(dict(**key,model=model,**metrics(held,eta)))
                            if suite=="joint" and threshold==5 and not disjoint:
                                predictions.extend(dict(**key,model=model,species=s,upper_probability=p,
                                                        lower_count=l,upper_count=h,effort_ratio=r)
                                    for s,p,l,h,r in zip(held.species,expit(eta),held.low,held.high,held.effort_ratio))
    d=pd.DataFrame(detail)
    for name,df in [("coverage",pd.DataFrame(coverage)),("held_scores",d),("held_predictions",pd.DataFrame(predictions))]:
        df.to_csv(HERE/(name+".csv"),index=False,float_format="%.10g")
    group=["method","suite","cutoff","exclude_test_species","model"]
    result=d.groupby(group).agg(forests=("forest","nunique"),logloss=("logloss","mean"),
                                separation_mae=("separation_mae","mean"),signed_gap_mae=("signed_gap_mae","mean")).reset_index()
    result.to_csv(HERE/"summary.csv",index=False,float_format="%.10g")
    observed_pairs(f)


if __name__=="__main__":
    main()
