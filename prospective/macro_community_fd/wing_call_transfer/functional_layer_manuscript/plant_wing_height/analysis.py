"""Directional Brownian null and prediction of among-species contrasts in held forests."""
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import cho_factor, cho_solve
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
SEEDS={"carollia_perspicillata","carollia_brevicauda","eonycteris_spelaea","macroglossus_minimus"}
SITES={"Amana","BDFFP","Makiling","Palanan","Iwokrama"}
SEED_PAIRS={tuple(sorted(pair)) for pair in [("carollia_perspicillata","carollia_brevicauda"),("eonycteris_spelaea","macroglossus_minimus")]}
GENERA={s.split("_")[0] for s in SEEDS}
REGION={"Makiling":"Philippines","Palanan":"Philippines","Dzibilchaltun":"Mexico","Guacharacal":"Colombia",
        "Paracou":"French_Guiana","RioDoce":"Brazil","Catuaba":"Brazil","Amana":"Brazil","BDFFP":"Brazil"}
MODELS=["BM","wing","interaction"]


def phylogeny():
    trees=np.load(HERE/"plant_node_ages.npz")
    ages=trees["ages_ma"]
    return pd.DataFrame((1-ages/ages.max(axis=(1,2),keepdims=True)).mean(axis=0),index=trees["names"],columns=trees["names"])


def roster(diet=100,minimum=5,source="AR"):
    obs=pd.read_csv(HERE/"capture_inventory.csv")
    n=obs.low+obs.high
    diet_ok=obs.plant.eq(100) if diet==100 else obs.plant.gt(50)
    df=obs[diet_ok & (n>=minimum) & obs[source].gt(0)].copy()
    df["ar"]=df[source]
    df["n"]=df.low+df.high
    capped=df.n.clip(upper=30)
    df["y"]=np.log((.5+capped*df.high/df.n)/(.5+capped*df.low/df.n))-np.log(df.effort_ratio)
    df["x"]=np.log(df.ar/6)/.2
    df["noise"]=.5+4/(capped+1)
    heights=pd.read_csv(HERE/"canopy_cells.csv").groupby("forest").canopy_m.agg(["mean","count"])
    df["height"]=df.forest.map(heights.loc[heights["count"]>=20,"mean"])
    df["z"]=(df.height-20)/10
    return df.sort_values(["forest","species"]).reset_index(drop=True)


def pairs(df):
    rows=[]
    for forest,g in df.groupby("forest"):
        for i,j in combinations(g.index,2):
            a,b=df.loc[i],df.loc[j]
            rows.append(dict(forest=forest,region=REGION[forest],a=a.species,b=b.species,i=i,j=j,
                             ar_diff=a.ar-b.ar,observed=a.y-b.y,family=a.family,
                             novel_taxa=a.species not in SEEDS and b.species not in SEEDS,
                             novel_genera=a.species.split("_")[0] not in GENERA and b.species.split("_")[0] not in GENERA,
                             same_genus=a.species.split("_")[0]==b.species.split("_")[0],
                             seed_pair=(a.species,b.species) in SEED_PAIRS))
    out=pd.DataFrame(rows)
    out["repeated"]=out.groupby(["a","b"]).forest.transform("size")>=2
    return out


def concordance(pred,obs):
    return (.5 + .5*np.sign(pred)*np.sign(obs))


def direction(df,K,diet,n,source,summary,forests):
    p=pairs(df)
    taxa=df.species.tolist()
    cov=1.5*K.loc[taxa,taxa].to_numpy()+np.diag(df.noise)
    draws=np.linalg.cholesky(cov) @ np.random.default_rng(1041203).normal(size=(len(df),4999))
    novel=~p.forest.isin(SITES)
    m=p.novel_taxa & novel
    masks={"independent":m,"independent_genera":novel & p.novel_genera,"independent_congeneric":m & p.same_genus,
           "independent_repeated":m & p.set_index(["a","b"]).index.isin(p[m].groupby(["a","b"]).size().loc[lambda s:s>=2].index),
           "new_taxa_known_forest":~novel & p.novel_taxa,"known_taxa_new_forest":novel & ~p.novel_taxa,
           "prior_pairs":p.seed_pair,"all":p.index>=0}
    obs=concordance(p.ar_diff,p.observed).to_numpy()
    null=concordance(p.ar_diff.to_numpy()[:,None],draws[p.i]-draws[p.j])
    for label,include in masks.items():
        sel=p[include]
        base=dict(diet=diet,min_n=n,ar_source=source,comparison=label,forests=sel.forest.nunique(),
                  regions=sel.region.nunique(),pairs=len(sel[["a","b"]].drop_duplicates()),pair_forests=len(sel),
                  species=len(set(sel.a)|set(sel.b)),families=sel.family.nunique())
        if sel.empty:
            summary.append(base)
            continue
        forest_ids=list(sel.groupby("forest").groups.items())
        observed=np.array([obs[idx].mean() for f,idx in forest_ids])
        sims=np.mean([null[idx].mean(axis=0) for f,idx in forest_ids],axis=0)
        regional_scores=sel.assign(score=obs[sel.index]).groupby(["region","forest"]).score.mean().groupby("region").mean()
        summary.append(dict(**base,accuracy=observed.mean(),region_equal=regional_scores.mean(),
                            null_lower=np.quantile(sims,.025),null_upper=np.quantile(sims,.975),
                            p_upper=(1+sum(sims>=observed.mean()-1e-12))/5000))
        for (f,idx),value in zip(forest_ids,observed):
            forests.append(dict(diet=diet,min_n=n,ar_source=source,comparison=label,forest=f,
                                pair_forests=len(idx),accuracy=value))
    if n==5 and source=="AR":
        p.assign(agreement=obs).drop(columns=["i","j"]).to_csv(HERE/f"pair_inventory_{diet}.csv",index=False,float_format="%.8g")


def kernel(a,b,K,model,shared_forest=True):
    cov=1.5*K.loc[a.species,b.species].to_numpy()+9+.25*np.outer(a.z,b.z)
    if shared_forest:
        cov+=np.equal.outer(a.forest.to_numpy(),b.forest.to_numpy())
    if model!="BM":
        cov+=.25*np.outer(a.x,b.x)
    if model=="interaction":
        cov+=.25*np.outer(a.x*a.z,b.x*b.z)
    return cov


def fit_predict(tr,te,K,model,uncertainty=False):
    cov=kernel(tr,tr,K,model)+np.diag(tr.noise)
    fac=cho_factor(cov,lower=True)
    cross=kernel(te,tr,K,model,shared_forest=False)
    mu=cross@cho_solve(fac,tr.y)
    if not uncertainty:
        return mu
    # Predict a new forest's latent species-by-forest response; exclude count noise.
    var=1.5+9+.25*te.z.to_numpy()**2+1+.5
    if model!="BM":
        var+=.25*te.x.to_numpy()**2
    if model=="interaction":
        var+=.25*(te.x*te.z).to_numpy()**2
    var-=np.sum(cross*cho_solve(fac,cross.T).T,axis=1)
    assert (var>=-1e-9).all()
    return mu,np.sqrt(np.maximum(0,var))


def supported(tr):
    shared=tr.groupby("forest").filter(lambda g:len(g)>=2)
    return tr.species.nunique()>=4 and shared.height.nunique()>=3


def models(df,K,diet,n):
    df=df.dropna(subset=["height"]).reset_index(drop=True)
    p=pairs(df)
    rows=[]
    for pair in p.itertuples():
        te=df.loc[[pair.i,pair.j]]
        for fold in ["forest","forest_and_pair","forest_and_family"]:
            tr=df[df.forest!=pair.forest]
            if fold=="forest_and_pair":
                tr=tr[~tr.species.isin(te.species)]
            if fold=="forest_and_family":
                tr=tr[~tr.family.isin(te.family)]
            result=dict(diet=diet,min_n=n,fold=fold,forest=pair.forest,a=pair.a,b=pair.b,
                        independent=pair.novel_taxa and pair.forest not in SITES,
                        train_species=tr.species.nunique(),train_forests=tr.forest.nunique(),
                        train_pair_forests=int((tr.groupby("forest").size()>=2).sum()),
                        scorable=supported(tr),observed=pair.observed)
            if result["scorable"]:
                for model in MODELS:
                    mu=fit_predict(tr,te,K,model)
                    result[model]=mu[0]-mu[1]
            rows.append(result)
    return pd.DataFrame(rows)


def main():
    K=phylogeny()
    summaries,forests,all_cv=[],[],[]
    for diet in [100,50]:
        for n in [5,10]:
            for source in ["AR","AR_regional","global"]:
                df=roster(diet,n,source)
                direction(df,K,diet,n,source,summaries,forests)
                if source=="AR":
                    all_cv.append(models(df,K,diet,n))
    pd.DataFrame(summaries).to_csv(HERE/"rank_null.csv",index=False,float_format="%.9g")
    pd.DataFrame(forests).to_csv(HERE/"rank_by_forest.csv",index=False,float_format="%.9g")
    cv=pd.concat(all_cv,ignore_index=True)
    cv.to_csv(HERE/"transfer_predictions.csv",index=False,float_format="%.10g")
    scored=cv[cv.scorable].copy()
    for model in MODELS:
        scored[model+"_mse"]=(scored[model]-scored.observed)**2
        scored[model+"_rank"]=concordance(scored[model],scored.observed)
    groups=["diet","min_n","fold"]
    metrics=[m+s for m in MODELS for s in ["_mse","_rank"]]
    tables=[]
    for label,sub in [("all",scored),("independent",scored[scored.independent])]:
        site=sub.groupby(groups+["forest"])[metrics].mean()
        site["n_pair_forests"]=sub.groupby(groups+["forest"]).size()
        site["gain"]=site.wing_mse-site.interaction_mse
        site["subset"]=label
        tables.append(site.reset_index())
    sites=pd.concat(tables)
    sites.to_csv(HERE/"transfer_by_forest.csv",index=False,float_format="%.10g")
    out=[]
    for key,g in sites.groupby(groups+["subset"]):
        gains=g.gain.to_numpy()
        out.append(dict(zip(groups+["subset"],key))|g[metrics].mean().to_dict()|
                   dict(forests=len(g),pair_forests=g.n_pair_forests.sum(),improved=int((gains>0).sum()),
                        min_drop_one_gain=min((gains.sum()-gains)/(len(g)-1)) if len(g)>1 else np.nan))
    pd.DataFrame(out).to_csv(HERE/"transfer_summary.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
