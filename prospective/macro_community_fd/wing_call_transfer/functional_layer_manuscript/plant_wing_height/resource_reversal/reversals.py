"""Held-forest-pair predictions of observed rank changes in our pinned plant SDM cohort."""
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.linalg import cho_factor,cho_solve
from scipy.special import ndtr
from threadpoolctl import threadpool_limits

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE))
from analysis import kernel,supported,MODELS

SEED={"Paranapiacaba","PedrasGrandes"}
SURVEYS=["capture_inventory","southern_inventory"]


def panel(diet,cutoff):
    sites=pd.concat([pd.read_csv(BASE/n) for n in ["canopy_cells.csv","southern_canopy_cells.csv"]])
    h=sites.groupby("forest").canopy_m.agg(["count","mean"]).query("count>=20")["mean"]
    s=pd.concat([pd.read_csv(BASE/(name+".csv")) for name in SURVEYS],ignore_index=True)
    assert not s.duplicated(["forest","species"]).any()
    n=s.low+s.high
    s=s[s.AR.gt(0)&n.ge(cutoff)&(s.plant.eq(100) if diet==100 else s.plant.gt(50))].copy()
    s=s.sort_values(["forest","species"]).reset_index(drop=True)
    s["n"]=s.low+s.high
    eff=s.n.clip(upper=30)/s.n
    s["y"]=np.log((s.high*eff+.5)/(s.low*eff+.5)/s.effort_ratio)
    s["x"]=np.log(s.AR/6)/.2
    s["z"]=(s.forest.map(h)-20)/10
    s["height"]=s.forest.map(h)
    s["noise"]=.5+4/(s.n.clip(upper=30)+1)
    return s


def covariance():
    t=np.load(BASE/"external_node_ages.npz")
    a=t["ages_ma"]
    return pd.DataFrame((1-a/a.max(axis=(1,2),keepdims=True)).mean(0),index=t["names"],columns=t["names"])


def draws_obs(s,rng,cap):
    f=s.n.clip(upper=30)/s.n if cap else np.ones(len(s))
    return rng.beta((s.high*f+.5).to_numpy()[:,None],(s.low*f+.5).to_numpy()[:,None],size=(len(s),50000))


def opposite(mu,cov):
    sd=np.sqrt(np.diag(cov))
    a,b=-mu/sd
    corr=cov[0,1]/np.prod(sd)
    assert abs(corr)<1
    normalizer=np.sqrt(2*np.pi)
    joint=quad(lambda x:np.exp(-x*x/2)*ndtr((b-corr*x)/np.sqrt(1-corr**2))/normalizer,
               -np.inf,a,epsabs=1e-10)[0]
    return float(np.clip(ndtr(a)+ndtr(b)-2*joint,0,1))


def folds(s,K):
    rows=[]
    rng=np.random.default_rng(1041204)
    beta=draws_obs(s,rng,False)
    betacap=draws_obs(s,rng,True)
    bm_cov=1.5*K.loc[s.species,s.species].to_numpy()+np.diag(s.noise)
    bm=np.linalg.cholesky(bm_cov)@rng.normal(size=(len(s),4999))
    index={(r.forest,r.species):r.Index for r in s.itertuples()}
    sets=s.groupby("forest").species.agg(set).to_dict()
    dm=np.array([[1,-1,0,0],[0,0,1,-1]])
    nulls=[]
    for f,g in combinations(sorted(sets),2):
        spp=sorted(sets[f]&sets[g])
        if len(spp)<2:
            continue
        tr=s[(~s.forest.isin([f,g]))&s.z.notna()]
        pred_ok=supported(tr) and s[s.forest.isin([f,g])].z.notna().all()
        factors={}
        if pred_ok:
            for m in MODELS:
                factors[m]=cho_factor(kernel(tr,tr,K,m)+np.diag(tr.noise),lower=True)
        for a,b in combinations(spp,2):
            ids=[index[(l,k)] for l in (f,g) for k in (a,b)]
            te=s.loc[ids]
            delta=dm@te.y
            # Round-off in exactly tied effort-corrected odds must not create a rank.
            sign=np.sign(np.where(np.abs(delta)<1e-10,0,delta))
            outcome=float(sign.prod()<0) if sign.all() else np.nan
            def rev(draws):
                i,j,k,l=ids
                return ((draws[i]>draws[j])!=(draws[k]>draws[l]))
            nulls.append(rev(bm))
            row=dict(f=f,g=g,a=a,b=b,min_count=te.n.min(),gap_f=delta[0],gap_g=delta[1],
                     reversal=outcome,posterior=rev(beta).mean(),posterior_capped=rev(betacap).mean(),
                     train_forests=tr.forest.nunique(),train_species=tr.species.nunique(),scorable=pred_ok)
            if pred_ok:
                for m in MODELS:
                    cross=kernel(te,tr,K,m,shared_forest=False)
                    mu=cross@cho_solve(factors[m],tr.y)
                    C=kernel(te,te,K,m)+np.diag(te.noise)-cross@cho_solve(factors[m],cross.T)
                    p=opposite(dm@mu,dm@C@dm.T)
                    row[m]=p
                    row[m+"_brier"]=(p-outcome)**2
                    row[m+"_gap_f"],row[m+"_gap_g"]=dm@mu
            rows.append(row)
    return pd.DataFrame(rows),np.array(nulls)


def main():
    K=covariance()
    out,scores=[],[]
    for diet in [50,100]:
        for n in [5,10]:
            s=panel(diet,n)
            rows,sim=folds(s,K)
            out.append(rows.assign(diet=diet,min_n=n))
            for name,t in [("all",rows),("without_discovery_forests",rows[(~rows.f.isin(SEED))&(~rows.g.isin(SEED))]),
                           ("without_Pedras",rows[(rows.f!="PedrasGrandes")&(rows.g!="PedrasGrandes")])]:
                t=t.dropna(subset=["reversal"])
                if t.empty:
                    continue
                groups=t.groupby(["f","g"])
                actual=groups.reversal.mean().mean()
                nul=np.mean([sim[idx].mean(axis=0) for idx in groups.groups.values()],axis=0)
                scored=t.dropna(subset=["interaction_brier"])
                by=scored.groupby(["f","g"])[[m+"_brier" for m in MODELS]].mean()
                good=t[t.reversal.eq(1)&t.posterior.ge(.95)]
                row=dict(diet=diet,min_n=n,subset=name,comparisons=len(t),unique_pairs=len(t[["a","b"]].drop_duplicates()),
                         forests=len(set(t.f)|set(t.g)),forest_pairs=groups.ngroups,observed_reversals=int(t.reversal.sum()),
                         strong_reversals=len(good),
                         strong_capped=int((t.reversal.eq(1)&t.posterior_capped.ge(.95)).sum()),
                         reversal_rate=actual,bm_null_median=np.median(nul),null_lo=np.quantile(nul,.025),
                         null_hi=np.quantile(nul,.975),upper_tail=(1+(nul>=actual-1e-12).sum())/5000,
                         scored_comparisons=len(scored),scored_forest_pairs=len(by),
                         interaction_beats_BM=int((by.interaction_brier<by.BM_brier-1e-12).sum()))
                row.update(by.mean().to_dict())
                scores.append(row)
    pd.concat(out).to_csv(HERE/"forest_pair_predictions.csv",index=False,float_format="%.10g")
    pd.DataFrame(scores).to_csv(HERE/"reversal_summary.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
