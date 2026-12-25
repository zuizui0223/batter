"""Replay region-and-family holdouts after jointly randomizing both wing traits."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.linalg import null_space, solve_triangular
from scipy.optimize import minimize
from scipy.special import expit

out=Path(__file__).resolve().parent
source=out.parents[1]/"work/v55b_global"
obs=pd.read_csv(source/"macro_fd_v55b_predictions.csv").query("design=='primary24' and cohort=='full'")
species=obs.drop_duplicates("species").set_index("species")
labels=pd.read_csv(out/"adaptation_rosters.csv").set_index("species")
phy=np.load(source/"macro_fd_v55b_phylo.npz")
cov=pd.DataFrame(phy["cov"],index=phy["names"],columns=phy["names"])
saved=pd.read_csv(out/"forest_guild_scores_family.csv").query("penalty==1 and selection=='all'")
base=["log_BM","delta_abs_lat","log_global_range_area_km2","in_range_fraction"]+[c for c in obs if c.startswith("delta_bio")]

def standardize(a,b,w):
    mu=np.average(a,axis=0,weights=w)
    sd=np.sqrt(np.average((a-mu)**2,axis=0,weights=w))
    sd[sd<1e-10]=1
    return (a-mu)/sd,(b-mu)/sd

def logistic(x,v,w,y):
    # Newton iteration in an equivalent lower-dimensional Cholesky embedding.
    coef=np.zeros(x.shape[1])
    penalty=np.r_[0.,np.ones(len(coef)-1)]
    def value(c):
        z=x@c
        return w@(np.logaddexp(0,z)-y*z)+.5*np.dot(penalty*c,c)
    for _ in range(80):
        p=expit(x@coef)
        grad=x.T@(w*(p-y))+penalty*coef
        if np.max(abs(grad))<1e-8:
            return v@coef
        hessian=(x.T*(w*p*(1-p)))@x+np.diag(penalty)
        step=np.linalg.solve(hessian,grad)
        rate=1.
        before=value(coef)
        while value(coef-rate*step)>before+1e-12:
            rate/=2
            assert rate>1e-10
        coef-=rate*step
    raise RuntimeError("logistic fit failed to converge")

rows=[]
for tag in ["original","common_external"]:
    lab=labels[tag].dropna()
    obs1=obs.assign(label=obs.species.map(lab)).query("label in ['open','narrow']").copy()
    obs1["sw"]=1/(obs1.region.nunique()*obs1.groupby("region").genus.transform("nunique")*obs1.groupby(["region","genus"]).species.transform("size"))
    assert np.isclose(obs1.sw.sum(),1)
    folds=[]
    for (region,family),test in obs1.groupby(["region","family"]):
        train=obs1[obs1.region.ne(region)&obs1.family.ne(family)]
        w=1/train.groupby("species").species.transform("size").to_numpy()
        train_w, test_w=standardize(train[base].to_numpy(),test[base].to_numpy(),w)
        unique=pd.Index(train.species.unique())
        l=np.linalg.cholesky(cov.loc[unique,unique])
        tx=l[unique.get_indexer(train.species)]
        vx=solve_triangular(l,cov.loc[unique,test.species],lower=True).T
        x=np.column_stack([np.ones(len(train)),train_w,tx])
        v=np.column_stack([np.ones(len(test)),test_w,vx])
        folds.append((x,v,w,train.label.eq("open").to_numpy(float),test.label.eq("open").to_numpy(float),
                      test.sw.to_numpy(),lab.index.get_indexer(train.species),lab.index.get_indexer(test.species)))
    lower=np.linalg.cholesky(cov.loc[lab.index,lab.index])
    d=np.column_stack([np.ones(len(lab)),species.loc[lab.index,"log_BM"]])
    observed=species.loc[lab.index,["log_AR","log_WL"]].to_numpy()
    wx=solve_triangular(lower,d,lower=True)
    wy=solve_triangular(lower,observed,lower=True)
    h=null_space(wx.T)
    fitted=d@np.linalg.lstsq(wx,wy,rcond=None)[0]
    tr=lower@h
    e=h.T@wy
    assert np.allclose(fitted+tr@e,observed)
    def loss(wing):
        total=0
        for x,v,w,y,target,sw,i,j in folds:
            if wing is not None:
                a,b=standardize(wing[i],wing[j],w)
                x,v=np.column_stack([x,a]),np.column_stack([v,b])
            eta=logistic(x,v,w,y)
            total+=sw@(np.logaddexp(0,eta)-target*eta)
        return total
    baseline=loss(None)
    gain=baseline-loss(observed)
    previous=saved[saved.roster.eq(tag)].set_index("model")
    assert abs(previous.loc["B","loss"]-baseline)<3e-6 and abs(previous.loc["wing","gain_nats"]-gain)<3e-6
    rng=np.random.default_rng(20261201)
    null=[]
    for draw in range(399):
        noise=rng.choice([-1,1],size=(len(e),1))*e[rng.permutation(len(e))]
        null.append(baseline-loss(fitted+tr@noise))
    p=(1+np.count_nonzero(np.array(null)>=gain))/400
    rows.append([tag,len(folds),baseline,gain,np.median(null),np.quantile(null,.95),p])
    pd.DataFrame({"gain":null}).to_csv(out/f"predictive_null_draws_{tag}.csv",index=False)
    print(rows[-1],flush=True)
pd.DataFrame(rows,columns=["roster","folds","baseline_loss","observed_gain","null_median","null_q95","p_positive"]).to_csv(out/"predictive_phylo_null.csv",index=False)
