"""Exploratory tests of present-day foraging traits against phylogenetic BM plus mass."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular
from threadpoolctl import threadpool_limits

from vertical_evolution import BASE, FRACTION, HERE, VAR, kernels, restricted_data
sys.path.insert(0,str(BASE))
import layers


def grid_fits(transform, kernel, tips, raw_design, samples):
    """Shared forest contrasts for nested models; profile GLS coefficients on each covariance."""
    z=transform@raw_design
    if np.linalg.matrix_rank(z) != z.shape[1]:
        raise ValueError("non-estimable trait contrast")
    measure=transform@transform.T
    latent=transform@kernel[np.ix_(tips,tips)]@transform.T
    best=np.full(samples.shape[1],np.inf)
    winner=None
    for fraction in FRACTION:
        values,axes=np.linalg.eigh(fraction*latent+(1-fraction)*measure)
        x=axes.T@z
        y=axes.T@samples
        for v in VAR:
            diag=1+v*np.maximum(0,values)
            xt=x.T/diag
            normal=xt@x
            beta=np.linalg.solve(normal,xt@y)
            # Profile the Gaussian ML on identical forest-contrast dimensions.
            criterion=np.log(diag).sum()+np.sum(y*y/diag[:,None],axis=0)-np.sum(beta*(xt@y),axis=0)
            if criterion[0] < best[0]:
                winner=(fraction,v,beta[:,0].copy())
            best=np.minimum(best,criterion)
    return best,winner


def main():
    archive=np.load(HERE/"field_node_ages.npz")
    field,_,_=layers.inputs()
    field["tip"]=field.species.map({s:i for i,s in enumerate(archive["names"])})
    field["fruit_fraction"]=field.det_fruit/100
    field["glean_vs_aerial"]=field["mode"].map({"aerial":0.,"glean":1.})
    bm=kernels(archive["ages_ma"])[0]
    tests=[("capture","fruit",["fruit_fraction"]),("acoustic","strategy",["glean_vs_aerial"]),
           ("capture","wing",layers.FLIGHT),("acoustic","wing",layers.FLIGHT),("acoustic","voice",layers.VOICE)]
    rows=[]
    for j,(method,suite,traits) in enumerate(tests):
        for threshold in [5,10]:
            sub=field[(field.method==method)&(field.low+field.high>=threshold)].dropna(
                subset=["tip","log_adult_mass_g",*traits]).copy()
            tips=sub.tip.astype(int).to_numpy()
            y,T=restricted_data(sub,30)
            x0=sub[["log_adult_mass_g"]].to_numpy()
            x1=sub[["log_adult_mass_g",*traits]].to_numpy()
            _,(fraction,v,_)=grid_fits(T,bm,tips,x0,y[:,None])
            cov=np.eye(len(y))+v*(fraction*(T@bm[np.ix_(tips,tips)]@T.T)+(1-fraction)*(T@T.T))
            # The null mass mean is removed in every fit, so zero mass slope gives the same reference.
            rng=np.random.default_rng(20261202+j)
            simulated=cholesky(cov,lower=True)@rng.normal(size=(len(y),499))
            samples=np.column_stack([y,simulated])
            n0,_=grid_fits(T,bm,tips,x0,samples)
            n1,(_,_,beta)=grid_fits(T,bm,tips,x1,samples)
            gain=n0-n1
            assert gain.min()>-1e-7
            p=(1+(gain[1:]>=gain[0]-1e-8).sum())/len(gain)
            rows.append(dict(method=method,suite=suite,cutoff=threshold,species=sub.species.nunique(),
                             forests=sub.forest.nunique(),rows=len(sub),gain_2logL=gain[0],p=p,
                             terms="|".join(traits),coefficients="|".join(f"{b:.5g}" for b in beta[1:])))
    df=pd.DataFrame(rows)
    for _,g in df.groupby("cutoff"):
        ordered=g.sort_values("p")
        adjusted=np.maximum.accumulate(ordered.p.to_numpy()*np.arange(len(g),0,-1)).clip(0,1)
        df.loc[ordered.index,"p_holm"]=adjusted
    df.to_csv(HERE/"strategy_bm.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    with threadpool_limits(limits=1):
        main()
