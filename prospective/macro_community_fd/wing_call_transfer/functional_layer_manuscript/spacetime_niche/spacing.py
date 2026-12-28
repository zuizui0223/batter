"""Phylogenetic nearest-neighbour spacing on the unchanged 13-landscape layer roster."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.special import expit

HERE = Path(__file__).resolve().parent
PAPER = HERE.parent
sys.path.insert(0,str(PAPER/"niche_complementarity"))
from complementarity import field_roster, kernels, measurements, holm

N = 4999


def spacing(prob):
    v = np.sort(prob,axis=0)
    g = np.diff(v,axis=0)
    near = np.concatenate([g[:1],np.minimum(g[:-1],g[1:]),g[-1:]]).mean(axis=0)
    span = v[-1]-v[0]
    # Identical observed niche centres do not have a defined shape.
    scaled = np.divide(near*(len(v)-1),span,out=np.full_like(near,np.nan),where=span>1e-12)
    return near,scaled


def null(s, bm, method):
    fits=pd.read_csv(PAPER/"acoustic_resource_validation/expanded_half_life.csv")
    r=fits[(fits.method==method)&(fits.roster=="expanded")&(fits.cutoff==5)&fits.omitted.isna()&
           np.isinf(fits.half_life_ma)&(fits.catuaba_ratio.isna()|fits.catuaba_ratio.eq(.25))]
    assert len(r)==1
    tau,frac=r.iloc[0][["variance_grid","species_fraction"]]
    tips=s.tip.to_numpy()
    latent=tau*frac*bm[np.ix_(tips,tips)]+np.eye(len(s))*tau*(1-frac)
    eta,meas=measurements(s,30)
    design=pd.get_dummies(s.forest,dtype=float).to_numpy()
    wt=np.linalg.solve(latent+np.diag(meas),design)
    mu=design@np.linalg.solve(wt.T@design,wt.T@eta)
    rng=np.random.default_rng(120307+(method=="capture"))
    z=mu[:,None]+np.linalg.cholesky(latent)@rng.standard_normal((len(s),N))
    n=(s.low+s.high).to_numpy(dtype=int)[:,None]
    e=s.effort_ratio.to_numpy()[:,None]
    high=rng.binomial(n,expit(z+np.log(e)))
    scale=np.minimum(n,30)/n
    return expit(np.log((high*scale+.5)/((n-high)*scale+.5))-np.log(e))


def main():
    field,ages=field_roster()
    bm=kernels(ages)[0]
    rows,sites=[],[]
    for method,s in field.groupby("method"):
        s=s.reset_index(drop=True)
        q=expit(measurements(s,30)[0])
        sim=null(s,bm,method)
        for cutoff in (5,10):
            usable=s[(s.low+s.high)>=cutoff]
            groups=[(f,g) for f,g in usable.groupby("forest") if len(g)>=3]
            outputs=[]
            for f,g in groups:
                ids=g.index.to_numpy()
                obs=spacing(q[ids,None])
                draws=spacing(sim[ids])
                sites.append(dict(method=method,minimum=cutoff,forest=f,species=len(g),
                                  nearest=obs[0][0],nearest_bm=np.mean(draws[0]),scaled=obs[1][0]))
                outputs.append((obs,draws))
            for j,metric in enumerate(["nearest","span_scaled"]):
                observed=np.nanmean([v[0][j][0] for v in outputs])
                expected=np.nanmean([v[1][j] for v in outputs],axis=0)
                rows.append(dict(method=method,minimum=cutoff,metric=metric,forests=len(groups),
                                 species=len(set.union(*(set(g.species) for _,g in groups))),
                                 observed=observed,bm_mean=expected.mean(),bm_lo=np.quantile(expected,.025),
                                 bm_hi=np.quantile(expected,.975),p=(1+sum(expected>=observed-1e-12))/(N+1)))
    out=pd.DataFrame(rows)
    for _,g in out.groupby(["minimum","metric"]):
        out.loc[g.index,"p_holm"]=holm(g.p.to_numpy())
    out.to_csv(HERE/"spacing_summary.csv",index=False,float_format="%.9g")
    pd.DataFrame(sites).to_csv(HERE/"spacing_forests.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    main()
