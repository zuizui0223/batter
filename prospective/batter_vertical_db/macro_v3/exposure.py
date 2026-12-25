"""Species-level available foliage height and traits, controlling region mix and Brownian covariance."""
import argparse
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from scipy.linalg import cholesky, solve_triangular

from analyse import HERE, write


def fit(y, covariates, chol):
    y_w=solve_triangular(chol,y,lower=True)
    x_w=solve_triangular(chol,covariates,lower=True)
    beta,_,rank,_=np.linalg.lstsq(x_w,y_w,rcond=None)
    assert rank==x_w.shape[1]
    residual=y_w-x_w@beta
    sse=residual@residual
    n=len(y)
    se=np.sqrt(np.diag(np.linalg.inv(x_w.T@x_w))*sse/(n-rank))
    minus2ll=n*(np.log(2*np.pi)+1+np.log(sse/n))+2*np.log(chol.diagonal()).sum()
    return beta,se,sse,minus2ll+2*(rank+1)


def run(path,out):
    with sqlite3.connect(f"{path.resolve().as_uri()}?mode=ro",uri=True) as db:
        regional=pd.read_sql("""SELECT m.taxon_id,s.species,p.region,count(*) n_parent,
                 sum(p.mean_foliage_height) foliage_height_sum_m
                 FROM map_membership m JOIN foliage_parent p USING(parent_id)
                 JOIN map_species s USING(taxon_id) GROUP BY m.taxon_id,p.region""",db)
        traits=pd.read_sql("""SELECT m.taxon_id,m.species,m.family,c."aspect.ratio" ar,c."peak.f" pf,
                 coalesce(t.value,c."body.mass") mass,
                 CASE WHEN t.value IS NOT NULL THEN 'v2_primary' ELSE 'conenna' END mass_source
                 FROM map_species m JOIN conenna_traits c USING(species)
                 LEFT JOIN traits_primary t ON t.species=m.species AND t.trait='body_mass'
                 WHERE c."aspect.ratio">0 AND c."peak.f">0 AND coalesce(t.value,c."body.mass")>0 AND EXISTS
                 (SELECT 1 FROM map_phylo k WHERE k.taxon_a=m.taxon_id AND k.taxon_b=m.taxon_id)""",db)
        phy=pd.read_sql("SELECT taxon_a,taxon_b,bm_correlation FROM map_phylo",db)
    size=1+max(phy.taxon_a.max(),phy.taxon_b.max())
    k=np.full((size,size),np.nan)
    k[phy.taxon_a,phy.taxon_b]=phy.bm_correlation
    k[phy.taxon_b,phy.taxon_a]=phy.bm_correlation
    write(regional,out/"species_forest_exposure.csv")
    results=[]
    used=[]
    regions=sorted(regional.region.unique())
    for exclude in [None]+regions:
        sub=regional[regional.region!=exclude] if exclude else regional
        counts=sub.pivot(index="taxon_id",columns="region",values="n_parent").fillna(0)
        total=counts.sum(axis=1)
        coverage=sub.groupby("taxon_id").foliage_height_sum_m.sum()/total
        joined=traits.set_index("taxon_id").join(coverage.rename("observed_foliage_m"),how="inner")
        joined["n_cells"]=total.loc[joined.index]
        fractions=counts.div(total,axis=0)
        for threshold in ([1] if exclude else [1,3,10]):
            d=joined[joined.n_cells>=threshold].sort_index()
            idx=d.index.to_numpy()
            mix=fractions.loc[idx]
            # Closed proportions: drop the last nonempty region to set a reference.
            mix=mix.loc[:,mix.sum(axis=0)>0].iloc[:,:-1]
            base=np.column_stack([np.ones(len(d)),np.log2(d.mass),mix])
            full=np.column_stack([base,np.log2(d.ar),np.log2(d.pf)])
            chol=cholesky(k[np.ix_(idx,idx)],lower=True)
            y=d.observed_foliage_m.to_numpy()
            _,_,s0,a0=fit(y,base,chol)
            b,se,s1,a1=fit(y,full,chol)
            results.append(dict(omitted_region=exclude or "none",min_parents=threshold,species=len(d),families=d.family.nunique(),
                           ar_m_per_doubling=b[-2],ar_se=se[-2],pf_m_per_doubling=b[-1],pf_se=se[-1],
                           base_aic=a0,traits_aic=a1,delta_aic_traits_minus_base=a1-a0,
                           additional_fraction_whitened_sse=1-s1/s0))
            if not exclude and threshold==1:
                used=d.reset_index()
    write(used,out/"exposure_model_species.csv")
    write(pd.DataFrame(results),out/"exposure_models.csv")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("database",type=Path)
    p.add_argument("--output",type=Path,default=HERE/"results")
    args=p.parse_args()
    args.output.mkdir(exist_ok=True,parents=True)
    run(args.database,args.output)
