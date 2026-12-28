"""Post-fit checks for shared geographic footprint, range extent, and common strategy."""
import argparse
from pathlib import Path
import sqlite3

import numpy as np
import pandas as pd
from scipy.linalg import cholesky
from scipy.sparse import csr_matrix

from analyse import HERE, write
from exposure import fit


def run(path,out):
    used=pd.read_csv(out/"exposure_model_species.csv").sort_values("taxon_id").reset_index(drop=True)
    regional=pd.read_csv(out/"species_forest_exposure.csv")
    with sqlite3.connect(f"{path.resolve().as_uri()}?mode=ro",uri=True) as db:
        member=pd.read_sql("""SELECT taxon_id,parent_id FROM map_membership
                    JOIN foliage_parent USING(parent_id)""",db)
        phy=pd.read_sql("SELECT taxon_a,taxon_b,bm_correlation FROM map_phylo",db)
        dominant=set(row[0] for row in db.execute("""SELECT species FROM map_strategy
                        WHERE stratum='A' AND invertebrate=1 AND plant=0 AND vertebrate=0"""))
        extent=pd.read_sql("SELECT taxon_id,positive_range_cell_count FROM map_species",db).set_index("taxon_id")
    idx=pd.Index(used.taxon_id)
    a,b=idx.get_indexer(phy.taxon_a),idx.get_indexer(phy.taxon_b)
    keep=(a>=0)&(b>=0)
    k=np.full((len(used),len(used)),np.nan)
    k[a[keep],b[keep]]=phy.bm_correlation[keep]
    k[b[keep],a[keep]]=phy.bm_correlation[keep]
    ids=idx.get_indexer(member.taxon_id)
    shared=csr_matrix((np.ones((ids>=0).sum()),(ids[ids>=0],member.parent_id[ids>=0])),shape=(len(used),51120))
    overlap=(shared@shared.T).toarray()
    s=overlap/np.sqrt(np.outer(overlap.diagonal(),overlap.diagonal()))
    counts=regional.pivot(index="taxon_id",columns="region",values="n_parent").reindex(idx).fillna(0)
    props=counts.div(counts.sum(axis=1),axis=0)
    results=[]
    for sample,mask in [("all",np.ones(len(used),dtype=bool)),("A_100pct_invertebrate",used.species.isin(dominant).to_numpy())]:
        d=used[mask]
        p=props[mask]
        p=p.loc[:,p.sum(axis=0)>0].iloc[:,:-1]
        baseline=np.column_stack([np.ones(len(d)),np.log2(d.mass),p,np.log2(extent.loc[d.taxon_id].positive_range_cell_count)])
        extended=np.column_stack([baseline,np.log2(d.ar),np.log2(d.pf)])
        for weight in [0,.25,.5,.75]:
            matrix=(1-weight)*k[np.ix_(mask,mask)]+weight*s[np.ix_(mask,mask)]
            chol=cholesky(matrix,lower=True)
            y=d.observed_foliage_m.to_numpy()
            _,_,s0,a0=fit(y,baseline,chol)
            b,se,s1,a1=fit(y,extended,chol)
            results.append(dict(sample=sample,n=len(d),overlap_covariance_weight=weight,ar_m_per_doubling=b[-2],
                       ar_se=se[-2],pf_m_per_doubling=b[-1],pf_se=se[-1],
                       delta_aic_traits_minus_base=a1-a0,additional_fraction_whitened_sse=1-s1/s0))
    write(pd.DataFrame(results),out/"exposure_sensitivity.csv")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("database",type=Path)
    p.add_argument("--output",type=Path,default=HERE/"results")
    args=p.parse_args()
    run(args.database,args.output)
