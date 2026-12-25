"""Audit observed mixing with explicit dyad weights and hold the layer tables fixed."""
from argparse import ArgumentParser
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits
from analyze import BASE,OUT,bm_bandwidth,two_tails


def weights(x,a,b):
    v = x[:,a].astype(float)*x[:,b]
    return v/v.sum(1)[:,None]


def run(repo):
    root=repo/BASE
    t=pd.read_csv(root/"traits.csv").set_index("species")
    field=pd.read_csv(root/"all_pair_layer_transfer/field_inventory.csv")
    tree=np.load(root/"all_pair_layer_transfer/node_ages.npz")
    tree_sp=list(tree["names"])
    previous=pd.read_csv(OUT/"observed_layers.csv")
    results=[];deletions=[]
    for method in ("capture","acoustic"):
        for cut in (5,10):
            roster=previous.query("method==@method and cutoff==@cut and diet=='all'")
            g=field.query("method==@method and records>=@cut and tree_match").merge(
                t[["Band","analysis_mass_g"]],left_on="species",right_index=True,validate="many_to_one"
            ).query("Band>0 and analysis_mass_g>0").merge(roster[["forest","condition"]],on=["forest","condition"])
            sp=sorted(g.species.unique()); sidx={s:i for i,s in enumerate(sp)}
            logb=np.log2(t.loc[sp,"Band"].to_numpy())
            mass=np.log2(t.loc[sp,"analysis_mass_g"].to_numpy())
            ids=[tree_sp.index(s) for s in sp]
            A=tree["ages_ma"]
            rng=np.random.default_rng(3881+cut+(100 if method=="acoustic" else 0))
            sim=bm_bandwidth(A[:,ids][:,:,ids],A.max(axis=(1,2)),mass,logb,rng)
            traits=np.column_stack((logb,sim))
            forests=[]; values=[];comps=[]
            for (f,c),rows in g.groupby(["forest","condition"]):
                ix=rows.species.map(sidx).to_numpy()
                h=rows.high.to_numpy(int);n=rows.records.to_numpy(int);l=n-h
                upper=int(h.sum())
                a,b=np.triu_indices(len(n),1)
                distances=abs(traits[ix[a]]-traits[ix[b]])
                hi=weights(h[None,:],a,b)[0];lo=weights(l[None,:],a,b)[0]
                sums=np.zeros((2,len(a))); num=0
                while num<4999:
                    rows_h=rng.multivariate_hypergeometric(n,upper,size=min(300,4999-num))
                    rows_l=n-rows_h
                    ok=(np.count_nonzero(rows_h,axis=1)>=2)&(np.count_nonzero(rows_l,axis=1)>=2)
                    if ok.any():
                        sums[0]+=weights(rows_h[ok],a,b).sum(0)
                        sums[1]+=weights(rows_l[ok],a,b).sum(0)
                        num+=int(ok.sum())
                eh,el=sums/num
                assert np.allclose([hi.sum(),lo.sum(),eh.sum(),el.sum()],1)
                scores=np.stack([(hi+lo)/2,(eh+el)/2]) @ distances
                old=roster[(roster.forest==f)&(roster.condition==c)].iloc[0]
                assert np.isclose(scores[0,0],old.observed)
                prop=h.sum()/n.sum()
                pop=np.stack([prop*hi+(1-prop)*lo,prop*eh+(1-prop)*el]) @ distances[:,0]
                forests.append(f);values.append(scores);comps.append(pop)
            fs=sorted(set(forests))
            grouped=np.stack([np.stack(values)[np.array(forests)==f].mean(0) for f in fs])
            weighted=np.stack([np.stack(comps)[np.array(forests)==f].mean(0) for f in fs])
            mean=grouped.mean(0)
            ratio=mean[0]/mean[1]-1
            null=ratio[1:];observed=ratio[0];weight=weighted.mean(0)
            for i,f in enumerate(fs):
                part=np.delete(grouped,i,axis=0).mean(0)
                dels=part[0]/part[1]-1
                deletions.append((method,cut,f,dels[0],two_tails(dels[0],dels[1:])))
            results.append(dict(method=method,cutoff=cut,forests=len(fs),species=len(sp),
                observed=mean[0,0],expected=mean[1,0],relative_excess=observed,
                null_median=np.median(null),null025=np.quantile(null,.025),
                null975=np.quantile(null,.975),posthoc_p=two_tails(observed,null),
                pooled_layer_relative=weight[0]/weight[1]-1))
    tab=pd.DataFrame(results)
    tab.to_csv(OUT/"phylogenetic_specificity.csv",index=False)
    pd.DataFrame(deletions,columns="method cutoff omitted relative_excess posthoc_p".split()).to_csv(
        OUT/"mix_forest_omissions.csv",index=False)
    print(tab.round(4).to_string(index=False))


if __name__=="__main__":
    from pathlib import Path
    p=ArgumentParser();p.add_argument("repo",type=Path)
    with threadpool_limits(limits=1):run(p.parse_args().repo)
