"""Secondary transfer test of height curves under phylogenetic and functional priors."""
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from prepare import HERE, BASE

WING = ["AR", "WL_N_m2"]
CALL = ["PF", "duration", "Band"]


def similarity(traits, columns, train):
    data=np.log(traits[columns].to_numpy())
    train_rows=traits.index.isin(train)
    sd=data[train_rows].std(axis=0)
    keep=sd>1e-10
    if not keep.any():
        return np.ones((len(data),len(data)))
    z=data[:,keep]/sd[keep]
    return np.exp(-.5*cdist(z,z,"sqeuclidean")/keep.sum())


def trait_models(f, make_panels, fit, distribution):
    traits=pd.read_csv(BASE/"resource_climate_layers/traits.csv").set_index("species")
    traits=traits.reindex(sorted(f.species.unique())).dropna(subset=WING+CALL)
    names=traits.index.tolist()
    with np.load(HERE.parent/"acoustic_resource_validation/expanded_node_ages.npz") as archive:
        roster=archive["names"].tolist()
        idx=[roster.index(sp) for sp in names]
        ages=archive["ages_ma"]
        bm=(1-ages/ages.max(axis=(1,2))[:,None,None]).mean(axis=0)[np.ix_(idx,idx)]
    family=(np.eye(len(names))+bm)/2
    def kernels(train):
        return {"phylogeny":family,
                "wing_call_phylogeny":.5*family+.25*similarity(traits,WING,train)+.25*similarity(traits,CALL,train)}
    groups=make_panels(f[f.species.isin(names)],names,True,"band")
    rows=[]
    for test in groups:
        training=[p for p in groups if p.forest!=test.forest and p.species!=test.species]
        seen={p.species for p in training}
        assert test.species not in seen and not any(p.forest==test.forest for p in training)
        for label,k in kernels(seen).items():
            b=fit(training,len(names),True,k)
            _,p=distribution(test,b)
            rows.append(dict(species=test.species,forest=test.forest,training_species=len(seen),
                             training_forests=len({g.forest for g in training}),model=label,log_loss=-test.obs@np.log(p)))
    pd.DataFrame(rows).to_csv(HERE/"trait_validation.csv",index=False,float_format="%.10g")
    return names,{label:fit(groups,len(names),True,k) for label,k in kernels(names).items()}
