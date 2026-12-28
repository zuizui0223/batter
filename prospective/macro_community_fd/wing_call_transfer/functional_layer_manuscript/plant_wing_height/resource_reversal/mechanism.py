"""Exact attainable rank directions under the measured four-genus, fixed-stratum resource model."""
from itertools import combinations

import numpy as np
import pandas as pd

from matched_forests import FOCAL, HERE

GENERA = ["cecropia","ficus","vismia","piper"]
ORDER = ["cecropia_vismia","cecropia_piper","ficus_vismia","ficus_piper"]


def cross_products(a,b):
    return (a[..., :2, None]*b[..., None, 2:] - b[..., :2, None]*a[..., None, 2:]).reshape(*a.shape[:-1],4)


def main():
    diet = pd.read_csv(HERE/"salto_diet_genus.csv").set_index("species")
    tf = pd.read_csv(HERE/"amana_genus_supply.csv").query("habitat=='tf' and transect=='matrix'").set_index("genus")
    high = tf.loc[GENERA[:2],"mean_fruiting_plants"].to_numpy()
    paired = pd.read_csv(HERE/"amana_direction_checks.csv")
    pairs = sorted(set(paired[["a","b"]].itertuples(index=False,name=None)) | {tuple(FOCAL)})
    rng = np.random.default_rng(1041206)
    # Positive normalizing constants cancel in every comparison. Gamma draws therefore
    # give exactly the signs obtained with a conditional Dirichlet diet model.
    draws = {s:rng.gamma(diet.loc[s,GENERA].to_numpy(dtype=float)+.5,size=(50000,4))
             for s in sorted(set(sum((list(p) for p in pairs),[])))}
    rows = []
    for a,b in pairs:
        coef = cross_products(diet.loc[a,GENERA].to_numpy(float),diet.loc[b,GENERA].to_numpy(float))
        samples = cross_products(draws[a],draws[b])
        # At fixed upper-layer composition, D(V,P)=cV*V+cP*P. Boundary at V/P=-cP/cV.
        c_v,c_p = high@coef.reshape(2,2)
        both = min(coef)<0<max(coef)
        row = dict(a=a,b=b,ranking="switch_possible" if both else
                   ("a_above" if max(coef)>0 else "b_above" if min(coef)<0 else "tie"),
                   posterior_switch_possible=((samples.min(axis=1)<0)&(samples.max(axis=1)>0)).mean(),
                   posterior_a_dominates=(samples.min(axis=1)>0).mean(),
                   posterior_b_dominates=(samples.max(axis=1)<0).mean(),
                   vismia_per_piper_boundary_at_TF_upper=(-c_p/c_v if c_v*c_p<0 else np.nan))
        row.update(dict(zip(ORDER,coef)))
        rows.append(row)
    pd.DataFrame(rows).to_csv(HERE/"resource_rank_bounds.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    main()
