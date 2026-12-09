"""Replay focal-pair-excluded fits using explicit conditional Brownian prediction."""
import numpy as np
import pandas as pd
from analysis import HERE, MAN, PAIR, donor_panel

records = pd.read_csv(HERE/"trait_fits.csv")
traits = pd.read_csv(PAIR/"pair_rank/vegetation/reported_traits.csv").merge(pd.read_csv(MAN/"mass_audit.csv"),on="species")
traits = traits.set_index("species")[["analysis_mass_g","aspect.ratio","peak.f"]].dropna()
tree = np.load(PAIR/"node_ages.npz")
names = list(tree["names"])
K = np.mean([1-age/age.max() for age in tree["ages_ma"]],axis=0)
don = donor_panel(pd.read_csv(PAIR/"field_inventory.csv"),set(traits.index)&set(names),5)
cols = dict(phylogeny=[],phy_mass=[0],plus_wing=[0,1],plus_voice=[0,2],plus_both=[0,1,2])
max_error = 0
for (a,b),fits in records.groupby(["a","b"]):
    train = don[~don.a.isin([a,b]) & ~don.b.isin([a,b])]
    species = sorted(set(train.a)|set(train.b))
    assert a not in species and b not in species
    idx = [names.index(s) for s in species]
    inv = np.linalg.inv(K[np.ix_(idx,idx)])
    cond = (K[names.index(b),idx]-K[names.index(a),idx]) @ inv
    indicators = (np.eye(len(idx))[[species.index(i) for i in train.b]]
                 -np.eye(len(idx))[[species.index(i) for i in train.a]])
    Z = np.log(traits.loc[species].to_numpy())
    scale = Z.std(axis=0)
    Xtrait = indicators @ Z / scale
    test = np.log(traits.loc[b]/traits.loc[a]).to_numpy()/scale
    counts = train.donor.value_counts().to_dict()
    weight = np.asarray([1/counts[s] for s in train.donor])
    for fit in fits.itertuples():
        ix = cols[fit.model]
        X = np.column_stack((Xtrait[:,ix],indicators))
        precision = np.eye(len(idx)+len(ix))
        precision[len(ix):,len(ix):] = inv
        beta = np.linalg.solve(X.T@(weight[:,None]*X)+fit.penalty*precision, X.T@(weight*train.delta))
        pred = np.r_[test[ix],cond] @ beta
        max_error = max(max_error,abs(pred-fit.pred))
assert max_error < 1e-7
print(f"Replayed {len(records)} excluded-dyad fits with conditional Brownian covariance; maximum error {max_error:.3g}.")
