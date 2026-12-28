"""Predict external source-height order, excluding each focal pair from all training."""
import numpy as np
import pandas as pd

from analysis import HERE, MAN, PAIR, ID, credit, donor_panel, write, weights

MODELS = {"phylogeny":[], "phy_mass":[0], "plus_wing":[0,1], "plus_voice":[0,2], "plus_both":[0,1,2]}
COLS = ["analysis_mass_g","aspect.ratio","peak.f"]


def fit():
    t = pd.read_csv(PAIR/"pair_rank/vegetation/reported_traits.csv").merge(
        pd.read_csv(MAN/"mass_audit.csv")[["species","analysis_mass_g"]],on="species",validate="one_to_one")
    t = t.set_index("species")[COLS].dropna()
    t = t[(t>0).all(axis=1)]
    z = np.load(PAIR/"node_ages.npz")
    full_names = list(z["names"])
    donors = donor_panel(pd.read_csv(PAIR/"field_inventory.csv"), set(t.index)&set(full_names), 5)
    names = sorted(set(donors.a)|set(donors.b))
    idx = [full_names.index(n) for n in names]
    ages = z["ages_ma"]
    assert all(np.allclose(np.diag(a),0) and np.allclose(a,a.T) for a in ages)
    K = np.mean([1-a[np.ix_(idx,idx)]/a.max() for a in ages],axis=0)
    L = np.linalg.cholesky(K)
    log_t = np.log(t.loc[names].to_numpy())
    da, db = [np.array([names.index(n) for n in donors[k]]) for k in ID]
    target = pd.read_csv(HERE/"pair_scores.csv")
    eligible = target[target.a.isin(names)&target.b.isin(names)].copy()
    guild = pd.read_csv(MAN/"traits.csv").set_index("species").guild
    eligible["same_guild"] = eligible.a.map(guild).eq(eligible.b.map(guild)) & eligible.a.map(guild).notna()
    strategy_cols = ["foraging_stratum","dphy_plant","dphy_vertebrate","dphy_invertebrate"]
    strategy = pd.read_csv(MAN/"global_strategy_layers/field_match.csv")[["species"]+strategy_cols].dropna().drop_duplicates()
    assert strategy.species.is_unique
    strategy = {r[0]:tuple(r[1:]) for r in strategy.itertuples(index=False,name=None)}
    eligible["same_strategy"] = [a in strategy and strategy[a]==strategy.get(b) for a,b in eligible[ID].itertuples(index=False)]
    mass = t["analysis_mass_g"]
    eligible["mass_ratio"] = [max(mass[a],mass[b])/min(mass[a],mass[b]) for a,b in eligible[ID].itertuples(index=False)]
    write(eligible[["forest","a","b","same_strategy","mass_ratio"]].drop_duplicates(),"next_target_coverage")
    fits = []
    for a,b in eligible[ID].drop_duplicates().itertuples(index=False):
        keep = ~donors.a.isin([a,b]) & ~donors.b.isin([a,b])
        train = donors[keep]
        active = sorted(set(train.a)|set(train.b))
        assert a not in active and b not in active
        i,j = names.index(a),names.index(b)
        ta,tb = da[keep],db[keep]
        # The trait intercept and mean cancel in pair differences.
        scales = log_t[[names.index(s) for s in active]].std(axis=0)
        traits = (log_t[tb]-log_t[ta])/scales
        focal = (log_t[j]-log_t[i])/scales
        y = train.delta.to_numpy()
        weight = 1/train.groupby("donor").a.transform("size").to_numpy()
        assert np.isclose(weight.sum(),train.donor.nunique())
        for model, cols in MODELS.items():
            X = np.column_stack([traits[:,cols], L[tb]-L[ta]])
            x = np.r_[focal[cols],L[j]-L[i]]
            gram = X.T @ (weight[:,None]*X)
            rhs = X.T @ (weight*y)
            for penalty in (.3,1.,3.):
                beta = np.linalg.solve(gram+np.eye(len(x))*penalty,rhs)
                fits.append(dict(a=a,b=b,model=model,penalty=penalty,pred=float(x@beta),
                                 train_species=len(active),train_pairs=len(train[ID].drop_duplicates()),train_forests=train.donor.nunique()))
    fits = pd.DataFrame(fits)
    write(fits,"trait_fits")
    forecasts = eligible.merge(fits,on=ID,validate="many_to_many")
    out = []
    for (model,penalty),r in forecasts.groupby(["model","penalty"]):
        for subset,g in [("all",r),("fruit",r[r.fruit]),("same_guild",r[r.same_guild]),("same_strategy",r[r.same_strategy])]:
            for site,h in g.groupby("forest"):
                w = weights(h)
                out.append(dict(model=model,penalty=penalty,subset=subset,forest=site,species=len(set(h.a)|set(h.b)),
                                dyads=len(h[ID].drop_duplicates()),pair_seasons=len(h),agreement=w@credit(h.pred,h.food_delta),
                                mass_order=w@credit(h.mass_delta,h.food_delta),
                                capture_order=w@credit(h.donor_delta,h.food_delta),
                                observed_ties=int((abs(h.food_delta)<=1).sum()),pred_ties=int((abs(h.pred)<1e-12).sum())))
    return pd.DataFrame(out)


if __name__=="__main__":
    out = fit()
    write(out,"trait_summary")
    print(out.query("penalty==1 and subset=='all'")[["model","forest","species","dyads","agreement","mass_order"]].to_string(index=False))
