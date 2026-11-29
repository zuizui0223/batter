"""Post hoc support audit for the unexpectedly poor absolute reverse-transfer scores.

Identify the predictor with the largest target pair separation in training SDs.
Partition already-frozen scores by its training range. Do not fit, select or
score a replacement model. The subgroup contributions retain full-data weights.
"""
import json

import numpy as np
import pandas as pd

from bidirectional import HERE, NBOOT, balanced_weights, dense, input_data, provider, solve


def audit(label, train, tr, test, te, ids, wing, features):
    ends = np.unique(np.r_[train["ca"][tr], train["cb"][tr]])
    target_idx = np.unique(np.r_[test["ca"][te], test["cb"][te]])
    x, y = train["raw"][ends], test["raw"][target_idx]
    sd = x.std(axis=0)
    raw = test["raw"]
    c, d = test["ca"][te], test["cb"][te]
    dx = raw[c] - raw[d]
    standardized = np.divide(np.abs(dx), sd, where=sd>1e-12, out=np.zeros_like(dx))
    extreme = standardized.max(axis=0)
    j = int(extreme.argmax())
    outside = (raw < x.min(axis=0)) | (raw > x.max(axis=0))
    summary = pd.DataFrame({"direction":label,"feature":features,"source_sd":sd,"target_sd":y.std(axis=0),
                            "source_min":x.min(axis=0),"source_max":x.max(axis=0),"target_min":y.min(axis=0),
                            "target_max":y.max(axis=0),"target_cells_outside":outside[target_idx].sum(axis=0),
                            "max_abs_target_pair_delta_in_source_sd":extreme})
    a = dense(train, ids, tr, wing, sd)
    b = dense(test, ids, te, wing, sd)
    weight = balanced_weights(train,tr)
    n = len(ids)
    h1 = b[:,:-n] @ solve(a[:,:-n],weight)
    h2 = b @ solve(a,weight)
    scores = -np.logaddexp(0., -np.column_stack((h1,h2)))
    neutral = -np.log(2.)
    unknown = outside[c,j] | outside[d,j]
    w = balanced_weights(test,te)
    result = {"direction":label,"extreme_feature":features[j],"target_endpoints":len(target_idx),
              "target_endpoint_cells_outside_extreme_feature_range":int(outside[target_idx,j].sum()),
              "target_cells_outside_any_feature_range":int(outside[target_idx].any(axis=1).sum()),
              "target_cells_outside_any_baseline_range":int(outside[target_idx,:-1].any(axis=1).sum()),
              "subsets":{}}
    totals=np.zeros(3)
    for kind, m in [("both_endpoints_in_selected_feature_range",~unknown),("other",unknown)]:
        if not m.any():
            continue
        mass = w[m].sum()
        base,profile = w[m] @ scores[m] / mass
        contrib = w[m] @ (scores[m]-neutral)
        delta = w[m] @ (scores[m,1]-scores[m,0])
        result["subsets"][kind] = {"pairs":int(m.sum()),"target_weight":float(mass),
            "weighted_B1":float(base),"weighted_B2":float(profile),"B2_minus_B1":float(profile-base),
            "contribution_B1_minus_neutral":float(contrib[0]),"contribution_B2_minus_neutral":float(contrib[1]),
            "contribution_B2_minus_B1":float(delta)}
        totals += np.r_[contrib,delta]
    expected = json.loads((HERE/"results.json").read_text())[label]["gain"]
    assert np.allclose(totals,[expected[key]["estimate"] for key in
                               ("B1_minus_neutral","B2_minus_neutral","B2_minus_B1")],atol=1e-10)
    # Secondary descriptive prediction on the subset whose two endpoint cells
    # stay within the training endpoint ranges of all 13 measured predictors.
    # Retain pre-fitted scores; recompute block/group weights for this subset.
    covered = ~(outside[c].any(axis=1) | outside[d].any(axis=1))
    use = np.zeros_like(te)
    use[te] = covered
    result["all_features_within_source_ranges"] = {}
    if covered.any():
        score_diff = scores[covered,1] - scores[covered,0]
        group_table = pd.DataFrame({"block":test["block"][use], "group":test["gi"][use],
                                    "gain":score_diff})
        block_means = group_table.groupby(["block","group"]).gain.mean().groupby("block").mean().to_numpy()
        sw = balanced_weights(test,use)
        point = float(sw @ score_diff)
        assert np.isclose(point,block_means.mean())
        rng = np.random.default_rng(2026112913)
        draws = rng.choice(block_means,(NBOOT,len(block_means))).mean(axis=1)
        result["all_features_within_source_ranges"] = {
            "comparisons":int(covered.sum()), "full_target_weight":float(w[covered].sum()),
            "blocks":len(block_means), "groups":int(group_table.group.nunique()),
            "providers":len(np.unique(provider(test)[use])),
            "positive_blocks":int((block_means>0).sum()),
            "subset_balanced_scores":(sw @ scores[covered]).tolist(),
            "subset_B2_minus_B1":point, "subset_target_block_95":np.quantile(draws,[.025,.975]).tolist()}
    return summary,result


if __name__=="__main__":
    src,trait = input_data()
    a,b=src["A"],src["B"]
    orig = [src["ix"][k] for k in src["roster"]]
    keep=np.isin(b["sa"],orig)&np.isin(b["sb"],orig)
    ids=sorted(np.unique(np.r_[b["sa"][keep],b["sb"][keep]]))
    old=np.isin(a["sa"],ids)&np.isin(a["sb"],ids)
    ar=trait.loc[[src["taxa"][i] for i in ids],"AR"].to_numpy(float)
    wing=(ar-ar.mean())/ar.std()
    tables,results=[],[]
    for v in [("Europe_to_north",a,old,b,keep),("North_to_Europe",b,keep,a,old)]:
        t,r=audit(*v,ids,wing,src["features"])
        tables.append(t)
        results.append(r)
    pd.concat(tables).to_csv(HERE/"feature_support.csv",index=False)
    (HERE/"feature_support.json").write_text(json.dumps(results,indent=2, allow_nan=False)+"\n")
    print(json.dumps(results,indent=2))
