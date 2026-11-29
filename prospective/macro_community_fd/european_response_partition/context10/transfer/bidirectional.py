"""Score two independently fitted, matched ten-species directional transfers.

Run with OPENBLAS_NUM_THREADS=1 from the archive analysis directory after
restoring north/input/prepare.py inputs. Only aggregate data are saved.
"""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.special import expit


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "north/fit"))
from network import Model, input_data
from validate import dense

NBOOT = 9999
RIDGE = 0.1
MODELS = ["B1", "B2", "B2_R50_zero", "neutral"]
CONTRASTS = ["B2_minus_B1", "B2_minus_R50_zero", "B1_minus_neutral", "B2_minus_neutral"]


def balanced_weights(d, use):
    groups = d["gi"][use]
    blocks = d["block"][use]
    uniq, first, assigned, group_counts = np.unique(groups, return_index=True, return_inverse=True, return_counts=True)
    block_labels, groups_by_block, block_counts = np.unique(blocks[first], return_inverse=True, return_counts=True)
    assert np.array_equal(d["gb"][uniq], blocks[first])
    w = 1.0 / (len(block_labels) * block_counts[groups_by_block[assigned]] * group_counts[assigned])
    assert np.isclose(w.sum(), 1.)
    return w


def provider(d):
    return np.asarray(d["sources"])[d["gi"]]


def train_scales(d, use):
    ends = np.unique(np.r_[d["ca"][use], d["cb"][use]])
    return d["raw"][ends].std(axis=0)


def solve(X, w):
    X = np.ascontiguousarray(X)
    def objective(p):
        h = X @ p
        return (w @ np.logaddexp(0., -h) + RIDGE * (p @ p),
                X.T @ (-w * expit(-h)) + 2 * RIDGE * p)
    opt = minimize(objective, np.zeros(X.shape[1]), jac=True, method="L-BFGS-B",
                   options={"maxiter":400, "ftol":1e-12, "gtol":1e-7})
    if not opt.success:
        raise RuntimeError(opt.message)
    return opt.x


def fit_on_source(train, train_use, test, test_use, ids, az, validate=False):
    sd = train_scales(train, train_use)
    n = len(ids)
    w = balanced_weights(train, train_use)
    source_design = dense(train, ids, train_use, az, sd)
    target_design = dense(test, ids, test_use, az, sd)
    p1 = solve(source_design[:, :-n], w)
    p2 = solve(source_design, w)
    logit = np.column_stack((target_design[:, :-n] @ p1, target_design @ p2,
                              target_design[:, :-n] @ p2[:-n], np.zeros(len(target_design))))
    vals = -np.logaddexp(0., -logit)
    audit = {}
    if validate:
        ms = Model(train, ids, train_use, az, sd)
        mt = Model(test, ids, test_use, az, sd)
        sparse_w = ms.weights("block", np.ones(len(ms.block_ids)))
        _, ps, _ = ms.fit(sparse_w)
        expected = mt.X @ mt.features(ps).ravel()
        weight_err = float(np.max(np.abs(sparse_w - w)))
        pred_err = float(np.max(np.abs(expected-logit[:,1])))
        assert weight_err < 1e-14 and pred_err < 5e-7
        audit = {"sparse_weight_max_error": weight_err, "sparse_B2_target_logit_max_error": pred_err}
    return vals, audit


def differences(scores):
    return np.column_stack((scores[:,1]-scores[:,0], scores[:,1]-scores[:,2],
                            scores[:,0]-scores[:,3], scores[:,1]-scores[:,3]))


def represent(d,sel,ids):
    aa = np.searchsorted(ids,d["sa"][sel])
    bb = np.searchsorted(ids,d["sb"][sel])
    if len(np.unique(np.r_[aa,bb]))!=len(ids):
        return False
    graph = csr_matrix((np.ones(len(aa)),(aa,bb)),shape=(len(ids),len(ids)))
    return connected_components(graph, directed=False, return_labels=False)==1


def pair_keys(d, use):
    return set(zip(d["sa"][use], d["sb"][use]))


def evaluate(tag, train, tr, test, te, ids, az, seed):
    scores, audit = fit_on_source(train, tr, test, te, ids, az, validate=True)
    wt = balanced_weights(test, te)
    pt = wt @ scores
    change = differences(scores)
    delta = wt @ change
    grouping = pd.DataFrame(change, columns=CONTRASTS)
    grouping.insert(0, "block", test["block"][te])
    grouping.insert(1, "group", test["gi"][te])
    by_block = grouping.groupby(["block","group"]).mean().groupby("block").mean()
    group_error = float(np.max(np.abs(by_block.mean().to_numpy()-delta)))
    assert group_error < 1e-12
    audit["equal_block_group_mean_max_error"] = group_error
    boot = np.random.default_rng(seed).integers(len(by_block), size=(NBOOT,len(by_block)))
    lower, upper = np.quantile(by_block.to_numpy()[boot].mean(axis=1), [.025,.975],axis=0)
    positive = (by_block>0).sum(axis=0).to_numpy()
    dst_src = provider(test)
    target_loo = []
    for outcome_source in np.unique(dst_src[te]):
        keep = dst_src != outcome_source
        target_loo.append(balanced_weights(test,te & keep) @ change[keep[te]])
    src_src = provider(train)
    source_loo = []
    for fitted_source in np.unique(src_src[tr]):
        kept = tr & (src_src != fitted_source)
        if not represent(train,kept,ids):
            continue
        newscores, _ = fit_on_source(train,kept,test,te,ids,az)
        source_loo.append(wt @ differences(newscores))
    unseen = pair_keys(test,te) - pair_keys(train,tr)
    missing_in_train = np.array([(a,b) in unseen for a,b in zip(test["sa"][te],test["sb"][te])])
    info = {"direction":tag, "train_comparisons":int(tr.sum()), "test_comparisons":int(te.sum()),
            "train_groups":int(len(np.unique(train["gi"][tr]))),
            "test_groups":int(len(np.unique(test["gi"][te]))),
            "train_blocks":len(np.unique(train["block"][tr])), "test_blocks":len(by_block),
            "train_providers":len(np.unique(src_src[tr])), "test_providers":len(np.unique(dst_src[te])),
            "test_unique_endpoints":len(np.unique(np.r_[test["ca"][te],test["cb"][te]])),
            "test_eligible_species_pairs":len(pair_keys(test,te)),
            "test_species_pairs_not_direct_in_train":len(unseen),
            "test_comparisons_for_species_pairs_not_direct_in_train":int(missing_in_train.sum()),
            "weight_on_species_pairs_not_direct_in_train":float(wt[missing_in_train].sum()),
            "complete_connected_training_provider_omissions":len(source_loo),
            "scores":dict(zip(MODELS,pt.tolist())), "gain":{}}
    for k,label in enumerate(CONTRASTS):
        info["gain"][label] = {
            "estimate":float(delta[k]), "target_block_percentile_95":[float(lower[k]), float(upper[k])],
            "positive_blocks":int(positive[k]),
            "omit_one_test_provider_range":np.quantile(np.array(target_loo)[:,k],[0,1]).tolist(),
            "omit_one_supported_training_provider_range":np.quantile(np.array(source_loo)[:,k],[0,1]).tolist()}
    export = by_block.reset_index(drop=True)
    export.insert(0, "direction", tag)
    export.insert(1, "block_index", np.arange(len(export)))
    print(tag, info["gain"]["B2_minus_B1"], flush=True)
    return info, audit, export


def main():
    src, trait = input_data()
    a,b=src["A"],src["B"]
    old=sorted(src["ix"][s] for s in src["roster"])
    known=np.isin(b["sa"],old)&np.isin(b["sb"],old)
    ids=sorted(np.unique(np.r_[b["sa"][known],b["sb"][known]]))
    prior = np.ones(len(a["sa"]), dtype=bool)
    select = np.isin(a["sa"],ids) & np.isin(a["sb"],ids)
    assert len(ids)==10 and (select.sum(), known.sum())==(25849,47741)
    def wing(selected):
        v=trait.loc[[src["taxa"][i] for i in selected],"AR"].to_numpy()
        return (v-v.mean())/v.std()
    gold=json.loads((ROOT/"north/input/northern_transfer/report.json").read_text())["known_species_transfer"]["scores"]
    replay,_=fit_on_source(a,prior,b,known,old,wing(old))
    ref=balanced_weights(b,known)@replay[:,:2]
    check=float(np.max(abs(ref-np.array([gold["flex_base"],gold["flex_profile"]]))))
    assert check<1e-8
    report={"design_sha256":hashlib.sha256((HERE/"DESIGN.md").read_bytes()).hexdigest(),
            "draws":NBOOT,"historical_14_to_north_scores":ref.tolist(),"historical_score_max_error":check,
            "names":trait.loc[[src["taxa"][i] for i in ids],"species"].str.replace("_"," ").tolist()}
    tables=[]
    for args in [("Europe_to_north",a,select,b,known,2026112911),
                 ("North_to_Europe",b,known,a,select,2026112912)]:
        tag, train, tr, test, te, seed = args
        record, audit, blocks = evaluate(tag,train,tr,test,te,ids,wing(ids),seed)
        report[tag] = {**record, "validation":audit}
        tables.append(blocks)
    (HERE/"results.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    pd.concat(tables,ignore_index=True).to_csv(HERE/"block_scores.csv",index=False)


if __name__=="__main__":
    main()
