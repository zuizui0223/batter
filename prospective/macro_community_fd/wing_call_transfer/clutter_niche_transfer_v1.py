"""Frozen clutter-proxy replay, stage A. No northern or independent scores.
Run from the repository root after checking out the pinned prior tree in prior/.
The original replay must finish and match all legacy scores before new fitting.
"""
import json
import math
import pathlib
import runpy
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize

ROOT = pathlib.Path("prior/prospective/gedi_trait_macro_sdm")
OUT = pathlib.Path("clutter_niche_transfer")
OUT.mkdir(exist_ok=True)
REPORT = OUT / "report.json"
report = {
    "status": "START", "protocol_commit": "470be7df58d2136c17f249713171d720af0ef4e7",
    "prior_commit": "bca6a2e68cdea296899ddbff10752e985e200c8b",
    "stage_A": "NOT_RUN", "stage_B": "NOT_RUN", "stage_C": "NOT_RUN",
    "estimand": "conditional recorded species-label sorting; exploratory archival replay",
    "limits": ["Not occupancy, flight height, or direct clearance.",
               "No independent northern validation; no measured calibrated north PAVD admitted.",
               "Grid-average absolute PAVD transformation is not physical free-air volume.",
               "Conditional block bootstrap is descriptive, not a population confidence interval."]}
def save():
    REPORT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
def require(condition, message):
    if not condition:
        raise RuntimeError(message)
def close(a, b, label):
    require(bool(np.allclose(a, b, atol=1e-7, rtol=0)), "legacy score mismatch: " + label)
def obstruction(density):
    density = np.asarray(density, dtype=float)
    require(density.ndim == 2 and density.shape[1] == 6, "need six native 5-m absolute PAVD bins")
    valid = np.isfinite(density).all(axis=1) & (density >= 0).all(axis=1)
    out = np.full((len(density), 2), np.nan)
    q = np.exp(-5.0 * density[valid])
    out[valid, 0] = q.mean(axis=1)
    out[valid, 1] = q[:, 2:].mean(axis=1) - q[:, :2].mean(axis=1)
    require(bool(((out[valid, 0] >= 0) & (out[valid, 0] <= 1)).all()), "Q outside range")
    require(bool((np.abs(out[valid, 1]) <= 1).all()), "D outside range")
    return out, valid
def self_test():
    d = np.array([[0]*6, [.2]*6, [.4,.4,0,0,0,0],
                  [0,0,.4,.4,.4,.4], [np.nan,0,0,0,0,0],
                  [-.1,0,0,0,0,0]])
    x, v = obstruction(d)
    require(v.tolist() == [True,True,True,True,False,False], "invalid density handling")
    require(np.allclose(x[0], [1.,0.]), "zero profile")
    require(np.allclose(x[1], [np.exp(-1),0.]), "uniform profile")
    require(x[2,1] > 0 and x[3,1] < 0, "orientation")
    require(np.isnan(x[4:]).all(), "missing values must remain invalid")
    print("CLUTTER_SELF_TEST_OK", flush=True)
def main():
    self_test()
    save()
    # This executes the unchanged archived script, including its input hashes,
    # original pair draw, spatial replay, strict split gates and baseline models.
    old = runpy.run_path(str(ROOT / "gedi_strict_source_block_v1.py"))
    prior = json.loads((ROOT / "GEDI_STRICT_SOURCE_BLOCK_RECEIPT_V1.json").read_text())
    spatial_prior = json.loads((ROOT / "GEDI_AUTHENTICATED_MEASURED_RECEIPT_V1.json").read_text())
    old_report = old["report"]
    require(old_report["status"] == "COMPLETE_DESCRIPTIVE_ONLY", "prior replay did not complete")
    require((old_report["eligible_cells"], old_report["matched_pairs"], old_report["blocks"], old_report["taxa"]) == (1587,28284,48,14), "old spatial support")
    require(old_report["strict_admitted_splits"] == prior["strict_admitted_splits"] == 13, "strict intersection count")
    require(old_report["strict_support_omitted"] == prior["omitted"], "strict support omissions changed")
    for k in ["comparisons","blocks","providers","taxa"]:
        require(old_report["strict"][k] == prior["strict"][k], "strict support "+k)
    require(tuple(old_report["strict"][k] for k in ["comparisons","blocks","providers","taxa"]) == (20327,44,28,14), "strict counts")
    for n, value in prior["strict"]["scores"].items():
        close(old_report["strict"]["scores"][n], value, "strict "+n)
    for n, value in spatial_prior["scores"].items():
        close(old_report["spatial"]["scores"][n], value, "spatial "+n)
    for v in prior["contrasts"]:
        current = old_report["strict"]["contrasts"][v["contrast"]]
        close(current["intersection_gains"], v["intersection_gains"], v["contrast"])
        close(current["gain"], v["gain"], v["contrast"]+" aggregate")
    report.update(status="LEGACY_REPLAY_OK", replay={"spatial":old_report["spatial"]["scores"],
                  "strict":old_report["strict"]["scores"],"strict_intersections":13,
                  "strict_comparisons":20327,"strict_blocks":44,"strict_providers":28,
                  "spatial_comparisons":28284,"spatial_blocks":48,
                  "grid_sha256":spatial_prior["grid"]["output_sha256"]})
    save()
    # Same support; no additional complete-case selection permitted.
    ct, K = old["ct"], old["K"]
    v = pd.read_csv("gedi_grid/cell_gedi_profiles.csv.gz")
    bins = [f"pavd-{z}-{z+5}" for z in range(0,30,5)]
    require(set(bins).issubset(v.columns), "native absolute PAVD bins absent")
    profiles = ct[K].merge(v[K+bins], on=K, how="left", validate="one_to_one")
    require(profiles[K].equals(ct[K]), "cell order changed")
    x, valid_q = obstruction(profiles[bins].to_numpy(float))
    valid = old["valid"].to_numpy(bool)
    require(bool(valid_q[valid].all()), "new proxy incomplete on frozen cells")
    report["proxy"] = {"window_m":[0,30],"layer_m":5,"source_columns":bins,
                       "valid_frozen_cells":int(valid.sum()),
                       "Q_range":[float(x[valid,0].min()),float(x[valid,0].max())],
                       "D_range":[float(x[valid,1].min()),float(x[valid,1].max())]}
    save()
    raw, ca, cb, A, D, trait = [old[k] for k in ["raw","ca","cb","A","D","trait"]]
    block, fold, sf, src = [old[k] for k in ["block","fold","sf","src"]]
    mask, weights, objective, nsp = [old[k] for k in ["mask","weights","objective","nsp"]]
    names = old["names"] + ["TLG+Q+D"]
    def fit(tr, te):
        require(not np.any(tr & te), "train/test rows overlap")
        require(not (set(block[tr]) & set(block[te])), "train/test blocks overlap")
        used = np.unique(np.r_[ca[tr], cb[tr]])
        def delta(arr):
            mu = arr[used].mean(0); sd = arr[used].std(0)
            zero = sd <= 1e-12; sd[zero] = 1
            standardized = (arr - mu) / sd; standardized[:,zero] = 0
            return standardized[ca] - standardized[cb]
        b = delta(raw)[:,:-2]
        Y = np.column_stack([(D[:,:,None]*b[:,None,:]).reshape(len(b),-1),trait[:,None]*b])
        qd = delta(x)
        design = np.column_stack([Y, A*qd[:,0,None], A*qd[:,1,None]])
        require(design.shape[1] == Y.shape[1]+2*nsp, "matched predictor dimension")
        xt = np.ascontiguousarray(design[tr]); xe = np.ascontiguousarray(design[te])
        require(np.isfinite(xt).all() and np.isfinite(xe).all(), "nonfinite design")
        w = weights(tr)
        sol = minimize(objective,np.zeros(xt.shape[1]),args=(xt,w),jac=True,
                       method="L-BFGS-B",options={"maxiter":400,"ftol":1e-12,"gtol":1e-7})
        require(bool(sol.success), "C optimizer failed")
        return -np.logaddexp(0,-xe@sol.x), int(sol.nit)
    def replay_design(kind, legacy_scores, splits):
        cs = np.full(len(mask), np.nan)
        rows = []
        for split in splits:
            label = split["fold"]
            if kind == "spatial":
                k = label-1
                tr, te = mask & (fold!=k), mask & (fold==k)
            else:
                k,h = (int(i[-1])-1 for i in label.split("_"))
                tr, te = mask & (fold!=k) & (sf!=h), mask & (fold==k) & (sf==h)
                require(not (set(src[tr]) & set(src[te])), "train/test sources overlap")
                require(int(te.sum())==split["test_pairs"],"strict test counts changed")
            require(not np.isfinite(cs[te]).any(), "duplicate prediction")
            sc, nit = fit(tr,te)
            cs[te] = sc
            w = weights(te)
            for j,n in enumerate(names[:-1]):
                close(float(w@legacy_scores[te,j]), split["scores"][n], str(label)+n)
            rows.append({"fold":label,"scores":{**split["scores"],names[-1]:float(w@sc)},
                         "train_pairs":int(tr.sum()),"test_pairs":int(te.sum()),"iterations":nit})
            print("CLUTTER_SPLIT",kind,label,flush=True)
        usable = np.isfinite(legacy_scores).all(1)
        require(np.array_equal(np.isfinite(cs),usable), "score support differs")
        sc = np.column_stack([legacy_scores,cs])
        w = weights(usable)
        bw = np.bincount(block[usable],weights=w,minlength=len(old["blocks"]))
        bb = np.flatnonzero(bw>0)
        bs = np.column_stack([np.bincount(block[usable],weights=w*sc[usable,j],
                            minlength=len(bw)) for j in range(len(names))])[bb]/bw[bb,None]
        close(bs.mean(0),w@sc[usable],"block-weight consistency")
        boot = np.random.default_rng(20261201).integers(0,len(bb),size=(10000,len(bb)))
        contrasts = {}
        for n in ["TLG+R50+PAVD","TLG","neutral"]:
            dd = bs[:,-1]-bs[:,names.index(n)]
            fg = [r["scores"][names[-1]]-r["scores"][n] for r in rows]
            omit = (dd.sum()-dd)/(len(dd)-1)
            contrasts["C minus "+n] = {"gain":float(dd.mean()),"positive_blocks":int((dd>0).sum()),
                "positive_splits":int(sum(a>0 for a in fg)), "split_gains":fg,
                "conditional_block_bootstrap_95":np.quantile(dd[boot].mean(1),[.025,.975]).tolist(),
                "delete_one_block_range":[float(omit.min()),float(omit.max())],
                "block_gains":dd.tolist()}
        return {"scores":dict(zip(names,map(float,bs.mean(0)))),"comparisons":int(usable.sum()),
                "blocks":len(bb),"providers":int(np.unique(src[usable]).size),
                "splits":rows,"contrasts":contrasts}
    report["spatial"] = replay_design("spatial",old["spatial"],old["spfold"])
    save()
    report["strict"] = replay_design("strict",old["strict"],old["splits"])
    c = report["strict"]["contrasts"]; h = c["C minus TLG+R50+PAVD"]
    gates = {"C_gt_H":h["gain"]>0,"C_gt_B":c["C minus TLG"]["gain"]>0,
             "C_gt_neutral":c["C minus neutral"]["gain"]>0,
             "positive_blocks":h["positive_blocks"]>=math.ceil(.6*44),
             "positive_intersections":h["positive_splits"]>=math.ceil(.8*13),
             "conditional_bootstrap_lower_positive":h["conditional_block_bootstrap_95"][0]>0,
             "delete_one_block_positive":h["delete_one_block_range"][0]>0}
    report.update(status="COMPLETE_EXPLORATORY",stage_A="PASS" if all(gates.values()) else "FAIL",gates=gates)
    save()
    print("CLUTTER_DECISION="+json.dumps({"stage_A":report["stage_A"],"gates":gates,
          "spatial_scores":report["spatial"]["scores"],"strict_scores":report["strict"]["scores"],
          "strict_primary":{k:v for k,v in h.items() if k not in ["block_gains"]}},allow_nan=False),flush=True)
if __name__ == "__main__":
    if "--self-test" in sys.argv:
        self_test()
    else:
        try:
            main()
        except BaseException as exc:
            report.update(status="STOP",stage_A="SOURCE_STOP" if report["status"]=="START" else "NOT_RUN",
                          error=type(exc).__name__+": "+str(exc))
            save()
            raise
