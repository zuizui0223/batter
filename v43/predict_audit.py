"""Post hoc sample-size diagnostics for leave-one-forest-out prediction."""
import numpy as np
import pandas as pd
from itertools import combinations
from study import OUT, save

folds=pd.read_csv(OUT/"prediction_folds.csv")
# Error for the average of a uniform k-subset of n training forests, conditional
# on the actual held-out value. The expression includes the finite population correction.
for (s,t),h in folds.groupby(["focal","partner"]):
    assert h.forest.is_unique
    for i,r in h.iterrows():
        z=h[h.forest!=r.forest]
        equal=z[z.joint==r.joint]
        assert set(z.forest)==set(r.training.split("|")) and set(equal.forest)==set(r.same_status.split("|"))
        assert len(r.nearest.split("|"))==3 and set(r.nearest.split("|"))<=set(z.forest)
        n,k=len(z),len(equal)
        a=z.observed_pp.to_numpy()
        assert np.isclose(a.mean(),r.baseline_pp) and np.isclose(equal.observed_pp.mean(),r.conditional_pp)
        expected=(r.observed_pp-a.mean())**2+(1/k-1/n)*a.var(ddof=1)
        exact=np.mean([(r.observed_pp-np.mean(w))**2 for w in combinations(a,k)])
        assert np.isclose(expected,exact,atol=1e-8)
        folds.loc[i,"mse_random"]=expected
        folds.loc[i,"min_group"]=min(h.joint.sum(),(~h.joint).sum())

def score(label,h,weights):
    w=np.array(weights)/np.sum(weights)
    err=h.observed_pp.to_numpy()-h.baseline_pp.to_numpy()
    inc=h.conditional_pp.to_numpy()-h.baseline_pp.to_numpy()
    # Difference in MSE for a constant mixing fraction l is b*l + a*l**2.
    b=-2*w@(err*inc)
    a=w@(inc**2)
    base=w@h.mse_base
    cond=w@h.mse_cond
    assert abs(cond-base-b-a)<1e-6
    return dict(scenario=label,rows=len(h),unique_focal_forest=len(h[["focal","forest"]].drop_duplicates()),
                n_pairs=h.pair.nunique(),genera=h.genus.nunique(),mae_base=w@h.mae_base,
                mae_cond=w@h.mae_cond,mse_base=base,mse_cond=cond,mse_random=w@h.mse_random,
                linear=b,quadratic=a,loss_pct=100*(cond/base-1))

def balanced(h):
    return 1/(h.genus.nunique()*h.groupby("genus").pair.transform("nunique")*
              h.groupby("pair").focal.transform("nunique")*h.groupby(["pair","focal"]).forest.transform("size"))

assert np.allclose(folds.weight,balanced(folds))
res=[score("main",folds,folds.weight),score("each_forest",folds,1/folds.groupby("forest").forest.transform("size")),
     score("each_focal_forest",folds,1/folds.groupby(["focal","forest"]).forest.transform("size"))]
large=folds[folds.min_group>=3]
res.append(score("min_three",large,balanced(large)))
for g in sorted(folds.genus.unique()):
    h=folds[folds.genus!=g]
    res.append(score("omit_"+g,h,balanced(h)))
save(res,"predict_audit")
print("PASS: predictions and size-matched reference by direct enumeration")
