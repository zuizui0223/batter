"""Matched, animal-equal V5 height forecasts with and without measured phenotype."""
import argparse
import json
from pathlib import Path
import pickle

import numpy as np
import pandas as pd

from replay import HERE, code, GPS_DIR


def fit_predict(v5, X, d, train, test):
    w=v5.v1.wt(d["ids"][train])
    mu,sd,x=v5.v2.design_x(X[train],w)
    m=v5.v1.fit_t(x,d["y"][train],w)
    p=v5.v1.probs(m,np.clip((X[test]-mu)/sd,-4,4))
    return -np.log(np.maximum(p[np.arange(test.sum()),d["yb"][test]],1e-15))


def main(cache):
    v5=code(cache)
    with (cache/"V5_inputs.pkl").open("rb") as fp:
        d,C,F,ref=pickle.load(fp)
    receipt=json.loads((cache/GPS_DIR/"V5_ACC_CONDITIONAL_RECEIPT.json").read_text(encoding="utf8"))
    if "settings" not in receipt:
        raise KeyError("expanded V5 receipt lacks original held-out scores")
    archive=next(row["validation"] for row in receipt["settings"] if row["grain"]==2)
    ids=d["ids"]
    animal=ref.loc[ids]
    fa=np.log(animal.forearm_mm.to_numpy())
    mass=np.log(animal["animal-mass"].to_numpy())
    tag=np.log((animal["tag-mass"]/animal["animal-mass"]).to_numpy())
    X=d["X"][2]
    models={"T0":X, "T0_forearm_mass":np.column_stack([X,fa,mass]),
            "T0_forearm":np.column_stack([X,fa]),"T0_mass":np.column_stack([X,mass]),
            "T0_tag_fraction":np.column_stack([X,tag]),
            "T0_tag_fraction_forearm_mass":np.column_stack([X,tag,fa,mass])}
    tests=[]
    sites=[]
    for cohort,u in [("all_releases",ref.index),("moving_model",np.unique(ids)),("ACC_covered",np.unique(ids[C])),
                     ("eligible_periodic",np.unique(ids[F]))]:
        r=ref.loc[u]
        sites.append(dict(cohort=cohort,individuals=len(r),sites=r["study-site"].nunique(),female=r["animal-sex"].eq("f").sum(),
                          mass_min_g=r["animal-mass"].min(),mass_max_g=r["animal-mass"].max(),
                          forearm_min_mm=r.forearm_mm.min(),forearm_max_mm=r.forearm_mm.max(),
                          forearm_mass_r=r.forearm_mm.corr(r["animal-mass"]),forearm_mass_log_r=np.log(r.forearm_mm).corr(np.log(r["animal-mass"]))))
    folds=[]
    for split,groups in v5.v2.folds_for(d).items():
        if split not in ["individual","joint"]:
            continue
        held=[]
        for fold,(train,test) in enumerate(groups):
            tf=train&F
            u=set(ids[tf])
            same=np.isin(ids,list(u))
            test=test&F
            if tf.sum()<50 or len(u)<5 or test.sum()<10:
                continue
            assert not set(ids[test])&set(ids[train])
            for group, mask in [("C",train&same&C),("F",tf)]:
                raw=pd.DataFrame({label:fit_predict(v5,x,d,mask,test) for label,x in models.items()})
                raw["individual"]=ids[test]
                raw["row_id"]=np.flatnonzero(test)
                raw["group"]=group
                held.append(raw)
                folds.append(dict(split=split,fold=fold,training=group,n_train=int(mask.sum()),
                                  animals_train=len(set(ids[mask])),n_test=int(test.sum()),animals_test=len(set(ids[test]))))
        scored=pd.concat(held,ignore_index=True)
        assert not scored.duplicated(["group","row_id"]).any()
        for group,sub in scored.groupby("group"):
            avg=sub.groupby("individual")[list(models)].mean()
            old=archive[split]
            assert len(sub)==old["pairs"] and len(avg)==old["individuals"]
            replay_error=abs(avg.T0.mean()-old["vertical_loss"][group+"_T0"])
            assert replay_error<1e-5,(group,split,replay_error)
            rng=np.random.default_rng(20261203)
            draws=rng.integers(len(avg),size=(1999,len(avg)))
            for model in list(models)[1:]:
                control="T0_tag_fraction" if model=="T0_tag_fraction_forearm_mass" else "T0"
                gain=(avg[control]-avg[model]).to_numpy()
                low,high=np.quantile(gain[draws].mean(axis=1),[.025,.975])
                tests.append(dict(split=split,training=group,model=model,comparison=control,
                                  individuals=len(avg),intervals=len(sub),control_vertical_loss=avg[control].mean(),
                                  model_vertical_loss=avg[model].mean(),gain=gain.mean(),gain_lo=low,
                                  gain_hi=high,individuals_improved=int((gain>0).sum()),baseline_replay_error=replay_error))
    for records,file in [(tests,"morphology_forecasts.csv"),(sites,"individual_coverage.csv"),(folds,"held_folds.csv")]:
        pd.DataFrame(records).to_csv(HERE/file,index=False,float_format="%.10g",lineterminator="\n")
    print(pd.DataFrame(tests).query("model=='T0_forearm_mass'").to_string(index=False))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("cache",type=Path)
    main(ap.parse_args().cache.resolve())
