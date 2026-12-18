"""Reproduce the directional comparison, diagnostics and held-forest check."""
import numpy as np
import pandas as pd

from study import X, KM, save, sign, audit, design, evaluate, reduce, summary
from sampler import draw

B = 19999
SEED = 20261218


def simulate_counts():
    n = X.N.to_numpy()
    k = draw(n,X.U,X.r,X.sp,B,SEED)
    return 100*k/(k+(n-k)*X.r.to_numpy())


def permute_means():
    # Every occurrence of a species in a given forest always receives the same permuted value.
    rng = np.random.default_rng(SEED+1)
    perm = np.zeros((B,len(X)))
    for _, group in X.groupby("sp"):
        forests = list(group.groupby("forest"))
        values = np.array([z.y.mean() for _,z in forests])
        pp = rng.permuted(np.tile(values,(B,1)),axis=1)
        assert np.allclose(np.sort(pp,axis=1),np.sort(values))
        for i,(_,z) in enumerate(forests):
            perm[:,z.index]=pp[:,i,None]
    return perm


def reference(spec, y, model):
    tab,C,D = spec
    w = tab.weight.to_numpy()
    obs = evaluate(spec)
    value = w @ obs.away_pp
    samples = []
    for i in range(0,len(y),500):
        Y = y[i:i+500]
        samples.extend(((Y @ C.T)*sign(Y @ D.T)) @ w)
    samples = np.array(samples)
    assert len(samples)==B
    lo = (1+(samples<=value+1e-10).sum())/(1+B)
    hi = (1+(samples>=value-1e-10).sum())/(1+B)
    return dict(model=model,observed_pp=value,B=B,mean_pp=samples.mean(),sd_pp=samples.std(ddof=1),
                q025=np.quantile(samples,.025),q975=np.quantile(samples,.975),
                p_away=hi,p_reverse=lo,p_two_tail=min(1,2*min(lo,hi)))


def decompose(z):
    # E[s*d] = E[s]*E[d] + cov(s,d) within each ordered pair.
    out=[]
    for (g,p,s,t),r in z.groupby(["genus","pair","focal","partner"]):
        f = r.groupby("joint")[["direction","y_joint","y_control","change_pp","away_pp"]].mean()
        assert f.index.nunique()==r.n_joint.iloc[0]
        assert np.isclose(f.y_control.std(),0)
        comp=f.direction.mean()*f.change_pp.mean()
        cov=((f.direction-f.direction.mean())*(f.change_pp-f.change_pp.mean())).mean()
        assert abs(comp+cov-f.away_pp.mean())<1e-10
        out.append(dict(genus=g,pair=p,focal=s,partner=t,joint_forests=len(f),control_forests=r.control.nunique(),
                        reference_positive=(f.direction>0).sum(),reference_negative=(f.direction<0).sum(),
                        mean_joint_pp=f.y_joint.mean(),mean_control_pp=f.y_control.mean(),
                        change_pp=f.change_pp.mean(),mean_sign=f.direction.mean(),product_pp=comp,
                        covariance_pp=cov,away_pp=f.away_pp.mean(),weight=r.weight.sum()))
    return pd.DataFrame(out)


def predict(z):
    # Estimand: mean over eligible forests for each named focal/partner combination.
    # Both groups have at least two forests BEFORE exclusion. Eligibility uses counts, not upper shares.
    o=[]
    for (g,p,s,t),r in z.groupby(["genus","pair","focal","partner"]):
        joint = r.groupby("joint").y_joint.mean().to_dict()
        solo = r.groupby("control").y_control.mean().to_dict()
        assert not (joint.keys() & solo.keys())
        assert min(len(joint),len(solo))>=2
        values={**joint,**solo}
        for f in sorted(values):
            train=sorted(set(values)-{f})
            same=[h for h in train if (h in joint)==(f in joint)]
            assert f not in train and same
            pred=np.mean([values[h] for h in train])
            context=np.mean([values[h] for h in same])
            near=sorted(train,key=lambda h:(KM.at[f,h],h))[:3]
            geo=np.mean([values[h] for h in near])
            obs=values[f]
            o.append(dict(genus=g,pair=p,focal=s,partner=t,forest=f,joint=(f in joint),n_train=len(train),
                          training="|".join(train),same_status="|".join(same),nearest="|".join(near),
                          observed_pp=obs,baseline_pp=pred,conditional_pp=context,nearest_pp=geo,
                          mse_base=(obs-pred)**2,mse_cond=(obs-context)**2,mse_near=(obs-geo)**2,
                          mae_base=abs(obs-pred),mae_cond=abs(obs-context),mae_near=abs(obs-geo),
                          weight=r.weight.sum()/len(values)))
    folds=pd.DataFrame(o)
    assert np.isclose(folds.weight.sum(),1)
    save(folds,"prediction_folds")
    def metrics(f):
        v={k:np.average(f[k],weights=f.weight) for k in ["mse_base","mse_cond","mse_near","mae_base","mae_cond","mae_near"]}
        v.update(n=len(f),weight=f.weight.sum(),gain_pct=100*(1-v["mse_cond"]/v["mse_base"]),
                 gain_vs_near_pct=100*(1-v["mse_cond"]/v["mse_near"]))
        return v
    rows=[dict(group="all",**metrics(folds))]
    for g,h in folds.groupby("genus"):
        rows.append(dict(group="genus",genus=g,**metrics(h)))
    for (s,t),h in folds.groupby(["focal","partner"]):
        rows.append(dict(group="direction",genus=h.genus.iloc[0],focal=s,partner=t,**metrics(h)))
    save(rows,"prediction")


def run():
    audit()
    spec=design()
    z=evaluate(spec)
    save(z,"comparisons")
    save(reduce(z,["genus","a","b"]),"pairs")
    save(reduce(z,["genus"]),"genera")
    sides=decompose(z)
    save(sides,"sides")
    print("Mean-sign product, covariance, total:",sides.weight @ sides[["product_pp","covariance_pp","away_pp"]])
    p=design(pooled=True)
    simulated,permuted=simulate_counts(),permute_means()
    nulls=[reference(spec,simulated,"fixed_preference"),
           reference(p,permuted,"species_forest_shuffle"),
           reference(design(cohort="diet"),simulated,"same_diet_fixed"),
           reference(design(cohort="diet",pooled=True),permuted,"same_diet_shuffle")]
    save(nulls,"reference")
    print(pd.DataFrame(nulls).round(4).to_string(index=False))
    scenarios = {
        "main":{}, "binary_only":{"mode":"binary"}, "threshold_only":{"mode":"threshold"},
        "veto_bdffp":{"mode":"cautious"}, "two_controls":{"replicate":True},
        "reciprocal":{"cohort":"reciprocal"}, "wing_available":{"cohort":"wing"},
        "wing_direction":{"orient":"wing"}, "wing_reciprocal":{"orient":"wing","cohort":"reciprocal"},
        "without_lituratus":{"cohort":"no_lituratus"}, "same_diet":{"cohort":"diet"},
        "within_1500km":{"local":True}, "common_anchors":{"anchor":True},
        "n10":{"cut":10}, "zero_screen":{"zero":True}, "quality_screen":{"clean":True},
        "forest_means":{"pooled":True},
    }
    combined=[]
    checks=[]
    for name,kwargs in scenarios.items():
        q=evaluate(design(**kwargs))
        checks.append(summary(name,q))
        if not q.empty:
            combined.append(reduce(q,["genus","a","b"]).assign(scenario=name))
            if name in ("common_anchors","within_1500km"):
                save(q,name)
            if name=="two_controls":
                predict(q)
    save(pd.concat(combined,ignore_index=True),"scenario_pairs")
    save(checks,"sensitivity")
    print(pd.DataFrame(checks).round(3).to_string(index=False))
    # Remove the forest before building the exposure, controls and the orientation data.
    checks=[]
    for f in sorted(X.forest.unique()):
        q=evaluate(design(omit=f))
        assert f not in set(q.control)|set(q.joint) and not q.donors.str.split("|",regex=False).apply(lambda r:f in r).any()
        checks.append(dict(unit="forest",**summary(f,q)))
    for g in sorted(z.genus.unique()):
        checks.append(dict(unit="genus",**summary(g,evaluate(design(genus_out=g)))))
    save(checks,"deletions")


if __name__=="__main__":
    run()
