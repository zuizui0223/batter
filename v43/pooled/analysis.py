"""Evaluate all scenarios with paired folds. Run from this directory."""
import numpy as np
import pandas as pd
from model import OUT, write, dataset, errors, summarize, predict, nested, rank_pairs


def matched_controls(blocks,main,B=4999):
    """Outcome-blind composition benchmark. Conditional on all observed detections.

    For each focal species replace its variable congener columns without replacement
    by variable non-congener columns of nearest mean detection frequency. Break ties
    at random. Re-use the same columns for every holdout of that focal species.
    """
    rng=np.random.default_rng(20261218)
    total=np.zeros(B)
    audit=[]
    for b in blocks:
        n=len(b.sites)
        w=main.loc[main.species==b.name].set_index("forest").loc[b.sites].weight.to_numpy()
        variable=np.ptp(b.design,axis=0)>1e-12
        target=np.flatnonzero(variable & b.congeneric)
        pool=np.flatnonzero(variable & ~b.congeneric)
        assert len(pool)>=len(target)
        means=b.design.mean(axis=0)
        selected=[]
        gaps=[]
        used=np.zeros((B,len(pool)),bool)
        for j in target:
            dist=np.abs(means[j]-means[pool])
            cost=np.where(used,np.inf,dist[None,:])
            eligible=cost<=cost.min(axis=1,keepdims=True)+1e-12
            k=np.argmax(np.where(eligible,rng.random(eligible.shape),-1.),axis=1)
            used[np.arange(B),k]=True
            selected.append(pool[k])
            gaps.append(dist[k])
        assert np.all(used.sum(axis=1)==len(target))
        audit.append(dict(species=b.name,variable_partners=len(target),available=len(pool),
                          mean_abs_frequency_gap=np.mean(gaps) if gaps else np.nan,
                          max_abs_frequency_gap=np.max(gaps) if gaps else np.nan))
        if not selected:
            yh=(b.response.sum()-b.response)/(n-1)
            total+=w@abs(b.response-yh)
            continue
        Z=b.design[:,np.array(selected)].transpose(2,0,1)
        # Exact linear smoother identity for leave-one-out ridge, with intercept.
        Z=Z-Z.mean(axis=1,keepdims=True)
        gram=Z.transpose(0,2,1)@Z+2*np.eye(len(target))
        H=Z@np.linalg.solve(gram,Z.transpose(0,2,1))+1/n
        den=1-np.diagonal(H,axis1=1,axis2=2)
        assert (den>0).all()
        predictions=np.clip(b.response-(b.response-H@b.response)/den,0,100)
        total+=abs(predictions-b.response)@w
        # Check first draw against direct fits on training rows only.
        for i in range(n):
            tr=np.arange(n)!=i
            F=Z[0,tr]
            y=b.response[tr]
            C=F-F.mean(axis=0)
            coef=np.linalg.solve(C.T@C+2*np.eye(C.shape[1]), C.T@(y-y.mean()))
            assert np.isclose(predictions[0,i],np.clip(y.mean()+(Z[0,i]-F.mean(axis=0))@coef,0,100))
    obs=main.weight@main.mae_pred
    base=main.weight@main.mae_base
    write(audit,"match_quality")
    write([dict(B=B,observed_mae=obs,baseline_mae=base,mean=total.mean(),q025=np.quantile(total,.025),
                median=np.median(total),q975=np.quantile(total,.975),
                fraction_as_good_as_congeners=(total<=obs+1e-9).mean(),
                fraction_as_good_as_history=(total<=base+1e-9).mean())],"matched_controls")


def diagnostic(main):
    for unit in ["species","forest","genus"]:
        rows=[]
        for label,h in main.groupby(unit):
            z=h[["mae_base","mae_pred","change","mse_base","mse_pred"]].mean().to_dict()
            rows.append({unit:label,"cases":len(h),"n_active":int((h.active>0).sum()),
                         "both_present":int(h.any_record.sum()),**z})
        write(rows,unit)
    # The primary score is the simple mean of held-out forest losses.
    diff=main.groupby("forest").change.mean().to_numpy()
    draws=np.random.default_rng(20261219).choice(diff,(19999,len(diff)),replace=True).mean(axis=1)
    write([dict(draws=len(draws),change=diff.mean(),q025=np.quantile(draws,.025),
                q975=np.quantile(draws,.975))],"forest_resampling")


def main():
    blocks=dataset()
    p=errors(predict(blocks,details=True))
    p["weight"]=1/(p.forest.nunique()*p.groupby("forest").species.transform("size"))
    assert np.isclose(p.weight.sum(),1)
    assert len(p)==148 and p.n_panels.sum()==165 and p.n_captures.sum()==7804
    write(p,"forecasts")
    diagnostic(p)
    paired,stats=rank_pairs(blocks,p)
    write(stats,"order")
    write(paired,"order_pairs")
    print(pd.DataFrame(stats).to_string(index=False))
    outcomes=[summarize(p,"main"),summarize(p,"species_equal","species"),
              summarize(p[p.active>0],"training_varies")]
    for tag,kw in [("partner2",dict(partner_min=2)),("partner5",dict(partner_min=5)),
                   ("registered",dict(harmonize=False)),("raw_names_legacy",dict(harmonize=False,allow_legacy=True)),
                   ("focal10",dict(focal_min=10)),("four_sites",dict(n_min=4)),
                   ("five_sites",dict(n_min=5)),("no_unverified_zero",dict(drop_zero=True))]:
        outcomes.append(summarize(predict(dataset(**kw)),tag))
    for tag,kw in [("geography_survey",dict(background=True)),("buffer500",dict(buffer=500)),
                   ("buffer1500",dict(buffer=1500)),("any",dict(kind="any")),
                   ("richness",dict(kind="richness")),("penalty1",dict(penalty=1)),("penalty4",dict(penalty=4))]:
        q=predict(blocks,**kw)
        outcomes.append(summarize(q,tag))
        if tag=="geography_survey":
            write(q,"background")
    chosen,trace=nested(blocks)
    assert len(chosen)==len(p)
    outcomes.append(summarize(chosen,"nested"))
    write(trace,"tuning")
    write(chosen,"nested_predictions")
    write(outcomes,"scores")
    print(pd.DataFrame(outcomes)[["scenario","sites","species","rows","improved","mae_base","mae_pred","change"]].round(4).to_string(index=False))
    deletions=[]
    for kind in ["forest","genus"]:
        for key in sorted(p[kind].unique()):
            d=dataset(omit=key) if kind=="forest" else dataset(exclude=key)
            z=predict(d,details=True)
            assert key not in set(z[kind])
            if kind=="forest":
                assert not any(key in s.split("|") for s in z.train)
            deletions.append(dict(omitted=kind,**summarize(z,key)))
    write(deletions,"deletions")
    matched_controls(blocks,p)
    print("Matched control summary",pd.read_csv(OUT/"matched_controls.csv").to_dict(orient="records"))


if __name__=="__main__":
    main()
