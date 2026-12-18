"""Precision and decomposition of preselected opposed rank forecasts.

Run from this directory, or pass /path/to/v43/reversals. Results are
written to results/precision.csv beside this script. Each posterior sample
shares a capture probability across all comparisons of a species in a panel.
This is a conditional count-precision diagnostic, not a selection-adjusted
test or a model of habitat, detection, independent individuals, or causation.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HOME = Path(__file__).resolve().parent
DRAWS = 40000
SEED = 2026121811


def intervals(name, samples):
    a,b,c=np.quantile(samples,[.025,.5,.975])
    return {name+"_lo":a, name+"_median":b, name+"_hi":c}


def audit(folder):
    src=folder.parent/"wing_distance"
    sys.path.insert(0,str(src))
    from records import records,panels
    x=records()
    raw=panels(x)
    pred=pd.read_csv(src/"results/forecasts.csv").query("directions=='opposed'")
    keys=["a","b","target"]
    assert not pred.duplicated(keys).any() and len(pred)==162
    assert x.index.equals(pd.RangeIndex(len(x))) and not x.duplicated(["name","panel"]).any()
    assert (x.r>0).all() and (x.U+x.L==x.n).all()
    rng=np.random.default_rng(SEED)
    # Raw share has a Jeffreys prior for each species x panel binomial.
    p=rng.beta(x.U.to_numpy()[:,None]+.5,x.L.to_numpy()[:,None]+.5,size=(len(x),DRAWS))
    r=x.r.to_numpy()[:,None]
    y=100*p/(p+r*(1-p))
    del p
    assert np.isfinite(y).all() and y.min()>0 and y.max()<=100
    # Column 0 contains observed percentages. Others are Monte Carlo draws.
    y=np.column_stack((x.y.to_numpy(),y))
    n=x.n.to_numpy(dtype=int)
    flags=x.flag.to_numpy(dtype=int)
    bypair=raw.groupby(["a","b"])
    rows=[]
    for f in pred.itertuples():
        # Orient all differences as high digit ratio minus low digit ratio.
        direction=np.sign(f.W)
        high,low=(f.a,f.b) if direction>0 else (f.b,f.a)
        data=bypair.get_group((f.a,f.b))
        assert np.all(np.sign(data.D)==direction)
        donors=[]
        ix=[]
        for site,v in data.groupby("target"):
            ids=v[["i","j"]].to_numpy()
            if direction<0:
                ids=ids[:,::-1]
            yy=y[ids].mean(0)
            if site==f.target:
                target=yy
                active=ids
                vote=np.sign(y[ids[:,0]]-y[ids[:,1]]).mean(0)
            else:
                donors.append(yy)
                ix.append(ids)
        assert len(donors)==f.n_donors and len(active)==f.panels
        source=np.mean(donors,axis=0)
        donors_ix=np.vstack(ix)
        # Distinguish the average sign of panel margins from the sign of the average.
        h=source[0]-source[1]
        t=target[0]-target[1]
        dh,dl=target-source
        d=t-h
        np.testing.assert_allclose(d,dh-dl,atol=1e-10)
        np.testing.assert_allclose([h[0],t[0],vote[0]],[direction*f.X*25,direction*f.gap,direction*f.s],atol=1e-8)
        assert h[0]<0
        outcome="reverse" if vote[0]>0 else "retain" if vote[0]<0 else "tie"
        mismatch=np.sign(vote[0])!=np.sign(np.round(t[0],10))
        # Classes describe signs of additive contributions to (t - h).
        changes=np.round([dh[0],-dl[0]],10)
        mode={ (True,True):"both",(True,False):"high_up_only",
               (False,True):"low_down_only",(False,False):"neither"}[tuple(changes>0)]
        if outcome=="reverse" and not mismatch:
            assert d[0]>0 and mode!="neither"
        row=dict(a=f.a,b=f.b,target=f.target,high=high,low=low,n_donors=f.n_donors,
                 n_target_panels=f.panels,target_n_min=n[active].min(),history_n_min=n[donors_ix].min(),
                 min_n=min(n[active].min(),n[donors_ix].min()),
                 target_flag=flags[active].max(),history_flag=flags[donors_ix].max(),
                 any_flag=max(flags[active].max(),flags[donors_ix].max()),
                 outcome=outcome,wing_oriented_vote=vote[0],gap_vote_disagree=int(mismatch),
                 source_high=source[0,0],source_low=source[1,0],target_high=target[0,0],target_low=target[1,0],
                 history_gap=h[0],target_gap=t[0],change_high=dh[0],change_low=dl[0],
                 gap_change=d[0],contributions=mode,
                 p_history_negative=np.mean(h[1:]<0),p_target_positive=np.mean(t[1:]>0),
                 p_joint_reverse=np.mean((h[1:]<0)&(t[1:]>0)),
                 p_joint_retain=np.mean((h[1:]<0)&(t[1:]<0)),
                 p_vote_reverse=np.mean((h[1:]<0)&(vote[1:]>0)),
                 p_vote_retain=np.mean((h[1:]<0)&(vote[1:]<0)),
                 p_gap_change_positive=np.mean(d[1:]>0),
                 p_high_up=np.mean(dh[1:]>0),p_low_down=np.mean(dl[1:]<0))
        for name,values in zip(["history_gap","target_gap","gap_change","change_high","change_low"],[h,t,d,dh,dl]):
            row.update(intervals(name,values[1:]))
        rows.append(row)
    out=pd.DataFrame(rows)
    np.testing.assert_allclose(out.p_joint_reverse+out.p_joint_retain,out.p_history_negative)
    assert out.outcome.value_counts().to_dict()=={"reverse":75,"retain":79,"tie":8}
    return out


def main():
    folder=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HOME
    out=audit(folder)
    (HOME/"results").mkdir(exist_ok=True)
    out.to_csv(HOME/"results/precision.csv",index=False,float_format="%.12g",lineterminator="\n")
    print("Outcome x high-up, low-down contributions")
    print(pd.crosstab(out.outcome,out.contributions).to_string())
    print("Target gap and mean panel sign disagree:",out.gap_vote_disagree.sum())
    for key in ["reverse","retain"]:
        d=out[out.outcome==key]
        q=d["p_joint_"+key]
        print(key,"joint support median",round(float(q.median()),5),
              "counts >= .80, .90, .95",*[int((q>=c).sum()) for c in [.8,.9,.95]],
              ">=.95 no flags",int(((q>=.95)&(d.any_flag==0)).sum()))
    print("PASS observed history and target gaps, shared panel draws and additive identity")


if __name__=="__main__":
    main()
