"""Check layer estimates against species counts and quantify paired foraging contrasts."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
KEY = ["source","method","forest","split","cutoff","trait","baseline","endpoint"]


def errors(g, ratio):
    upper = (g.high+.5) / (g.high+.5 + ratio*(g.low+.5))
    pairs = np.triu_indices(len(g), 1)
    def distance(a):
        v = np.asarray(a)
        return v[pairs[0]] - v[pairs[1]]
    obs = distance(upper)
    return [np.abs(obs-distance(g[k])).mean() for k in ("ref_upper","model_upper")] + [np.abs(obs).mean()]


def check_scores():
    predictions = pd.read_csv(HERE/"predictions.csv")
    scores = pd.read_csv(HERE/"scores.csv").set_index(KEY,verify_integrity=True)
    assert not predictions.duplicated(KEY+["species"]).any()
    sensitivity = []
    for key,g in predictions.groupby(KEY):
        ref,model,zero = errors(g,g.effort_ratio)
        r = scores.loc[key]
        assert len(g)==r.species
        assert np.allclose([ref,model,zero,ref-model], [r.reference_signed_gap_mae,r.model_signed_gap_mae,r.zero_gap_mae,r.gap_gain],atol=2e-8)
        if key[2]=="Catuaba":
            assert (g.effort_ratio==.25).all()
            for ratio in [.25,.625]:
                a,b,c = errors(g,ratio)
                sensitivity.append(dict(**dict(zip(KEY,key)),effort_ratio=ratio,n_species=len(g),ref_mae=a,model_mae=b,gap_gain=a-b,zero_mae=c))
    assert len(scores)==predictions.groupby(KEY).ngroups
    pd.DataFrame(sensitivity).to_csv(HERE/"catuaba_sensitivity.csv",index=False,float_format="%.10g")
    print(f"Verified {len(scores)} matched comparisons using {len(predictions)} species predictions.")


def feeding(p,primary):
    cols = ["low","high","buzz_low","buzz_high"]
    assert not p[cols].isna().any().any()
    assert p.buzz_low.le(p.low).all() and p.buzz_high.le(p.high).all()
    by = p.groupby(["station","date","species"],as_index=False)[cols].sum()
    species = by.groupby(["station","species"],as_index=False)[cols].sum()
    for k in ["low","high"]:
        species[k+"_buzz_rate"] = species["buzz_"+k].div(species[k].where(species[k]>0))
    if primary:
        species.to_csv(HERE/"feeding_by_tower_species.csv",index=False,float_format="%.10g")
    summaries=[]
    nights=[]
    for minimum in [1,5]:
        d = by[(by.low>=minimum)&(by.high>=minimum)].copy()
        d["weight"] = d.low*d.high/(d.low+d.high)
        d["weighted_diff"] = d.weight*(d.buzz_high/d.high - d.buzz_low/d.low)
        for tower in ["both",*sorted(d.station.unique())]:
            x = d if tower=="both" else d[d.station.eq(tower)]
            y = x.groupby(["date","species"])[["weight","weighted_diff"]].sum()
            night = (y.weighted_diff/y.weight).groupby("date").mean()
            loo = (night.sum()-night)/(len(night)-1)
            summaries.append(dict(min_passes_each=minimum,towers=tower,nights=len(night),species=x.species.nunique(),
                tower_species_nights=len(x),low=x.low.sum(),high=x.high.sum(),buzz_low=x.buzz_low.sum(),
                buzz_high=x.buzz_high.sum(),mean_rate_difference=night.mean(),positive_nights=(night>0).sum(),
                negative_nights=(night<0).sum(),leave_one_night_min=loo.min(),leave_one_night_max=loo.max()))
            nights.extend(dict(min_passes_each=minimum,towers=tower,date=idx,rate_difference=val) for idx,val in night.items())
    if primary:
        pd.DataFrame(nights).to_csv(HERE/"feeding_nights.csv",index=False,float_format="%.10g")
        pd.DataFrame(summaries).to_csv(HERE/"feeding_summary.csv",index=False,float_format="%.10g")
    return pd.DataFrame(summaries)


if __name__=="__main__":
    check_scores()
    folder=HERE.parent/"foraging_transfer/lagged_activity"
    def read(path):
        rows=pd.read_csv(path)
        return rows[rows.landscape.eq("Nouragues")]
    checked=read(folder/"recording_checked/paired_windows.csv.gz")
    published=read(folder/"paired_windows.csv.gz")
    keys=["station","date","hour","species"]
    matched=published.merge(checked[keys],on=keys,validate="one_to_one")
    assert len(checked)==len(matched)
    sensitivity=[]
    for source,frame in [("audio_checked",checked),("published_matched",matched),("published_all",published)]:
        result=feeding(frame,source=="audio_checked")
        sensitivity.append(result.assign(annotation=source))
    pd.concat(sensitivity).to_csv(HERE/"feeding_location_sensitivity.csv",index=False,float_format="%.10g")
