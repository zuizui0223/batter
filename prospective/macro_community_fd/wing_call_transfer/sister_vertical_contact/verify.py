"""Independently verify pair counts, conditional table probabilities and projected rasters."""
from pathlib import Path
import math
import numpy as np
import pandas as pd
import rasterio
from scipy.special import logsumexp

HERE=Path(__file__).resolve().parent


def main():
    prior=pd.read_csv(HERE.parent/"macro_inventory_20261203/sister_observations.csv")
    new=pd.read_csv(HERE/"field/paired_counts.csv")
    pairs=lambda f:set(map(tuple,f[["a","b"]].drop_duplicates().to_numpy()))
    assert len(pairs(prior))==4 and len(pairs(new)-pairs(prior))==2
    assert new.forest.nunique()==3
    assert set(new.a) | set(new.b) <= set(pd.read_csv(HERE.parent/"sister_species_layers/sisters.csv")[["a","b"]].to_numpy().ravel())
    scores=pd.read_csv(HERE/"horizontal_vs_layer_scores.csv")
    for r in scores.itertuples():
        # Direct finite sum over all possible assignments of upper captures.
        x=np.arange(max(0,r.total_upper-r.n_a), min(r.n_b,r.total_upper)+1,dtype=int)
        logw=np.array([math.log(math.comb(r.n_b,int(j)))+math.log(math.comb(r.n_a,int(r.total_upper-j))) for j in x])
        adjusted=logw+x*r.predicted_log_odds_ratio
        p=adjusted-logsumexp(adjusted)
        base=logw-logsumexp(logw)
        i=np.where(x==r.observed_upper_b)[0].item()
        assert abs(r.gain_nats-(p[i]-base[i]))<5e-8
        assert abs(r.expected_upper_b-np.exp(p)@x)<8e-8
    info=scores.query("cut==5 and forest=='Paracou' and a=='phyllostomus_elongatus' and roster!='wing_extended'").set_index("model")
    assert info.loc["common_layer","observed_upper_b"]==22
    assert np.allclose(info.loc[["common_layer","BM_mass","wing_voice","other_forest_same_pair"],"expected_upper_b"],
                       [6.02,6.65,11.48,21.68],atol=.006)
    held=pd.read_csv(HERE/"forest_holdouts.csv").query("minimum==5 and cohort=='joint_HME3'")
    baseline=held[held.model=="BM_mass"].set_index("forest")
    combined=held[held.model=="wing_voice"].set_index("forest")
    assert len(baseline)==4 and (combined.abs_error<baseline.abs_error).all()
    assert round(100*(1-combined.abs_error.mean()/baseline.abs_error.mean()),1)==23.5
    metadata=pd.read_csv(HERE/"layer_overlap.csv")
    with rasterio.open(HERE/"sister_layer_scenarios.tif") as src:
        for m in metadata[metadata.cells>0].itertuples():
            bands=[src.read(int(m.first_band)+i,masked=True) for i in range(4)]
            assert all(np.array_equal(np.ma.getmaskarray(v),np.ma.getmaskarray(bands[0])) for v in bands)
            vals=np.stack([v.compressed().astype(float) for v in bands]).reshape(2,2,-1)
            assert vals.shape[-1]==m.cells and np.all(vals>=0)
            vals/=vals.sum(axis=(1,2))[:,None,None]
            dh=np.minimum(*vals.sum(axis=1)).sum()
            dz=np.minimum(*vals).sum()
            assert abs(dh-m.horizontal_D)<1e-7 and abs(dz-m.two_layer_D)<1e-7 and dz<=dh+1e-12
    assert len(metadata.query("model=='observed_donors'"))==3
    tm=pd.read_csv(HERE/"genetics/time_summary.csv").query("layer=='pooled_condition_on_layer'").set_index("minimum_per_species")
    assert tm.loc[1,"nights"]==8 and tm.loc[3,"nights"]==1
    grid=pd.read_csv(HERE/"field/itaya_axes.csv").set_index("a")
    assert np.allclose(grid.height_shared_mass,[.974265,.958333],atol=1e-5)
    assert grid.loc["rhinophylla_fischerae","diet_shared_types"]==2
    # Recompute principal V97/V98 summaries from the published regional results and paired scores.
    diff=np.mean(np.array([.6144514452,.6910391783,.5689810069,.4878544259])-
                 np.array([.4662822182,.4999721641,.3217220961,.2923446702]))
    assert abs(diff-.1955012269)<2e-10
    increase=np.array([.0053196299,.0060116482])/np.array([.0047405694,.0051863059])-1
    assert np.allclose(increase,[.12215,.15914],atol=5e-6)
    print(f"Verified {len(scores)} conditional predictions, {len(metadata)} map scenarios, 3 new forests and both version summaries.")


if __name__=="__main__":
    main()
