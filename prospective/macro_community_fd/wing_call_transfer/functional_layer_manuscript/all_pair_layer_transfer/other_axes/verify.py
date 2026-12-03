"""Check reported correlations, overlap, forest transfers, and repository field comparisons."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from prepare import HERE, BASE

p = pd.read_csv(HERE/"pair_axes.csv")
s = pd.read_csv(HERE/"forest_tests.csv")
f = pd.read_csv(HERE/"forest_transfer.csv")
assert not p.duplicated(["forest","axis","minimum","a","b"]).any()
assert (p.a < p.b).all()
assert ((p.other_overlap>=0) & (p.other_overlap<=1)).all()
observed = 1 - abs(p.high_a/(p.high_a+p.low_a)-p.high_b/(p.high_b+p.low_b))
assert np.allclose(p.height_overlap, observed, atol=1e-9)
for (site,axis,minimum), sub in p.groupby(["forest","axis","minimum"]):
    r = s.query("forest==@site and axis==@axis and minimum==@minimum and variant=='main'").iloc[0]
    # Use the original integer sums for ranks so equal fractions stay tied.
    idx = list(sub.index)
    rho = spearmanr(np.round(observed[idx],9),np.round(sub.other_overlap,9)).statistic
    assert np.isclose(r.rho,rho,atol=1e-8),(site,axis,minimum,r.rho,rho)
    assert r.pairs==len(sub) and r.species==len(set(sub.a)|set(sub.b))
assert (s.query("minimum==5 and variant=='main'").holm_four==1).all()
for row in f.itertuples():
    source = p.query("minimum==5 and axis==@row.axis and forest==@row.train_forest")
    target = p.query("minimum==5 and axis==@row.axis and forest==@row.held_forest")
    if row.sample=="same_dyad":
        target = target.merge(source[["a","b"]],on=["a","b"])
    assert len(target)==row.test_pairs
    if not len(target):
        assert pd.isna(row.height_mae)
        continue
    slope,intercept = np.polyfit(source.height_overlap,source.other_overlap,1)
    pred = np.clip(intercept+slope*target.height_overlap,0,1)
    assert np.isclose(row.height_mae,np.mean(abs(pred-target.other_overlap)))
    assert np.isclose(row.constant_mae,np.mean(abs(source.other_overlap.mean()-target.other_overlap)))
# Compare independently computed subset of the old Peru results with precisely the
# same metrics, and the hourly temporal estimator where the original cohort overlaps.
prior = pd.read_csv(BASE/"sister_vertical_contact/field/itaya_axes.csv")
for row in prior.itertuples():
    pair = p.query("forest=='Rio_Itaya' and minimum==5 and a==@row.a and b==@row.b")
    assert len(pair)==2 and np.allclose(pair.height_overlap,row.height_shared_mass,atol=1e-6)
    assert np.isclose(pair.query("axis=='time'").other_overlap.item(),row.first_six_hours_shared_mass,atol=1e-6)
    assert np.isclose(pair.query("axis=='diet'").other_overlap.item(),row.diet_jaccard,atol=1e-6)
old = pd.read_csv(BASE/"functional_layer_manuscript/height_sdm/pair_evolution/external_time_pairs.csv")
new = p.query("forest=='Nouragues' and axis=='time'").merge(old.query("nights>=2"),on=["a","b","minimum"])
assert len(new)>15 and np.allclose(new.other_overlap,new.time_overlap,atol=1e-8)
assert np.all(new.nights_x==new.nights_y)
print(f"Checked {len(p)} pair rows, {len(f)} forest-transfer summaries and {len(new)} previously computed temporal overlaps.")
