"""Additional holdout and reporting checks."""
from pathlib import Path
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent/"results"
read=lambda key:pd.read_csv(out/(key+".csv"))
p=read("forecasts")
scores=read("scores").set_index("scenario")
f=read("forest")
assert len(p)==148 and not p.duplicated(["forest","species"]).any()
assert np.all(p.n_train==p.groupby("species").forest.transform("size")-1)
for r in p.itertuples():
    assert r.forest not in r.train.split("|")
    assert r.species not in str(r.partners).split("|")
active=p.active>0
assert np.allclose(p.pred[~active],p.base[~active])
assert np.allclose(p.groupby("forest").weight.sum(),1/15)
assert p.n_captures.sum()==7804 and p.n_panels.sum()==165
np.testing.assert_allclose(f.change.mean(),scores.at["main","change"])
assert (f.change<0).sum()==5
assert read("deletions").change.min()>0
t=read("tuning")
assert len(t)==90 and t.groupby("heldout").chosen.sum().eq(1).all()
assert np.isinf(t[t.chosen].penalty).sum()==12
for name,z in t.groupby("heldout"):
    np.testing.assert_allclose(z[z.chosen].inner_mae.iloc[0],z.inner_mae.min())
    selected=read("nested_predictions").query("forest==@name")
    assert (selected.penalty==z[z.chosen].penalty.iloc[0]).all()
c=read("nearest_proxy").query("species=='carollia_perspicillata'")
assert (c.any_here==c.any_near).sum()==9
assert len(c)==10 and (c.mae_pred<c.mae_base).sum()==7
assert read("carollia_distance").forests.eq(10).all()
np.testing.assert_allclose(read("bridge").mae_pp[:2],[24.9677647163,31.2060965016],atol=1e-8)
print("PASS: holdout sets, weights, tuning, eligibility and geography checks")
