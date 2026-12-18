"""Independent consistency checks and pre-existing forecast comparison."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
from math import comb
d=Path(__file__).resolve().parent
def read(name):return pd.read_csv(d/"results"/(name+".csv"))
e=read("eight")
z=read("cells")
assert len(e)==8 and e.joint.min()>.95 and e.more_change.eq("uncertain").sum()==2
assert z.panel.nunique()==10 and len(z.drop_duplicates(["species","panel"]))==39
assert z.archive_flag.sum()==5 and z.zero_checked.sum()==5
np.testing.assert_allclose(z.share,100*z.upper/(z.upper+z.r*z.lower))
a=z.groupby(["case","role","site","target"]).share.mean().reset_index()
g=a.groupby(["case","role","target"]).share.mean().unstack(["role","target"])
for k in ["high","low"]:
    np.testing.assert_allclose(e["source_"+k],g[k,0])
    np.testing.assert_allclose(e["target_"+k],g[k,1])
    np.testing.assert_allclose(e[k+"_change"],g[k,1]-g[k,0])
np.testing.assert_allclose(e.target_gap-e.history_gap,e.high_change-e.low_change)
s=read("sensitivity").query("mode=='primary'")
assert (s.joint>=.95).sum()==4 and s.reverse.sum()==8
assert len(read("donors"))==16 and e.all_donors_opposite.sum()==6
v=read("fruit").query("mode=='all'")
assert len(v)==10 and v.delta.max()<0 and sum(v.focal==0)==6
a=read("amana_exact").query("case==8").iloc[0]
assert np.isclose(a.p_common_odds,(5+5850)/(5+5850+280800+1201200+450450))
assert np.isclose(a.p_low_habitat,fisher_exact([[4,1],[1,12]]).pvalue)
q=read("predictions")
old=pd.read_csv(d.parent/"results/probabilities.csv").query("block=='forest' and model=='age_profile'")
m=q.query("model=='profile'").merge(old,on=["a","b","target"],validate="1:1")
assert len(m)==139
for c in ["baseline_p","p","gain"]:
    np.testing.assert_allclose(m[c+"_x"],m[c+"_y"],atol=1.e-9)
v=read("cv").query("weighting=='original'")
for r in v.itertuples():
    rows=q[q.model==r.model]
    assert len(rows)==r.rows and np.isclose(r.loss,np.average(rows.loss,weights=rows.weight))
    assert np.isclose(r.gain,np.average(rows.gain,weights=rows.weight))
assert set(read("selected_forecasts").query("model=='profile'")["case"])=={1,5,7,8}
print("PASS all 8 decompositions, field data, sensitivity and cross-forest scores")
