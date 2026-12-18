"""Guard the summaries consumed by the report and figure."""
from pathlib import Path
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent/"results"
def read(name):
    return pd.read_csv(out/(name+".csv"))

z=read("forecasts")
k=read("pairs")
m=read("models").query("scenario=='main'").set_index("weight")
n=read("null_sensitivity").query("scenario=='main' and model=='counts'").set_index("metric")
assert z.target.nunique()==15 and len(z)==757 and len(k)==287
assert len(set(z.a)|set(z.b))==34
assert not z.duplicated(["a","b","target"]).any()
assert z.n_donors.min()==1 and (z.n_donors==1).sum()==378
assert (z[["history_x","wing_w","joint_x","joint_w"]]>0).all().all()
for model in ["history","wing","joint"]:
    p=z[model+"_p"]
    loss=z.q*(1-p)**2+(1-z.q)*p**2
    score=50+50*np.sign(p-.5)*z.s
    np.testing.assert_allclose(loss,z["brier_"+model],atol=1e-9)
    np.testing.assert_allclose(score,z["score_"+model],atol=1e-8)
    for name,keys in [("pair",["a","b"]),("forest",["target"])]:
        for col in ["score_"+model,"brier_"+model]:
            np.testing.assert_allclose(z.groupby(keys)[col].mean().mean(),m.loc[name,col])
for col in ("score","brier"):
    np.testing.assert_allclose(read("directions")["contribution_"+col].sum(),m.loc["pair","delta_"+col])
for i in range(1,5):
    np.testing.assert_allclose(k.score[k.quartile==i].mean(),n.loc["Q"+str(i),"observed"])
np.testing.assert_allclose(np.polyfit(k.delta,k.score,1)[0]/10,n.loc["per_0.1","observed"])
np.testing.assert_allclose(k.score.mean(),n.loc["mean","observed"])
changed=z[(z.X!=0)&(z.X*(z.joint_p-.5)<0)]
assert len(changed)==73 and (changed.delta_score>0).sum()==33 and (changed.delta_score<0).sum()==36
assert set(read("delete_refit").scenario)==set(z.target)
assert read("margin").iloc[0].rows==734
assert read("within_forest").rows.sum()==645
print("PASS orientation, paired score, Brier, held forests, reference estimands and diagnostics")
