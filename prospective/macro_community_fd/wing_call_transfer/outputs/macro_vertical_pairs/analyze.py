from pathlib import Path
from itertools import combinations
import hashlib
import pandas as pd

out=Path(__file__).resolve().parent
path=out.parents[1]/"work"/"v55b_global"/"macro_fd_v55b_predictions.csv"
assert hashlib.sha256(path.read_bytes()).hexdigest()=="f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf"
d=pd.read_csv(path)
rows=[]
for (design,cohort,region,genus), g in d.groupby(["design","cohort","region","genus"]):
    assert g.species.is_unique
    for (_,a),(_,b) in combinations(g.sort_values("species").iterrows(),2):
        for e in ["log1p_RH98","bottom_half_PAVD"]:
            observed=a[e]-b[e]
            for m in ["B","W","A","AW"]:
                prediction=a[m+"_"+e]-b[m+"_"+e]
                rows.append((design,cohort,region,genus,a.species,b.species,e,m,observed,prediction,(observed-prediction)**2))
cols=["design","cohort","region","genus","a","b","endpoint","model","observed","predicted","sqerr"]
p=pd.DataFrame(rows,columns=cols)
p.to_csv(out/"pair_predictions.csv",index=False)
keys=["design","cohort","region","endpoint","model"]
r=p.groupby(keys+["genus"]).sqerr.mean().groupby(keys).mean().unstack()
s=r.groupby(["design","cohort","endpoint"]).mean()
def report(frame):
    return frame.assign(wing_vs_base=100*(1-frame.W/frame.B),joint_vs_wing=100*(1-frame.AW/frame.W),joint_vs_base=100*(1-frame.AW/frame.B))
report(r).to_csv(out/"regional_scores.csv"); report(s).to_csv(out/"summary.csv")
v=p.query("design=='primary24' and cohort=='full' and model=='B' and endpoint=='bottom_half_PAVD'")
print(v.region.value_counts(),len(set(v.a)|set(v.b)),v.genus.nunique(),len(v[['a','b']].drop_duplicates()))
print(report(s)[['joint_vs_wing','wing_vs_base','joint_vs_base']].round(2))
print(report(r).loc[('primary24','full'),:].joint_vs_wing.round(1))
