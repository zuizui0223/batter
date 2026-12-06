"""B59D: arithmetic-only readout of pinned B58H and B59C crossfit predictions."""
import hashlib,io,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def req(x,m):
    if not bool(x):raise ValueError(m)
def load(name,pin,member):
    b=(ROOT/name).read_bytes();req(hashlib.sha256(b).hexdigest()==pin,name+" pin")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        req(z.testzip() is None,"CRC")
        hits=[f for f in z.namelist() if f.endswith("/"+member) or f==member]
        req(len(hits)==1,str(hits));return pd.read_csv(io.BytesIO(z.read(hits[0])))
def readout(d,y,tag,expected):
    d=d.rename(columns={y:"Y"}).copy()
    req(not d.duplicated(["bat","level2","area"]).any(),"unique held prediction row")
    req(np.isfinite(d[["Y","CF","CFR"]]).all().all(),"finite scores")
    d["loss0"]=(d.Y-d.CF)**2;d["loss1"]=(d.Y-d.CFR)**2;d["gain"]=d.loss0-d.loss1
    d["narea"]=d.groupby(["level2","bat"]).Y.transform("size")
    nf=d.level2.nunique()
    ns=d[["level2","bat"]].drop_duplicates().groupby("level2").size()
    d["weight"]=1/nf/d.level2.map(ns)/d.narea
    req(abs(d.weight.sum()-1)<1e-12,"weights")
    d["mapped"]=d.Y>0
    def stats(v):
        w=v.weight;W=w.sum();L0=(w*v.loss0).sum();L1=(w*v.loss1).sum()
        return {"rows":len(v),"weight":float(W),"weighted_baseline":float(L0),"weighted_full":float(L1),"contribution":float(L0-L1),
                "conditional_baseline":float(L0/W) if W>0 else None,"conditional_full":float(L1/W) if W>0 else None,
                "relative_gain":float((L0-L1)/L0) if L0>0 else None}
    whole=stats(d);pos=stats(d[d.mapped]);zero=stats(d[~d.mapped])
    req(np.allclose([whole["weighted_baseline"],whole["weighted_full"]],expected,rtol=0,atol=5e-9),"published paired loss replay")
    req(abs(pos["contribution"]+zero["contribution"]-whole["contribution"])<1e-12,"partition closure")
    fold=[]
    for g,v in d.groupby("level2"):
        a=stats(v);p=stats(v[v.mapped]);z=stats(v[~v.mapped])
        fold.append({"group":str(g),"gain":a["contribution"]*nf,"mapped_weight":p["weight"]*nf,"mapped_gain":p["contribution"]*nf,"zero_gain":z["contribution"]*nf,"rows":len(v)})
    ff=pd.DataFrame(fold);ff.to_csv(OUT/(tag+"_fold_partition.csv"),index=False)
    active=ff[ff.mapped_weight>0]
    loo=[float(ff.loc[ff.group!=g,"gain"].mean()) for g in ff.group]
    bats=d.groupby("bat").Y.max()
    out={"lineage":tag,"whole":whole,"positive_mapped_areas":pos,"zero_mapped_areas":zero,"folds":fold,
         "positive_only_groups":len(active),"groups_with_positive_mapped_and_gain":int((active.gain>0).sum()),"active_fold_mean_gain":float(active.gain.mean()),
         "leave_one_group_mean_range":[min(loo),max(loo)],"bats":len(bats),"bats_with_mapped_held_rows":int((bats>0).sum()),
         "interpretation":"Outcome-stratified arithmetic diagnostic on existing predictions. Not independent validation or a presence-only model; positive mapped fractions are not verified local occurrences."}
    return out
nw=load("b58h.zip","ce6cabe2e7815b7575196962d7950d57d8e4c3a196609c022902b8aa31b6f937","frugivory_primary_predictions.csv")
ow=load("b59c.zip","845787004a4ddcad90fe8bfc2446e446cf846ec0978136c838c2c8806406780b","predictions.csv")
out={"stage":"B59D","model_refits":0,"new_world":readout(nw,"mapped_fraction","new_world",[.076633994,.055845355]),"old_world":readout(ow,"observed","old_world",[.01674154397725562,.015188837579055512])}
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False))
print("B59D_RESULT",json.dumps(out,allow_nan=False),flush=True)
