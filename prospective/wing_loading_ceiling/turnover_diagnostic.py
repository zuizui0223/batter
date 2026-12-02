"""Diagnostic only: distinguish range-map invariance from ecological null.
No effect re-estimation conditional on turnover; no support-gate relaxation."""
import csv,gzip,hashlib,io,json,sys,zipfile
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd

def sha(x):return hashlib.sha256(x).hexdigest()
p,q,t=map(Path,sys.argv[1:])
assert sha(p.read_bytes())=="343ebb8e2eb693555e98a4755f5a5294aae6c965c4d56f5943ab88ecae4b02fa"
assert sha(q.read_bytes())=="7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7"
assert sha(t.read_bytes())=="f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf"
traits=pd.read_csv(t).query("design=='primary24' and cohort=='full'").drop_duplicates("species").sort_values("species")
assert len(traits)==122
with zipfile.ZipFile(q) as z:
    assert z.testzip() is None
    name,=[n for n in z.namelist() if Path(n).name=="macro_fd_v51b_membership.npz"]
    raw=z.read(name)
    assert sha(raw)=="8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e"
    with np.load(io.BytesIO(raw),allow_pickle=False) as data:
        names=list(data["names"])
        ids=[names.index(s) for s in traits.species]
        guard={k:data[k][ids] for k in ("guard12","guard24")}
assert all(a.shape==(122,167361) for a in guard.values())
out={"source_run":46871445702,"scope":"descriptive resolution diagnostic only","designs":{}}
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    names={Path(n).name:n for n in z.namelist() if not n.endswith("/")}
    r=json.loads(z.read(names["receipt.json"]))
    for tag,a in r["analyses"].items():
        k=tag+"_pairs.csv.gz"
        if k not in names:continue
        d=pd.read_csv(io.BytesIO(gzip.decompress(z.read(names[k]))))
        m=guard["guard12" if tag=="guard12" else "guard24"]
        h=m[:,d.high.to_numpy(int)]==1
        l=m[:,d.low.to_numpy(int)]==1
        assert np.array_equal(h.sum(0),l.sum(0)) and np.array_equal(h.sum(0),d.richness)
        diff=(h!=l).sum(0)
        assert (diff%2==0).all()
        d["turnover"]=diff//2
        d["identical"]=diff==0
        d["jaccard"]=(h&l).sum(0)/(h|l).sum(0)
        wl=traits.log_WL.to_numpy()
        # Recalculate all quantiles from membership independently, including primary support-stop pairs;
        # do not calculate contrasts or test any support-stopped outcomes.
        if a["status"]=="SCORED":
            dh=np.array([np.quantile(wl[h[:,i]],.9) for i in range(h.shape[1])])
            dl=np.array([np.quantile(wl[l[:,i]],.9) for i in range(l.shape[1])])
            err=float(np.max(np.abs(dh-dl-d.WL_q90.to_numpy())))
            assert err<1e-10
            d["q90_zero"]=np.abs(d.WL_q90)<1e-12
        per={}
        for region,g in d.groupby("region",sort=True):
            changed=g[~g.identical]
            rec={"pairs":len(g),"identical_pairs":int(g.identical.sum()),"identical_fraction":float(g.identical.mean()),"turnover_pairs":len(changed),"all_blocks":int(g.block.nunique()),"turnover_blocks":int(changed.block.nunique()),"mean_replaced_species":float(g.turnover.mean()),"median_jaccard":float(g.jaccard.median())}
            if a["status"]=="SCORED":
                rec["q90_zero_pairs"]=int(g.q90_zero.sum())
                rec["q90_zero_given_turnover"]=float(changed.q90_zero.mean()) if len(changed) else None
            per[region]=rec
        admitted=d[d.region.isin(a["admitted_regions"])]
        out["designs"][tag]={"original_status":a["status"],"regions":per,"all_pair_identical_fraction":float(d.identical.mean()),"admitted_pair_identical_fraction":float(admitted.identical.mean()) if len(admitted) else None,"admitted_equal_region_identical_fraction":float(np.mean([per[k]["identical_fraction"] for k in a["admitted_regions"]])) if len(admitted) else None,"q90_independent_replay_max_error":err if a["status"]=="SCORED" else None}
Path("wing_ceiling_diagnostic").mkdir(exist_ok=True)
Path("wing_ceiling_diagnostic/result.json").write_text(json.dumps(out,indent=2)+"\n")
print("TURNOVER_JSON="+json.dumps(out,separators=(",",":")),flush=True)
