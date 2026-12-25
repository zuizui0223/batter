#!/usr/bin/env python3
"""Post-outcome, whole-source cross-taxon diagnostic; preserve original support stop."""
import argparse,json
from pathlib import Path
import numpy as np
from terrain_transfer import summarize, GRID

def diagnostic(receipts):
    assert len(receipts)==9 and len({r["panel"] for r in receipts})==9
    strict=summarize(receipts)
    panels=[];by={}
    for r in receipts:
        a=next((x for x in r.get("analyses",[]) if x["setting"]=="native_all"),{})
        admit=(r["status"]=="TERRAIN_MACRO_EVALUATED" and a.get("status")=="EVALUATED"
               and r.get("surface_coverage",0)>=.8 and a.get("pairs",0)>=100
               and a.get("individuals",0)>=3 and not r.get("marine_control",False))
        panels.append({"panel":r["panel"],"taxon":r["taxon"],"source_status":r["status"],"admitted":bool(admit)})
        if not admit:continue
        grid=a["grid"]
        assert np.array_equal(np.asarray(grid["beta"]),GRID)
        h=np.asarray(grid["huber"]);m=np.asarray(grid["mae"])
        assert h.shape==m.shape==GRID.shape and np.isfinite(h).all() and np.isfinite(m).all()
        indiv=a["validation"]["individual"]
        # Fixed predictions need no training; when full support scored, same rows and individual weights.
        if indiv.get("coverage")==1:
            assert abs(indiv["MAE"]["Z0"]-m[200])<1e-7
            assert abs(indiv["MAE"]["G1"]-m[300])<1e-7
        by.setdefault(r["taxon"],[]).append((r["panel"],h,m))
    out={"strict_status":strict["transfer_status"],"strict_taxa":strict["admitted_terrestrial_mixed_taxa"],
         "diagnostic_status":"SUPPORT_STOP","admitted_taxa":len(by),"panels":panels,"scores":[]}
    if len(by)<4:return out
    h={s:np.mean([v[1] for v in a],axis=0) for s,a in by.items()}
    m={s:np.mean([v[2] for v in a],axis=0) for s,a in by.items()}
    for s in sorted(by):
        train=np.mean([v for t,v in h.items() if t!=s],axis=0)
        j=min(range(401),key=lambda i:(float(train[i]),abs(GRID[i]),GRID[i]))
        v=m[s]
        out["scores"].append({"held_taxon":s,"held_panels":[a[0] for a in by[s]],"beta":float(GRID[j]),
            "training_taxa":len(by)-1,"boundary":j in (0,400),"MAE_Z0":float(v[200]),"MAE_G1":float(v[300]),"MAE_Fg":float(v[j]),
            "gain_Z0":float(v[200]-v[j]),"gain_G1":float(v[300]-v[j])})
    out["diagnostic_status"]="EVALUATED_EXPLORATORY_ONLY"
    out["equal_taxon_MAE"]={k:float(np.mean([v[k] for v in out["scores"]])) for k in ("MAE_Z0","MAE_G1","MAE_Fg")}
    d=np.asarray([v["gain_Z0"] for v in out["scores"]])
    out["positive_taxa"]=int((d>0).sum())
    out["leave_one_taxon_score_omission_range"]=[float(((d.sum()-d)/(len(d)-1)).min()),float(((d.sum()-d)/(len(d)-1)).max())]
    other=[v["gain_Z0"] for v in out["scores"] if v["held_taxon"]!="Hypsignathus monstrosus"]
    out["mean_gain_without_Hypsignathus"]=float(np.mean(other)) if other else None
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("receipts",type=Path);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=json.loads(a.receipts.read_text());o=diagnostic(r["receipts"] if isinstance(r,dict) else r)
    a.out.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
