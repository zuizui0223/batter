#!/usr/bin/env python3
"""Aggregate fixed beta grid loss curves, leave all panels of held taxon out."""
import argparse,json
from pathlib import Path
import numpy as np
GRID=np.arange(-200,201,dtype=float)/100

def summarize(receipts):
    names=[r["panel"] for r in receipts]
    assert len(names)==len(set(names))==9
    panel_rows=[];by={}
    for r in receipts:
        a=next((x for x in r.get("analyses",[]) if x["setting"]=="native_all"),{})
        n=next((x for x in r.get("analyses",[]) if x["setting"]=="neighborhood_all"),{})
        v=a.get("validation",{});nv=n.get("validation",{})
        support=r["status"]=="TERRAIN_MACRO_EVALUATED" and a.get("status")=="EVALUATED" and all(v.get(s,{}).get("status")=="SCORED" for s in ("individual","spatial","joint"))
        # Support only, never condition admission on slope, outcome, or prediction pass.
        pass_=support and v["individual"]["ground_pass"] and v["joint"]["ground_pass"] and nv.get("joint",{}).get("ground_pass",False)
        row={"panel":r["panel"],"taxon":r["taxon"],"marine":r.get("marine_control",False),"source_status":r["status"],
             "structurally_admitted":bool(support),"within_panel_predictive_pass":bool(pass_),
             "candidate_pairs":r.get("candidate_pairs"),"coverage":r.get("surface_coverage"),"native_pairs":a.get("pairs"),
             "native_individuals":a.get("individuals"),"beta":a.get("full_beta"),"beta_interval":a.get("beta_interval"),
             "native_joint":v.get("joint"),"native_individual":v.get("individual"),"neighborhood_joint":nv.get("joint")}
        panel_rows.append(row)
        if support and not row["marine"]:
            grid=a["grid"];assert np.array_equal(np.asarray(grid["beta"]),GRID)
            h=np.asarray(grid["huber"]);m=np.asarray(grid["mae"])
            assert len(h)==len(m)==401 and np.isfinite(h).all() and np.isfinite(m).all()
            by.setdefault(r["taxon"],[]).append({"panel":r["panel"],"h":h,"m":m})
    out={"panels":panel_rows,"admitted_terrestrial_mixed_taxa":len(by),"admitted_terrestrial_mixed_panels":sum(map(len,by.values())),
         "transfer_status":"SUPPORT_STOP","transfer":[]}
    if len(by)<4:return out
    h={s:np.mean([a["h"] for a in q],axis=0) for s,q in by.items()}
    m={s:np.mean([a["m"] for a in q],axis=0) for s,q in by.items()}
    for s in sorted(by):
        train=np.mean([v for t,v in h.items() if t!=s],axis=0)
        j=min(range(401),key=lambda i:(float(train[i]),abs(GRID[i]),GRID[i]))
        vals=m[s]
        out["transfer"].append({"held_taxon":s,"held_panels":[a["panel"] for a in by[s]],"training_taxa":len(by)-1,
            "beta":float(GRID[j]),"boundary":j in (0,400),"MAE_Z0":float(vals[200]),"MAE_G1":float(vals[300]),"MAE_Fg":float(vals[j]),
            "Z0_minus_Fg":float(vals[200]-vals[j]),"G1_minus_Fg":float(vals[300]-vals[j]),
            "training_huber":float(train[j])})
    out["transfer_status"]="EVALUATED_CONDITIONAL_ON_ARCHIVED_TAXA"
    out["equal_taxon_MAE"]={k:float(np.mean([v[k] for v in out["transfer"]])) for k in ("MAE_Z0","MAE_G1","MAE_Fg")}
    out["positive_taxa"]=sum(v["Z0_minus_Fg"]>0 for v in out["transfer"])
    return out
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("receipts",type=Path);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    r=json.loads(a.receipts.read_text());o=summarize(r["receipts"] if isinstance(r,dict) else r)
    a.out.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
