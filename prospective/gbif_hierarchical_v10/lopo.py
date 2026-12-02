"""V11 support-first single-provider x block holdout of V10, no gate changes."""
import importlib.util,itertools,json,math,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
P=Path(__file__).resolve().with_name("run.py")
spec=importlib.util.spec_from_file_location("v10",P);v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
OUT=Path("hierarchical_v11_results");OUT.mkdir(exist_ok=True)
CACHE=Path("hierarchical_v11_cache");CACHE.mkdir(exist_ok=True)
v.v9.OUT=OUT/"source";v.v9.OUT.mkdir(exist_ok=True)
R={"status":"START","design":"90e98cecc3edcc5712cd6dcbefa50001c0a7c6ed","prior_status":"STRICT_SUPPORT_STOP","scope":"limited single-provider and spatial holdout diagnostic, not region transfer"}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n");print("V11_STAGE",R["status"],flush=True)
def split_plan(gs):
    d=v.gdf(gs);bm={}
    for r,q in d.groupby("region"):
        bm.update({(r,b):k%3 for k,b in enumerate(sorted(q.block.unique(),key=v.sha))})
    bf=np.array([bm[(g["region"],g["block"])] for g in gs])
    src=d.source.to_numpy();sources=sorted(set(src))
    plans={};audit={};scored={}
    for kind in ["block","strict"]:
        plans[kind]=[];audit[kind]=[];scored[kind]=set()
        for b,s in (itertools.product(range(3),sources) if kind=="strict" else [(b,None) for b in range(3)]):
            tr=(bf!=b)&((src!=s) if s is not None else True)
            te=(bf==b)&((src==s) if s is not None else True)
            gt=[gs[i] for i in np.flatnonzero(tr)];ge=[gs[i] for i in np.flatnonzero(te)]
            t=v.support(gt);u=v.support(ge)
            valid=bool(ge and t["regions"]>=2 and t["blocks"]>=8 and t["providers"]>=3 and t["species"]>=8)
            rec={"block_fold":b,"source_hash":None if s is None else v.sha(s)[:16],"training":t,"test":u,"scored":valid};audit[kind].append(rec)
            if not valid:continue
            v.need(not ({(g["region"],g["block"]) for g in gt}&{(g["region"],g["block"]) for g in ge}),"block leakage")
            if s is not None:v.need(not ({g["source"] for g in gt}&{g["source"] for g in ge}),"source leakage")
            plans[kind].append((tr,te,b,s));scored[kind].update(d.loc[te,"group"])
    common=scored["block"]&scored["strict"]
    d["w"]=v.weights(d);mask=d.group.isin(common)
    cov=float(d.loc[mask,"w"].sum());rcov={r:float(q.loc[q.group.isin(common),"w"].sum()/q.w.sum()) for r,q in d.groupby("region")}
    cc=v.support([g for g in gs if g["group"] in common])
    concentration={}
    for r,q in d.groupby("region"):
        w=q.groupby("source").w.sum();w=w/w.sum()
        concentration[r]={"providers":len(w),"largest_share":float(w.max()),"effective_providers":float(1/(w*w).sum()),"provider_shares":{v.sha(s)[:16]:float(a) for s,a in w.items()}}
    good=bool(cov>=.7 and all(x>=.7 for x in rcov.values()) and v.pooledgate(cc))
    return plans,common,{"fold_support":audit,"common_coverage":cov,"regional_coverage":rcov,"common_support":cc,"source_concentration":concentration,"support_pass":good}
def score(gs,A,E,base,full,plans,common,tag,names):
    rc=np.c_[A["row"],A["col"]];V=E["values"]
    d,X,Db,Dt=v.flatten(gs,rc,V,base,full)
    # Cache comparison design, not original cell identities, locations or original source identifiers.
    meta=d.copy();meta["block"]=meta.block.map(lambda b:v.sha(b)[:16]);meta["source"]=meta.source.map(lambda s:v.sha(s)[:16]);meta["block_fold"]=-1
    for b in range(3):
        for tr,te,k,s in plans["block"]:
            if k==b:meta.loc[te,"block_fold"]=b
    meta["common"]=meta.group.isin(common)
    meta.to_csv(CACHE/(tag+"_groups.csv"),index=False)
    np.savez_compressed(CACHE/(tag+"_design.npz"),x=X,group_index=np.repeat(np.arange(len(d)),d.comparisons.to_numpy(int)),base=base,full=full,names=np.array(names))
    out=[];errmax=0.
    for kind,pp in plans.items():
        zlist=[]
        for tr,te,b,s in pp:
            it=np.repeat(tr,d.comparisons.to_numpy(int));ie=np.repeat(te,d.comparisons.to_numpy(int))
            td=d.loc[tr].reset_index(drop=True);q=d.loc[te].reset_index(drop=True)
            w=np.repeat(v.weights(td)/td.comparisons.to_numpy(),td.comparisons.to_numpy(int));v.need(abs(w.sum()-1)<1e-10,"train weights")
            pred={"N":np.full(ie.sum(),-math.log(2))}
            for m,desc,k in [("B",Db,11),("H",Db,12),("V",Db,13),("BT",Dt,11),("HT",Dt,12),("VT",Dt,13)]:
                K,scale=v.design(td,X[it,:k],desc[it],w);L,_=v.design(q,X[ie,:k],desc[ie],None,scale)
                pred[m],err=v.fit(K,L,w);errmax=max(errmax,err)
            seen=set(td.i)|set(td.j);q["both_species_trained"]=q.i.isin(seen)&q.j.isin(seen)
            start=np.r_[0,q.comparisons.cumsum().to_numpy()[:-1]]
            for m,a in pred.items():q[m]=np.add.reduceat(a,start)/q.comparisons.to_numpy()
            q["validation"]=kind;q["block_fold"]=b;q["held_provider"]=None if s is None else v.sha(s)[:16];zlist.append(q)
        z=pd.concat(zlist,ignore_index=True);v.need(not z.group.duplicated().any(),"duplicate prediction")
        z=z[z.group.isin(common)].copy();v.need(set(z.group)==common,"common rows");z["design"]=tag;out.append(z)
    d=pd.concat(out,ignore_index=True);rec={}
    for kind,q in d.groupby("validation"):
        a=v.summary(q);a["trained_species_weight"]=float(v.weights(q)@q.both_species_trained.to_numpy(float))
        a["per_provider"]={v.sha(s)[:16]:v.summary(z,False) for s,z in q.groupby("source")}
        a["delete_provider"]={v.sha(s)[:16]:v.summary(q[q.source!=s],False) for s in sorted(q.source.unique())}
        a["delete_species"]={names[i]:v.summary(q[(q.i!=i)&(q.j!=i)],False) for i in sorted(set(q.i)|set(q.j))}
        rec[kind]=a
    d["species1"]=[names[i] for i in d.i];d["species2"]=[names[i] for i in d.j];d["block"]=d.block.map(lambda b:v.sha(b)[:16]);d["source"]=d.source.map(lambda s:v.sha(s)[:16]);d=d.drop(columns=["i","j"])
    return rec,d,errmax
def main():
    R["status"]="SOURCE_REPLAY";save()
    graph,names,obj,M,A,E=v.v9.intake();D=v.v9.acquire(names,obj,A);e=v.v9.R["extraction"]
    v.need((e["raw_records"],e["native_grid_records"],e["strict_native_grid_records"],e["observed_names"],len(e["conflicting_names"]))==(194988,33894,23649,103,0),"source replay")
    R["source"]=e;base,full=v.traits(names)
    R["analyses"]={};pp=[]
    for tag,guard,expected in [("primary","guard24",2497),("guard12","guard12",3164)]:
        R["status"]="SUPPORT_"+tag;save();allgs=v.construct(D,names,M,A,guard)
        v.need(v.support(allgs)["comparisons"]==expected,"V10 pair count replay")
        reg={str(r):v.support([g for g in allgs if g["region"]==r]) for r in A["regions"]};admit=[r for r,z in reg.items() if v.regiongate(z)]
        gs=[g for g in allgs if g["region"] in admit];z=v.support(gs)
        rec={"status":"SUPPORT_STOP","all_support":v.support(allgs),"regional_support":reg,"admitted_regions":admit,"admitted_support":z};R["analyses"][tag]=rec;save()
        if not v.pooledgate(z):continue
        plans,common,audit=split_plan(gs);rec.update(audit);rec["status"]="STRICT_SUPPORT_STOP";save()
        if not audit["support_pass"]:continue
        R["status"]="FIT_"+tag;save()
        sc,q,err=score(gs,A,E,base,full,plans,common,tag,names);rec.update(status="SCORED_LIMITED",scores=sc,max_gradient=err,broad_support=v.broadgate(audit["common_support"]));pp.append(q)
        pd.concat(pp,ignore_index=True).to_csv(OUT/"group_scores.csv",index=False);save()
    R["status"]=R["analyses"]["primary"]["status"];save()
if __name__=="__main__":
    save()
    try:main()
    except Exception as e:
        R.update(last_status=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200] if isinstance(e,(ValueError,AssertionError)) else None);save();raise
