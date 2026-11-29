"""Exact family-mean decomposition and conditional insectivore strategy tests on V32 cells."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
sys.path.insert(0,str(ROOT/"v32_latitude"))
import macro_fd_v32_regional_pool_transfer as v
from latitude_control import balanced_weights,native_block_folds,calibrated_loss,source_analog,compare
from macro_fd_v4_global_ranges import blob,META
OUT=Path("v32_insect_results.json")
CACHE=Path("v32_archive/prospective/macro_community_fd/v32_strategy_components")
GRAINS=(5,10)
def save(out):
    OUT.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
def norm_rows(x):
    den=x.sum(1)
    assert np.all(den>0)
    return x/den[:,None]
def slope(y,x,b):
    # Equal weight for each occupied block. Slope and leave-one-block diagnostics.
    y=np.asarray(y); x=np.asarray(x)
    if y.ndim==1:y=y[:,None]
    _,idx,counts=np.unique(b,return_inverse=True,return_counts=True)
    a=np.c_[x,x*x,y,x[:,None]*y]
    m=np.zeros((len(counts),a.shape[1]))
    np.add.at(m,idx,a);m/=counts[:,None]
    def get(q):
        z=q.mean(0);d=y.shape[1]
        var=z[1]-z[0]**2
        assert var>1e-12
        return (z[2+d:]-z[0]*z[2:2+d])/var
    s=get(m)
    if len(m)<3:return s,None,None
    om=np.array([get(np.delete(m,i,axis=0)) for i in range(len(m))])
    return s,om.min(0),om.max(0)
def desc(data, Y, valid, labels, extra=None):
    out={}
    for g in GRAINS:
        _,b=np.unique(data["rc"]//g,axis=0,return_inverse=True)
        reg=data["reg"];x=np.abs(data["lat"])/10
        by={}
        for name in sorted(set(reg)):
            q=(reg==name)&valid
            rec={"cells":int(q.sum()),"blocks":len(set(b[q]))}
            if q.sum()>=30 and rec["blocks"]>=5 and np.ptp(x[q])>1e-8:
                y=Y[q]
                if extra is not None:y=np.c_[y,extra[q]]
                s,lo,hi=slope(100*y,x[q],b[q])
                rec["slopes_pp_per_10deg"]=dict(zip(labels,s.tolist()))
                rec["omit_one_block_min"]=dict(zip(labels,lo.tolist()))
                rec["omit_one_block_max"]=dict(zip(labels,hi.tolist()))
                rec["mean_percent"]=dict(zip(labels,(100*balanced_weights(reg[q],b[q])@y).tolist()))
            by[str(name)]=rec
        out[str(g)]=by
    return out
def transfers(d,y,valid):
    rc=d["rc"][valid];reg=d["reg"][valid];lat=np.abs(d["lat"][valid])[:,None];x=d["X"][valid];y=y[valid]
    assert np.isfinite(y).all() and (y>=0).all() and np.allclose(y.sum(1),1)
    out={}
    for g in GRAINS:
        _,b=np.unique(rc//g,axis=0,return_inverse=True)
        support={};mse={};ok=True
        for region in sorted(set(d["reg"])):
            target=reg==region
            train=(~target)&~np.isin(b,b[target])
            if not target.any():
                support[region]={"cells":0,"blocks":0};ok=False;continue
            folds=native_block_folds(rc[target],g)
            rec={"cells":int(target.sum()),"blocks":len(set(b[target])),
                 "folds":[{"cells":int((folds==k).sum()),"blocks":len(set(b[target][folds==k]))} for k in range(5)],
                 "donor_counts":{rr:int((train&(reg==rr)).sum()) for rr in sorted(set(d["reg"])) if rr!=region}}
            support[region]=rec
            if rec["cells"]<100 or rec["blocks"]<10 or min(rec["donor_counts"].values())<64 or any(f["cells"]<30 or f["blocks"]<2 for f in rec["folds"]):ok=False
        if not ok:
            out[str(g)]={"status":"support_stop","support":support};continue
        for region in sorted(set(reg)):
            target=reg==region;train=(~target)&~np.isin(b,b[target]);f=native_block_folds(rc[target],g)
            yt=y[target]
            scores={"T":calibrated_loss(None,yt,b[target],f,1)}
            for label,feature,ties in [("L",lat,True),("C",x,False),("CL",np.c_[x,lat],False)]:
                pred=source_analog(feature,y,reg,b,train,target,ties)
                scores[label]=calibrated_loss(pred,yt,b[target],f,1)
            mse[region]=scores
        a={k:np.array([q[k] for q in mse.values()]) for k in ("T","L","C","CL")}
        cs={f"{k}_vs_{j}":compare(a[j],a[k]) for k,j in [("L","T"),("C","T"),("CL","L")]}
        out[str(g)]={"status":"scored","support":support,"MSE":{k:float(z.mean()) for k,z in a.items()},"regions":mse,"comparisons":cs}
    return out
def load(name,expected):
    p=CACHE/(name+"_cells.npz")
    assert hashlib.sha256(p.read_bytes()).hexdigest()==expected
    with np.load(p,allow_pickle=False) as f:return {k:f[k] for k in f.files}
def evaluate(tag,d,tab,names,R,shape,family):
    ids=[names.index(n) for n in tab.index]
    cells=np.ravel_multi_index(d["rc"].T,shape)
    M=R[np.ix_(ids,cells)].T.astype(float)
    P=norm_rows(M)
    labels=[x+"_"+s for x in v.COARSE for s in v.STRATA]
    assert labels==d["labels"].tolist()
    diet=tab[v.COARSE].to_numpy(float)
    S=np.eye(4)[[v.STRATA.index(s) for s in tab.stratum]]
    J=(diet[:,:,None]*S[:,None,:]).reshape(len(tab),12)
    replay=float(np.max(np.abs(P@J-d["Y_raw"])))
    assert replay<1e-12
    i=labels.index("dphy_invertebrate_A");j=labels.index("dphy_plant_Ar")
    z=J[:,i]-J[:,j]
    f=np.array([family[n] for n in tab.index]);families,g=np.unique(f,return_inverse=True)
    fm=np.bincount(g,weights=z)/np.bincount(g)
    total=P@z; between=P@fm[g]; within=P@(z-fm[g])
    assert np.allclose(total,between+within,atol=1e-12)
    names_f=["family_"+q for q in families]
    contrib=P@(np.eye(len(families))[g]*fm[g,None])
    assert np.allclose(contrib.sum(1),between)
    allmask=np.ones(len(P),bool)
    family_analysis=desc(d,np.c_[total,between,within,contrib],allmask,["total","family_mean","within_family"]+names_f)
    for recs in family_analysis.values():
        for rec in recs.values():
            if "slopes_pp_per_10deg" in rec:
                s=rec["slopes_pp_per_10deg"]
                assert abs(s["total"]-s["family_mean"]-s["within_family"])<1e-8
    exclude=~np.isin(f,["pteropodidae","phyllostomidae"])
    m=M[:,exclude];valid=m.sum(1)>=5
    q=np.zeros(len(P));q[valid]=norm_rows(m[valid])@z[exclude]
    excl=desc(d,q[:,None],valid,["without_pteropodidae_phyllostomidae"])
    inv=d["Y_raw"][:,[labels.index("dphy_invertebrate_"+s) for s in v.STRATA]]
    cond=inv.sum(1)>0
    responses={"conditional_diet_mass":(np.divide(inv,inv.sum(1,keepdims=True),out=np.zeros_like(inv),where=cond[:,None]),cond)}
    idiet=tab["dphy_invertebrate"].to_numpy(float)
    for key,keep in [("invertebrate_ge80",idiet>=.8),("invertebrate_100",np.isclose(idiet,1,atol=1e-12,rtol=0))]:
        cnt=M[:,keep].sum(1);valid=cnt>=5
        v0=np.zeros((len(P),4));v0[valid]=norm_rows(M[valid][:,keep])@S[keep]
        responses[key]=(v0,valid)
    out={"species":len(tab),"cells":len(P),"families":len(families),"replay_max_error":replay,"family_decomposition":family_analysis,
         "exclude_two_families":excl,"exclude_species_retained":int(exclude.sum()),"conditional":{}}
    for k,(y,ok) in responses.items():
        out["conditional"][k]={"cells":int(ok.sum()),"slopes":desc(d,y,ok,v.STRATA),"transfer":transfers(d,y,ok)}
    return out,responses
def main():
    out={"status":"START","scope":"fixed V32 potential range cells; no actual behavior inference"}
    save(out)
    h=json.loads((ROOT/"v32_latitude/latitude_results.json").read_text())["inputs_sha256"]
    ds={k:load(k,h[k]) for k in ("primary","broad")}
    receipt={}
    names,R,shape,_,_=v.read_ranges(receipt); assert len(names)==1141
    w=v.wing(receipt);a,b,_=v.acquire(receipt)
    broad=v.mapping(a,b,names,w,receipt).sort_index()
    tabs={"primary":broad.loc[broad.index.intersection(w.index)].sort_index(),"broad":broad}
    assert len(tabs["primary"])==234 and len(broad)==1034
    raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
    m=pd.read_csv(Path("phylacine")/META);family=dict(zip(m["Binomial.1.2"].str.strip().str.casefold(),m["Family.1.2"].str.strip().str.casefold()))
    assert all(isinstance(family[n],str) and family[n] for n in broad.index)
    out["source_receipt"]=receipt;out["cohorts"]={};resp={}
    for k in tabs:
        out["cohorts"][k],resp[k]=evaluate(k,ds[k],tabs[k],names,R,shape,family)
        save(out)
    out["common_cells"]={}
    keys={k:{tuple(v):i for i,v in enumerate(ds[k]["rc"])} for k in ds}
    shared=sorted(set(keys["primary"])&set(keys["broad"]));assert len(shared)==6227
    for kind in resp["primary"]:
        rows=[cell for cell in shared if all(resp[k][kind][1][keys[k][cell]] for k in ds)]
        out["common_cells"][kind]={"cells":len(rows),"slopes":{},"transfer":{}}
        for k,d in ds.items():
            y,ok=resp[k][kind];mask=np.zeros(len(ok),bool)
            mask[[keys[k][cell] for cell in rows]]=True
            out["common_cells"][kind]["slopes"][k]=desc(d,y,mask,v.STRATA)
            out["common_cells"][kind]["transfer"][k]=transfers(d,y,mask)
    out["status"]="COMPLETE";save(out)
    summary={}
    for k,record in out["cohorts"].items():
        summary[k]={"family":{g:{r:{n:round(z,3) for n,z in q.get("slopes_pp_per_10deg",{}).items() if n in ("total","family_mean","within_family","family_pteropodidae","family_phyllostomidae")} for r,q in rec.items()} for g,rec in record["family_decomposition"].items()},
        "conditional":{kind:{"cells":q["cells"],"aerial_slopes":{g:{r:round(z["slopes_pp_per_10deg"]["A"],3) if "slopes_pp_per_10deg" in z else None for r,z in rr.items()} for g,rr in q["slopes"].items()},
        "transfer":{g:z.get("comparisons",z["status"]) for g,z in q["transfer"].items()}} for kind,q in record["conditional"].items()}}
    for k,rec in out["common_cells"].items():
        summary["common_"+k]={"cells":rec["cells"],"aerial_slopes":{tag:{g:{r:round(z["slopes_pp_per_10deg"]["A"],3) if "slopes_pp_per_10deg" in z else None for r,z in rr.items()} for g,rr in s.items()} for tag,s in rec["slopes"].items()},"transfer":{tag:{g:z.get("comparisons",z["status"]) for g,z in ss.items()} for tag,ss in rec["transfer"].items()}}
    print("INSECT_RESULT="+json.dumps(summary,allow_nan=False),flush=True)
if __name__=="__main__":main()
