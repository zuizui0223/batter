#!/usr/bin/env python3
"""Reproduce pinned surfaces, fit partial tracking on genuinely held-out individuals/space."""
import argparse, hashlib, json, math
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from pyproj import Transformer
import arcgis_wall_to_wall as arc
import wall_to_wall as wall
import source_preflight as pre

HERE=Path(__file__).resolve().parent
MODELS=["Z0","G1","C1","Fg","Fgc"]
DELTA=30.
def need(x,m):
    if not x: raise ValueError(m)
def wt(ids,mult=None):
    n=Counter(ids); w=np.array([(1 if mult is None else mult.get(i,0))/n[i] for i in ids],float)
    return w/w.sum()
def huber_obj(theta,X,y,w):
    r=X@theta-y; a=np.abs(r); s=np.where(a<=DELTA,r*r/2,DELTA*(a-DELTA/2))
    return float(w@s/DELTA**2), X.T@(w*np.clip(r,-DELTA,DELTA))/DELTA**2
def fit(X,y,ids,k,mult=None):
    X=np.asarray(X[:,:k],float); w=wt(ids,mult)
    scale=np.sqrt(w@(X*X))
    need(np.all(scale>1),"low predictor RMS")
    Q=X/scale
    need(np.linalg.matrix_rank(Q[w>0])==k,"rank")
    if k==2:
        cor=float(w@(Q[:,0]*Q[:,1]))
        need(abs(cor)<.98,"uncentered correlation")
    fun=lambda t:huber_obj(t,Q,y,w)
    z=minimize(fun,np.zeros(k),jac=True,method="BFGS",options={"gtol":1e-9,"maxiter":250})
    grad=float(np.max(np.abs(fun(z.x)[1])))
    need(np.isfinite(z.x).all() and grad<1e-7,"optimizer gradient")
    return z.x/scale,grad
def group_scores(err,ids,group):
    # One independent scoring unit per group; equal individuals within spatial group.
    v=[];keys=np.unique(group)
    for g in keys:
        ix=group==g
        v.append(np.mean([err[ix&(ids==i)].mean(0) for i in np.unique(ids[ix])],0))
    return np.array(v)
def contrasts(W):
    rng=np.random.default_rng(20261203);out={}
    for a,b in [(0,3),(0,4),(1,3),(2,4),(3,4),(0,1),(1,2)]:
        d=W[:,a]-W[:,b];n=len(d)
        bb=d[rng.integers(n,size=(4999,n))].mean(1)
        omit=(d.sum()-d)/(n-1) if n>1 else np.array([np.nan])
        out[MODELS[a]+"_minus_"+MODELS[b]]={"gain":float(d.mean()),"interval":np.quantile(bb,[.025,.975]).tolist(),
            "positive_units":int((d>0).sum()),"units":n,"omit_range":[float(omit.min()),float(omit.max())] if n>1 else None}
    return out
def predict(X,bg,bc):
    return np.column_stack([np.zeros(len(X)),X[:,0],X.sum(1),X[:,0]*bg[0],X@bc])
def eligible_mask(X,y,ids,mask):
    m=mask&np.isfinite(y)&np.isfinite(X).all(1)
    c=Counter(ids[m]);return m&np.isin(ids,[i for i,n in c.items() if n>=20])
def foldgate(tr,te,ids,blocks,needblocks):
    return tr.sum()>=100 and len(set(ids[tr]))>=3 and (not needblocks or len(set(blocks[tr]))>=3) and te.sum()>0
def analyze(X,y,ids,xy,setting):
    n=len(y);need(n>=100 and len(set(ids))>=3,"analysis support")
    # Fixed UTM grid based on coordinates only.
    lon,lat=np.median(xy.reshape(-1,2),axis=0)
    zone=int((lon+180)//6)+1
    crs=(32600 if lat>=0 else 32700)+min(60,max(1,zone))
    trf=Transformer.from_crs(4326,crs,always_xy=True)
    px,py=trf.transform(xy[:,:,0],xy[:,:,1])
    pt=np.stack([px,py],axis=-1);mid=pt.mean(1)
    block_ij=np.floor(mid/2000).astype(int)
    blocks=np.array([f"{a}:{b}" for a,b in block_ij])
    uid=sorted(set(ids),key=lambda i:hashlib.sha256(str(i).encode()).hexdigest())
    fmap={i:j%5 for j,i in enumerate(uid)};ifold=np.array([fmap[i] for i in ids])
    bfull,gfull=fit(X,y,ids,2);bg,gg=fit(X,y,ids,1)
    w=wt(ids);ols=np.linalg.lstsq(X*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0]
    rng=np.random.default_rng(20261203);bs=[];bstop=0
    for j in range(999):
        count=Counter(rng.choice(uid,size=len(uid),replace=True))
        try:
            b,_=fit(X,y,ids,2,count);bs.append(b)
        except ValueError:bstop+=1
    full={"beta_ground_only":bg.tolist(),"beta_both":bfull.tolist(),"ols_both":ols.tolist(),"bootstrap_valid":len(bs),
          "bootstrap_stop":bstop,"bootstrap_95":np.quantile(np.array(bs),[.025,.975],axis=0).T.tolist() if bs else None}
    maxgrad=max(gfull,gg); results={}
    for split in ["individual","spatial","joint"]:
        foldlist=[]
        if split=="individual":
            for i in range(5):
                te=ifold==i;foldlist.append((~te,te,"I"+str(i),None))
        else:
            for block in sorted(set(blocks)):
                allte=blocks==block
                if allte.sum()<10:continue
                tree=cKDTree(pt[allte].reshape(-1,2));distance=tree.query(pt.reshape(-1,2),k=1)[0].reshape(-1,2)
                space_ok=(~allte)&(distance>500).all(1)
                if split=="spatial":
                    foldlist.append((space_ok,allte,block,distance))
                else:
                    for i in range(5):
                        te=allte&(ifold==i)
                        if te.sum()>=5:foldlist.append((space_ok&(ifold!=i),te,block,distance))
        preds=np.full((n,len(MODELS)),np.nan);held=np.zeros(n,bool);stops=Counter();foldstats=[]
        for tr,te,group,dist in foldlist:
            if not foldgate(tr,te,ids,blocks,split!="individual"):
                stops["insufficient_train_test"]+=1;continue
            need(not np.any(tr&te) and not np.any(held&te),"fold overlap")
            if split!="spatial":need(not set(ids[tr]).intersection(ids[te]),"identity leakage")
            if split!="individual":need((dist[tr]>500).all(),"endpoint leakage")
            try:
                bg,g1=fit(X[tr],y[tr],ids[tr],1);bc,g2=fit(X[tr],y[tr],ids[tr],2)
            except ValueError as e:
                # Numeric failure or structural predictor collinearity stops the whole fit,
                # never choose a model based on held outcome.
                stops[str(e)]+=1;continue
            maxgrad=max(maxgrad,g1,g2);p=predict(X[te],bg,bc);preds[te]=p;held[te]=True
            foldstats.append({"train_pairs":int(tr.sum()),"test_pairs":int(te.sum()),"train_individuals":len(set(ids[tr])),
                              "test_individuals":len(set(ids[te])),"beta_both":bc.tolist()})
        if not held.any():
            results[split]={"status":"SUPPORT_STOP","stops":dict(stops),"folds":0};continue
        e=np.abs(preds[held]-y[held,None]);group=ids[held] if split=="individual" else blocks[held]
        W=group_scores(e,ids[held],group);M=group_scores(e*e,ids[held],group)
        # independent direct weight construction for score reconstruction
        ngrp=Counter(group);pairs=Counter(zip(group,ids[held]));ngid=Counter(g for g,i in pairs)
        ww=np.array([1/(len(ngrp)*ngid[g]*pairs[g,i]) for g,i in zip(group,ids[held])])
        replay=float(np.max(np.abs(ww@e-W.mean(0))))
        need(replay<1e-8,"aggregation replay")
        coverage=float(held.mean());nblock=len(set(blocks[held]));ni=len(set(ids[held]))
        support=coverage>=(.95 if split=="individual" else .70) and (split=="individual" or nblock>=5 and ni>=10)
        gain=contrasts(W);c=gain["Fg_minus_Fgc"];fmean=W.mean(0)
        passed=support and c["gain"]>0 and c["interval"][0]>0 and c["positive_units"]>=math.ceil(.8*c["units"]) and c["omit_range"] is not None and c["omit_range"][0]>0 and fmean[4]<min(fmean[0],fmean[2])
        results[split]={"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","coverage":coverage,"pairs":int(held.sum()),"individuals":ni,"blocks":nblock,
                        "folds":len(foldstats),"stops":dict(stops),"MAE":dict(zip(MODELS,fmean.tolist())),"RMSE":dict(zip(MODELS,np.sqrt(M.mean(0)).tolist())),
                        "contrasts":gain,"incremental_canopy_pass":bool(passed),"weight_replay_error":replay,"fold_stats":foldstats}
    return {"setting":setting,"pairs":n,"individuals":len(uid),"blocks":len(set(blocks)),"full_fit":full,"validation":results,"max_gradient":maxgrad}
def selftest():
    rng=np.random.default_rng(12);X=rng.normal(size=(120,2))*20;ids=np.repeat(np.arange(6),20);y=X@np.array([.65,-.2])
    b,g=fit(X,y,ids,2);need(np.max(np.abs(b-[.65,-.2]))<1e-5,"fit replay synthetic")
    w=wt(ids);t=np.array([.4,.5]);f,g=huber_obj(t,X,y,w);h=1e-5;fd=[]
    for j in range(2):
        v=np.eye(2)[j]*h;fd.append((huber_obj(t+v,X,y,w)[0]-huber_obj(t-v,X,y,w)[0])/(2*h))
    need(np.max(np.abs(g-fd))<1e-7,"synthetic gradient")
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=list(wall.EXPECTED),required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    report={"panel":a.panel,"status":"START","analyses":[],"numeric_height_values_parsed":False}
    try:
        selftest()
        s=next(s for s in json.loads((HERE/"sources.json").read_text())["sources"] if s["id"]==a.panel)
        old=next(s for s in json.loads((HERE/"wall_to_wall_receipts.json").read_text())["runs"][1]["receipts"] if s["panel"]==a.panel)
        xy,zraw,ids,source_hash=wall.pair_records(s);need(source_hash==old["source_sha256"],"raw hash")
        C=wall.raster_join(xy,"C",report);G=wall.raster_join(xy,"G",report)
        need(wall.sha(C.tobytes())==old["C_service"]["sample_sha256"],"canopy sample hash")
        need(report["G_tiles"]==old["G_tiles"],"ground sample or file hash")
        N08=wall.geoid(xy,"us_nga_egm08_25.tif",report)
        need(report["us_nga_egm08_25.tif"]==old["us_nga_egm08_25.tif"],"geoid hash")
        z=np.array([pre.number(v) if pre.number(v) is not None else np.nan for v in zraw]);report["numeric_height_values_parsed"]=True
        Z=z-N08 if "ellipsoid" in s["height"] else z.copy()
        dif=lambda v:v.reshape(-1,2)[:,1]-v.reshape(-1,2)[:,0]
        xy=xy.reshape(-1,2,2)
        forest=(C[:,0]>=5).reshape(-1,2).all(1)
        settings=[("native_forest",0,Z),("neighborhood_forest",1,Z)]
        if "ellipsoid" not in s["height"]:
            N96=wall.geoid(xy.reshape(-1,2),"us_nga_egm96_15.tif",report)
            need(report["us_nga_egm96_15.tif"]==old["us_nga_egm96_15.tif"],"EGM96 hash")
            settings.append(("EGM96_assumed_native_forest",0,Z+N96-N08))
        # All fixed-score checks before any new partial fit.
        tasks=[];replay={}
        for label,j,z in settings:
            X=np.column_stack([dif(G[:,j]),dif(C[:,j])]);y=dif(z)
            m=eligible_mask(X,y,ids,forest)
            pr=predict(X[m],np.array([1.]),np.array([1.,1.]))[:,:3]
            v=wt(ids[m])@np.abs(pr-y[m,None])
            target=next(o for o in old["scores"] if o["setting"]==label)
            expected=np.array([target["MAE"][k] for k in ["absolute","ground","canopy"]])
            err=float(np.max(np.abs(v-expected)))
            need(err<=1e-7 and m.sum()==target["eligible_pairs"] and len(set(ids[m]))==target["eligible_individuals"],"fixed slope replay "+label)
            replay[label]={"MAE":v.tolist(),"max_error":err,"pairs":int(m.sum())}
            tasks.append((X[m],y[m],ids[m],xy[m],label))
        report["fixed_model_replay"]=replay
        for t in tasks:report["analyses"].append(analyze(*t))
        report["status"]="PARTIAL_RESPONSE_COMPLETE"
    except Exception as e:
        report.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):report["reason"]=str(e)[:150]
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    # No raw coordinates or animal identities; concise complete score receipt.
    print("PARTIAL_RESULT "+json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
