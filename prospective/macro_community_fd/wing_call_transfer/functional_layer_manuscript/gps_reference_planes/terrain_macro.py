#!/usr/bin/env python3
"""Nine-panel mapped-terrain response with source-fixed movement rules, no raw locations exported."""
import argparse,csv,hashlib,io,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
from pyproj import Transformer
from scipy.spatial import cKDTree
import wall_to_wall as wall
import source_preflight as pre
import partial_response as part
import nyctalus_extension as nyc

HERE=Path(__file__).resolve().parent
MODELS=["Z0","G1","Fg"]
BGRID=np.arange(-200,201,dtype=float)/100

def need(x,msg):
    if not x:raise ValueError(msg)

def read_pairs(s,report):
    if s["id"]=="nyctalus_noctula":
        xy,z,ids=nyc.source(report)
        need(len(ids)==2707,"Nyctalus pair replay")
        return xy,z,ids
    raw=wall.get(s["url"],120)
    rec=pre.inventory(raw,s)
    expected=rec["counts"]["nonoverlapping_movement_candidate_pairs"]
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
    cols={pre.norm(k):k for k in reader.fieldnames}
    def val(r,k):return r.get(cols.get(pre.norm(k),""),"") or ""
    by=defaultdict(list)
    for r in reader:
        if val(r,"visible").strip().lower() in pre.FALSE or any(val(r,k).strip().lower() in pre.TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier")):continue
        i=val(r,s["iid"]).strip();t=pre.time(val(r,s["time"]))
        x,y=(pre.number(val(r,k)) for k in s["xy"]);z=val(r,s["height"])
        if not pre.present(i) or t is None or x is None or y is None or not(-180<=x<=180 and -90<=y<=90) or not pre.present(z):continue
        by[i].append((t,x,y,z))
    xy=[];z=[];ids=[]
    for i,seq in by.items():
        seq.sort();dup=Counter(r[0] for r in seq);k=0
        while k+1<len(seq):
            a,b=seq[k:k+2];dt=(b[0]-a[0]).total_seconds()
            if dup[a[0]]==dup[b[0]]==1 and 0<dt<=1800 and 2<=pre.distance(a[1:3],b[1:3])/dt<=60:
                xy.extend([a[1:3],b[1:3]]);z.extend([a[3],b[3]]);ids.append(i);k+=2
            else:k+=1
    need(len(ids)==expected,"pair count replay")
    report.update(raw_sha256=rec["sha256"],raw_rows=rec["rows"],date_start=rec["date_start"],date_end=rec["date_end"],
                  native_height_present=rec["counts"]["native_height_present"],candidate_pairs=len(ids),
                  candidate_individuals=len(set(ids)),numeric_height_values_parsed=False)
    return np.asarray(xy,float),z,np.asarray(ids)

def fit(g,y,ids,mult=None):
    b,grad=part.fit(g[:,None],y,ids,1,mult)
    return float(b[0]),grad

def group_stat(err,ids,grp):
    W=part.group_scores(err,ids,grp)
    pair=Counter(zip(grp,ids));ng=Counter(k for k,i in pair)
    weights=np.array([1/(len(ng)*ng[k]*pair[k,i]) for k,i in zip(grp,ids)])
    replay=float(np.max(np.abs(weights@err-W.mean(0))))
    need(replay<1e-7,"weight replay")
    d=W[:,0]-W[:,2];f=W[:,1]-W[:,2]
    rng=np.random.default_rng(20261203)
    def contrast(v):
        n=len(v);bb=v[rng.integers(n,size=(4999,n))].mean(1)
        omit=(v.sum()-v)/(n-1) if n>1 else None
        return {"gain":float(v.mean()),"interval":np.quantile(bb,[.025,.975]).tolist(),"positive_units":int((v>0).sum()),"units":n,
                "omit_range":[float(omit.min()),float(omit.max())] if omit is not None else None}
    return {"MAE":dict(zip(MODELS,W.mean(0).tolist())),
            "RMSE":dict(zip(MODELS,np.sqrt(part.group_scores(err*err,ids,grp).mean(0)).tolist())),
            "Z0_minus_Fg":contrast(d),"G1_minus_Fg":contrast(f),"weight_replay_error":replay}

def analyze(g,y,ids,xy,label,curves=False):
    n=len(y);uid=sorted(set(ids),key=lambda i:hashlib.sha256(str(i).encode()).hexdigest())
    if n<100 or len(uid)<3:return {"setting":label,"status":"SUPPORT_STOP","pairs":n,"individuals":len(uid)}
    w=part.wt(ids);rms=float(np.sqrt(w@(g*g)))
    if rms<=1:return {"setting":label,"status":"PREDICTOR_SUPPORT_STOP","pairs":n,"individuals":len(uid),"delta_G_rms":rms}
    b,grad=fit(g,y,ids);ols=float((w*g)@y/(w@g**2))
    rng=np.random.default_rng(20261203);boot=[];bstop=0
    for j in range(999):
        try:v,_=fit(g,y,ids,Counter(rng.choice(uid,len(uid),replace=True)));boot.append(v)
        except ValueError:bstop+=1
    result={"setting":label,"status":"EVALUATED","pairs":n,"individuals":len(uid),"delta_G_rms":rms,
            "delta_G_sd":float(np.sqrt(w@((g-w@g)**2))),"full_beta":b,"ols_beta":ols,"bootstrap_valid":len(boot),
            "bootstrap_stop":bstop,"beta_interval":np.quantile(boot,[.025,.975]).tolist() if boot else None,"validation":{}}
    if curves:
        def curve(b):
            r=np.abs(y-b*g);h=np.where(r<=30,r*r/2,30*(r-15))/900
            return float(w@h),float(w@r)
        result["grid"]={"beta":BGRID.tolist(),"huber":[0.]*len(BGRID),"mae":[0.]*len(BGRID)}
        for i,t in enumerate(BGRID):
            result["grid"]["huber"][i],result["grid"]["mae"][i]=curve(t)
    lon,lat=np.median(xy.reshape(-1,2),axis=0)
    zone=min(60,max(1,int((lon+180)//6)+1));epsg=(32600 if lat>=0 else 32700)+zone
    trf=Transformer.from_crs(4326,epsg,always_xy=True)
    px,py=trf.transform(xy[:,:,0],xy[:,:,1]);pt=np.stack([px,py],axis=-1)
    bij=np.floor(pt.mean(1)/2000).astype(int);blocks=np.array([f"{a}:{b}" for a,b in bij])
    fmap={v:i%5 for i,v in enumerate(uid)};ifold=np.array([fmap[i] for i in ids])
    result["blocks"]=len(set(blocks))
    spatial=[]
    for block in sorted(set(blocks)):
        te=blocks==block
        if te.sum()<10:continue
        tree=cKDTree(pt[te].reshape(-1,2))
        dist=tree.query(pt.reshape(-1,2),k=1)[0].reshape(-1,2)
        ok=(~te)&(dist>500).all(1)
        # This is precisely the shared endpoint-buffer rule; no raw coordinates retained.
        need(not np.any(ok&te) and np.all(dist[ok]>500),"space leakage")
        spatial.append((ok,te,block))
    for split in ["individual","spatial","joint"]:
        if split=="individual":folds=[(ifold!=i,ifold==i) for i in range(5)]
        elif split=="spatial":folds=[(ok,te) for ok,te,_ in spatial]
        else:folds=[(ok&(ifold!=i),te&(ifold==i)) for ok,te,_ in spatial for i in range(5) if (te&(ifold==i)).sum()>=5]
        P=np.full((n,3),np.nan);held=np.zeros(n,bool);stops=Counter();fold_b=[];fold_gains=[]
        for tr,te in folds:
            if not part.foldgate(tr,te,ids,blocks,split!="individual"):
                stops["insufficient_train_test"]+=1;continue
            need(not np.any(tr&te) and not np.any(held&te),"overlapping tests")
            if split!="spatial":need(not set(ids[tr]).intersection(ids[te]),"identity leak")
            try:v,gr=fit(g[tr],y[tr],ids[tr])
            except ValueError as e:stops[str(e)]+=1;continue
            grad=max(grad,gr);fold_b.append(v)
            pr=np.column_stack([np.zeros(te.sum()),g[te],v*g[te]])
            er=np.abs(pr-y[te,None]);ww=part.wt(ids[te])
            fold_gains.append(float(ww@(er[:,0]-er[:,2])))
            P[te]=pr;held[te]=True
        if not held.any():
            result["validation"][split]={"status":"SUPPORT_STOP","folds":0,"stops":dict(stops)};continue
        grp=ids[held] if split=="individual" else blocks[held];sc=group_stat(np.abs(P[held]-y[held,None]),ids[held],grp)
        coverage=float(held.mean());nb=len(set(blocks[held]));ni=len(set(ids[held]))
        ok=coverage>=(.95 if split=="individual" else .70) and (split=="individual" or nb>=5 and ni>=10)
        c=sc["Z0_minus_Fg"];passed=ok and c["gain"]>0 and c["interval"][0]>0 and c["positive_units"]>=math.ceil(.8*c["units"]) and c["omit_range"] is not None and c["omit_range"][0]>0
        result["validation"][split]={"status":"SCORED" if ok else "SCORED_SUPPORT_LIMITED","coverage":coverage,"pairs":int(held.sum()),"individuals":ni,"blocks":nb,
              "folds":len(fold_b),"positive_folds":sum(v>0 for v in fold_gains),"beta_minmax":[min(fold_b),max(fold_b)],"stops":dict(stops),**sc,"ground_pass":bool(passed)}
    result["max_gradient"]=grad
    return result

def selftest():
    rng=np.random.default_rng(12);g=rng.normal(size=120)*20;ids=np.repeat(np.arange(6),20);y=.65*g
    b,gr=fit(g,y,ids);need(abs(b-.65)<1e-5,"scalar fit")
    x=np.array([1.,2.,3.,4.]);w=part.wt(np.array(["a","a","a","b"]));need(abs(w@x-3)<1e-12,"equal individual weights")

def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    s=next(x for x in json.loads((HERE/"sources.json").read_text())["sources"] if x["id"]==a.panel)
    report={"panel":a.panel,"taxon":s["taxon"],"marine_control":bool(s.get("marine_control",False)),"status":"START","analyses":[],"numeric_height_values_parsed":False}
    try:
        selftest()
        xy,zraw,ids=read_pairs(s,report);report["candidate_pairs"]=len(ids)
        need(len(ids)>=100,"movement support")
        tiles={tuple(v) for v in np.floor(xy).astype(int)};report["terrain_tiles"]=len(tiles)
        if len(tiles)>30:
            report["status"]="TILE_BUDGET_STOP"
        else:
            G=wall.raster_join(xy,"G",report)
            good=np.isfinite(G[:,0]).reshape(-1,2).all(1)
            report.update(valid_surface_pairs=int(good.sum()),surface_coverage=float(good.mean()))
            if good.mean()<.8:report["status"]="SURFACE_SUPPORT_STOP"
            elif good.sum()<100 or sum(n>=20 for n in Counter(ids[good]).values())<3:report["status"]="INDIVIDUAL_SUPPORT_STOP"
            else:
                N08=wall.geoid(xy,"us_nga_egm08_25.tif",report)
                z=np.array([pre.number(v) if pre.number(v) is not None else np.nan for v in zraw]);report["numeric_height_values_parsed"]=True
                Z=z-N08 if "ellipsoid" in s["height"] else z
                dif=lambda z:z.reshape(-1,2)[:,1]-z.reshape(-1,2)[:,0]
                positive=(G[:,0]>5).reshape(-1,2).all(1)
                settings=[("native_all",0,Z,good),("positive_elevation",0,Z,good&positive),("neighborhood_all",1,Z,np.isfinite(G[:,1]).reshape(-1,2).all(1))]
                if "ellipsoid" not in s["height"]:
                    N96=wall.geoid(xy,"us_nga_egm96_15.tif",report);settings.append(("EGM96_assumed_native_all",0,Z+N96-N08,good))
                for label,j,z,mask in settings:
                    g=dif(G[:,j]);y=dif(z);m=part.eligible_mask(g[:,None],y,ids,mask)
                    report["analyses"].append(analyze(g[m],y[m],ids[m],xy.reshape(-1,2,2)[m],label,label=="native_all"))
                report["status"]="TERRAIN_MACRO_EVALUATED"
    except Exception as e:
        report.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):report["reason"]=str(e)[:150]
    a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("TERRAIN_MACRO_RESULT "+json.dumps(report,allow_nan=False),flush=True)
if __name__=="__main__":main()
