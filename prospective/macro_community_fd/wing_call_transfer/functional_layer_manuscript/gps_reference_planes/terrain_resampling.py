#!/usr/bin/env python3
"""Common-anchor, no-interpolation resampling of two high-frequency GPS panels."""
import argparse,csv,hashlib,io,json,math
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import wall_to_wall as wall
import source_preflight as pre
import partial_response as part

HERE=Path(__file__).resolve().parent
LAGS=(1,30,60,180,300)
TOL={1:1,30:2,60:3,180:5,300:5}
SCHEMES=[("1_vs_"+str(k),(1,k)) for k in LAGS[1:]]+[("nested_all",LAGS)]
MODELS=("Z0","G1","shared","separate")
def need(x,msg):
    if not x:raise ValueError(msg)
def qtile(x,w):
    order=np.argsort(x);v=x[order];c=np.cumsum(w[order]);c/=c[-1]
    return v[np.searchsorted(c,[.05,.25,.5,.75,.95])].tolist()

def raw_source(s,old,report):
    raw=wall.get(s["url"],180);meta=pre.inventory(raw,s)
    need(meta["sha256"]==old["raw_sha256"],"raw digest replay")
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
    xyz=[];ts=[];zr=[];who=[];seqs=[];original=[];sessions=[]
    for i,seq in by.items():
        seq.sort();base=len(ts);dup=Counter(r[0] for r in seq)
        ts.extend(r[0].timestamp() for r in seq);xyz.extend(r[1:3] for r in seq)
        zr.extend(r[3] for r in seq);who.extend([i]*len(seq))
        # Exact previous native pair rule; preserve its order and duplicate handling.
        k=0
        while k+1<len(seq):
            a,b=seq[k:k+2];dt=(b[0]-a[0]).total_seconds()
            if dup[a[0]]==dup[b[0]]==1 and 0<dt<=1800 and 2<=pre.distance(a[1:3],b[1:3])/dt<=60:
                original.append((base+k,base+k+1));k+=2
            else:k+=1
        u=[base+j for j,r in enumerate(seq) if dup[r[0]]==1]
        if u:
            times=np.array([ts[j] for j in u]);parts=np.split(np.asarray(u,int),np.flatnonzero(np.diff(times)>5)+1)
            sessions.extend(a for a in parts if len(a)>=2)
    need(len(original)==old["candidate_pairs"]==meta["counts"]["nonoverlapping_movement_candidate_pairs"],"original pair count replay")
    report.update(raw_sha256=meta["sha256"],raw_rows=meta["rows"],retained_fixes=len(ts),source_individuals=len(by),
                  original_candidate_pairs=len(original),continuity_segments=len(sessions),
                  duplicate_timestamp_rows=sum(len(v) for v in by.values())-sum(len(a) for a in sessions),
                  numeric_height_values_parsed=False)
    # duplicate count above also includes singleton continuity segments, label separately below.
    report["duplicate_or_singleton_rows"]=report.pop("duplicate_timestamp_rows")
    return np.asarray(xyz,float),np.asarray(ts,float),zr,np.asarray(who),np.asarray(original,int),sessions

def make_windows(xy,t,sessions,lags):
    out=[]
    for seq in sessions:
        times=t[seq];k=0
        while k+1<len(seq):
            ends=[]
            for lag in lags:
                target=times[k]+lag;j=int(np.searchsorted(times,target,side="left"))
                candidates=[a for a in (j-1,j) if k<a<len(seq)]
                if not candidates:break
                j=min(candidates,key=lambda a:(abs(times[a]-target),times[a]))
                dt=times[j]-times[k]
                if dt<=0 or abs(dt-lag)>TOL[lag]+1e-7:break
                speed=pre.distance(xy[seq[k]],xy[seq[j]])/dt
                if not 2<=speed<=60:break
                ends.append(j)
            if len(ends)==len(lags) and len(set(ends))==len(ends):
                out.append([seq[k],*[seq[j] for j in ends]])
                k=max(ends)+1
            else:k+=1
    return np.array(out,dtype=int).reshape(-1,len(lags)+1)

def fit(g,y,ids,mult=None):
    b,grad=part.fit(np.asarray(g)[:,None],np.asarray(y),ids,1,mult)
    return float(b[0]),grad

def paired_contrast(v):
    v=np.asarray(v,float);n=len(v);rng=np.random.default_rng(20261203)
    b=v[rng.integers(n,size=(4999,n))].mean(1);omit=(v.sum()-v)/(n-1)
    return {"gain":float(v.mean()),"interval":np.quantile(b,[.025,.975]).tolist(),"positive_individuals":int((v>0).sum()),"individuals":n,
            "omit_range":[float(omit.min()),float(omit.max())]}

def analyze(W,lags,xy,t,Z,G,who,label,boot=True):
    n=len(W);r={"scheme":label,"lags":list(lags),"candidate_windows":n,"status":"SUPPORT_STOP"}
    if n==0:return r
    complete=np.isfinite(Z[W]).all(1)&np.isfinite(G[W]).all(1)
    r.update(complete_windows=int(complete.sum()),complete_fraction=float(complete.mean()),
             candidate_individuals=len(set(who[W[:,0]])))
    uid=who[W[:,0]]
    c=Counter(uid[complete]);ids=[i for i,v in c.items() if v>=20]
    W=W[complete&np.isin(uid,ids)];uid=who[W[:,0]]
    r.update(eligible_windows=len(W),eligible_individuals=len(ids))
    if complete.mean()<.8 or len(W)<100 or len(ids)<3:
        r["stop_reason"]="coverage/window/individual count";return r
    need(len(np.unique(W))==W.size,"shared endpoint within scheme")
    need(np.all(who[W]==uid[:,None]),"mixed individuals")
    g=G[W[:,1:]]-G[W[:,0,None]];y=Z[W[:,1:]]-Z[W[:,0,None]]
    d=t[W[:,1:]]-t[W[:,0,None]];w=part.wt(uid);k=len(lags)
    r["actual_lag_quantiles_s"]=[qtile(d[:,j],w) for j in range(k)]
    r["abs_terrain_delta_quantiles_m"]=[qtile(abs(g[:,j]),w) for j in range(k)]
    rms=np.sqrt(w@(g*g));r["terrain_rms_m"]=rms.tolist()
    # All comparisons require support for both/all slopes; no weak-slope rescue.
    if np.any(rms<=1):
        r["stop_reason"]="terrain predictor RMS <=1m";return r
    b=[];maxgrad=0
    for j in range(k):
        v,grad=fit(g[:,j],y[:,j],uid);b.append(v);maxgrad=max(maxgrad,grad)
    shared,grad=fit(g.ravel(),y.ravel(),np.repeat(uid,k));maxgrad=max(maxgrad,grad)
    r.update(status="EVALUATED",beta=b,beta_shared=shared,long_minus_short=[v-b[0] for v in b[1:]])
    rng=np.random.default_rng(20261203);bs=[];bstop=0
    if boot:
        u=sorted(set(uid))
        for _ in range(999):
            cnt=Counter(rng.choice(u,len(u),replace=True))
            try:bs.append([fit(g[:,j],y[:,j],uid,cnt)[0] for j in range(k)])
            except ValueError:bstop+=1
        if bs:
            bs=np.asarray(bs)
            r["beta_interval"]=np.quantile(bs,[.025,.975],axis=0).T.tolist()
            r["contrast_interval"]=np.quantile(bs[:,1:]-bs[:,0,None],[.025,.975],axis=0).T.tolist()
        r["bootstrap_valid"]=len(bs);r["bootstrap_stop"]=bstop
    # LOIO: full biological individual removed; no empty folds for the four-animal source.
    units=[];fold_stops=0;perlag=[];fold_replay=[]
    for i in sorted(set(uid)):
        te=uid==i;tr=~te
        if len(set(uid[tr]))<3 or tr.sum()<60:
            fold_stops+=1;continue
        try:
            bb=[]
            for j in range(k):
                a,grad=fit(g[tr,j],y[tr,j],uid[tr]);bb.append(a);maxgrad=max(maxgrad,grad)
            c,grad=fit(g[tr].ravel(),y[tr].ravel(),np.repeat(uid[tr],k));maxgrad=max(maxgrad,grad)
        except ValueError:
            fold_stops+=1;continue
        need(not set(uid[tr]).intersection(uid[te]),"held individual leakage")
        pr=np.stack([np.zeros_like(g[te]),g[te],c*g[te],g[te]*np.array(bb)],axis=2)
        e=np.abs(y[te,:,None]-pr);a=e.mean(0);perlag.append(a);units.append(a.mean(0))
        fold_replay.append({"test_windows":int(te.sum()),"train_windows":int(tr.sum()),"beta":bb,"shared":c})
    r["max_gradient"]=maxgrad
    if len(units)<3:
        r["prediction"]={"status":"SUPPORT_STOP","held_individuals":len(units),"fold_stops":fold_stops};return r
    U=np.asarray(units);A=np.asarray(perlag);mae=U.mean(0)
    cs=paired_contrast(U[:,2]-U[:,3]);cz=paired_contrast(U[:,0]-U[:,3])
    r["prediction"]={"status":"SCORED" if len(U)==len(ids) else "SCORED_SUPPORT_LIMITED","held_individuals":len(U),"fold_stops":fold_stops,
        "MAE":dict(zip(MODELS,mae.tolist())),"MAE_by_lag":[dict(zip(MODELS,v)) for v in A.mean(0).tolist()],
        "shared_minus_separate":cs,"Z0_minus_separate":cz,"positive_both":int(((U[:,3]<U[:,2])&(U[:,3]<U[:,0])).sum()),
        "folds":fold_replay,"weight_replay_error":float(np.max(np.abs(A.mean((0,1))-mae)))}
    return r

def selftest():
    t=np.arange(0,1001,dtype=float);xy=np.column_stack([t*.00004,np.zeros(len(t))])
    seq=[np.arange(len(t))]
    W=make_windows(xy,t,seq,(1,30,60,180,300))
    need(W.shape==(3,6),"nested synthetic count")
    need(np.array_equal(t[W[:,1:]]-t[W[:,0,None]],np.tile(np.array(LAGS),(3,1))),"exact target lags")
    need(len(np.unique(W))==W.size,"nonoverlap synthetic")
    g=np.arange(120,dtype=float)+3;y=.7*g;ids=np.repeat(np.arange(4),30)
    b,_=fit(g,y,ids);need(abs(b-.7)<1e-5,"fit synthetic")

def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",required=True,choices=["phyllostomus_2016","pteropus_poliocephalus"]);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    s=next(x for x in json.loads((HERE/"sources.json").read_text())["sources"] if x["id"]==a.panel)
    old=next(r for r in json.loads((HERE/"terrain_macro_receipts.json").read_text())["receipts"] if r["panel"]==a.panel)
    r={"panel":a.panel,"taxon":s["taxon"],"status":"START","analyses":[]}
    try:
        selftest();xy,t,zraw,who,orig,sessions=raw_source(s,old,r)
        # Window selection is outcome-blind and before map/height parsing.
        candidates={label:make_windows(xy,t,sessions,lags) for label,lags in SCHEMES}
        r["candidate_window_support"]=[{"scheme":label,"windows":len(candidates[label]),"individuals":len(set(who[candidates[label][:,0]]))} for label,_ in SCHEMES]
        need(len({tuple(v) for v in np.floor(xy).astype(int)})<=30,"tile budget")
        G=wall.raster_join(xy,"G",r)
        old_tiles={v["tile"]:v["file_sha256"] for v in old["G_tiles"]}
        new_tiles={v["tile"]:v["file_sha256"] for v in r["G_tiles"]}
        need(all(new_tiles.get(k)==v for k,v in old_tiles.items()),"original terrain file digest")
        N08=wall.geoid(xy,"us_nga_egm08_25.tif",r);N96=wall.geoid(xy,"us_nga_egm96_15.tif",r)
        for name in ("us_nga_egm08_25.tif","us_nga_egm96_15.tif"):
            need(r[name]["file_sha256"]==old[name]["file_sha256"],"geoid digest")
        # Only now open numeric GPS heights.
        Z=np.array([pre.number(v) if pre.number(v) is not None else np.nan for v in zraw])
        r["numeric_height_values_parsed"]=True
        dif=lambda v:v[orig[:,1]]-v[orig[:,0]]
        g,y= dif(G[:,0]),dif(Z);uid=who[orig[:,0]]
        m=part.eligible_mask(g[:,None],y,uid,np.isfinite(G[orig,0]).all(1))
        oldn=next(x for x in old["analyses"] if x["setting"]=="native_all")
        need(m.sum()==oldn["pairs"] and len(set(uid[m]))==oldn["individuals"],"native roster replay")
        w=part.wt(uid[m]);err=max(abs(w@abs(y[m])-oldn["grid"]["mae"][200]),abs(w@abs(y[m]-g[m])-oldn["grid"]["mae"][300]))
        need(err<1e-7,"native fixed score replay")
        r["native_replay"]={"pairs":int(m.sum()),"individuals":len(set(uid[m])),"max_error":float(err)}
        for label,lags in SCHEMES:
            for surface,gg,zz in [("native",G[:,0],Z),("neighborhood",G[:,1],Z)]:
                q=analyze(candidates[label],lags,xy,t,zz,gg,who,label);q["surface"]=surface;r["analyses"].append(q)
            if label=="1_vs_300":
                q=analyze(candidates[label],lags,xy,t,Z+N96-N08,G[:,0],who,label);q["surface"]="EGM96_assumed";r["analyses"].append(q)
        r["status"]="RESAMPLING_EVALUATED"
    except Exception as e:
        r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):r["reason"]=str(e)[:150]
    a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("TERRAIN_RESAMPLING_RESULT "+json.dumps(r,allow_nan=False,separators=(",",":")),flush=True)
if __name__=="__main__":main()
