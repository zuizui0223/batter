#!/usr/bin/env python3
import argparse,csv,io,json,hashlib,re,math
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np,pandas as pd
from v4b_acc_join import gps_source,ts,norm,sha,SUP,SUPMD5,get_json,bounded,v1,v2,pre,wall,need
def author_join(g):
    meta=get_json(SUP);need(meta.get("doi","").lower()=="10.3389/fevo.2019.00200.s001","supplement DOI")
    files=[f for f in meta.get("files",[]) if f.get("size")==724418 and f.get("computed_md5")==SUPMD5]
    need(len(files)==1,"supplement file identity")
    f=files[0];u=f.get("downloadUrl") or f.get("download_url")
    need(bool(u),"publisher file URL")
    raw=bounded(u,25_000_000);need(len(raw)==724418 and hashlib.md5(raw).hexdigest()==SUPMD5,"publisher checksum")
    first=list(csv.reader(io.StringIO(raw.decode("utf-8-sig"))))[:8]
    need(any("Supplementary Dataset 1" in x for x in first[0]),"publisher title row")
    good=[]
    for k,row in enumerate(first[1:],1):
        names=[norm(x) for x in row if x.strip()]
        idok=any(re.search(r"(^id$|animal|individual|tag|bat|identifier|^id_)",x) for x in names)
        timeok=any(re.search(r"time|date",x) for x in names)
        labelok=all(re.search(r"[A-Za-z]",x) and not re.match(r"^[0-9]+(?:\.[0-9]+)?$",x) and ts(x) is None for x in row if x.strip())
        if len(names)>=10 and len(set(names))==len(names) and idok and timeok and labelok:good.append(k)
    if len(good)!=1:
        return set(),{"status":"HEADER_STRUCTURE_STOP","source_sha256":sha(raw),"candidate_header_indices":good,"first_record_widths":[len(x) for x in first],"plausible_field_rows":[{"index":k,"labels":row} for k,row in enumerate(first[:4]) if len(row)>=10 and sum(bool(re.fullmatch(r"[A-Za-z_][A-Za-z0-9_. ()/-]{0,60}",x.strip())) for x in row)>=10]}
    header=good[0]
    d=pd.read_csv(io.BytesIO(raw),header=header,dtype=str,keep_default_na=False)
    cols=[str(c) for c in d.columns]
    need(d.shape[0]>0 and len(cols)==len(set(cols)),"supplement table")
    need("indID" in cols and "timestamp" in cols,"publisher exact column names")
    identities=["indID"]
    temporal=["timestamp"]
    times={c:[ts(v) for v in d[c]] for c in temporal}
    # Some supplements have separate ISO date and clock fields.
    for a in temporal:
        for b in temporal:
            if a==b:continue
            if "date" in norm(a) and "time" in norm(b):
                t=[ts(str(x)+"T"+str(y)) for x,y in zip(d[a],d[b])]
                if sum(x is not None for x in t)>=.8*len(d):times[a+"+"+b]=t
    event=g["events"];candidates=[];bestmaps=[]
    for col in identities:
        ids=d[col].str.strip().tolist()
        for field in ["who","tag"]:
            idhits=sum((field,i) in g["index"] for i in ids)
            if idhits==0:continue
            for tcol,tt in times.items():
                matched={};near={};amb=0
                for k,(i,t) in enumerate(zip(ids,tt)):
                    if t is None:continue
                    es=g["index"].get((field,i),[])
                    if not es:continue
                    # small per-animal arrays; no interpolation; exact time integer us.
                    ta=np.array([event[x]["t"] for x in es],dtype=np.int64)
                    a=np.searchsorted(ta,t,side="left");b=np.searchsorted(ta,t,side="right")
                    if b-a==1:matched[k]=es[a]
                    elif b-a>1:amb+=1
                    else:
                        lo=np.searchsorted(ta,t-1000000,side="left");hi=np.searchsorted(ta,t+1000000,side="right")
                        if hi-lo==1:near[k]=es[lo]
                row={"identity_field":col,"gps_key":field,"time_field":tcol,"identity_rows":idhits,"parsed_times":sum(t is not None for t in tt),"exact":len(matched),"unique_within_1s_not_exact":len(near),"ambiguous_exact":amb}
                candidates.append(row);bestmaps.append((row,matched))
    candidates.sort(key=lambda x:(-x["exact"],-x["unique_within_1s_not_exact"],x["identity_field"],x["time_field"]))
    qualified=[(r,m) for r,m in bestmaps if r["exact"]>=.8*len(d)]
    union={};conflict=False
    for r,m in qualified:
        for k,e in m.items():
            if k in union and union[k]!=e:conflict=True
            union[k]=e
    # If multiple table rows map to a single GPS endpoint, count unique only;
    # they are not independent positives. A competing mapping conflict blocks acceptance.
    pos=set(union.values()) if qualified and not conflict else set()
    loncols=[c for c in cols if norm(c) in ("lon","long","longitude","location_long","location_lon")]
    latcols=[c for c in cols if norm(c) in ("lat","latitude","location_lat")]
    spatial=[]
    if pos:
        for a in loncols:
            for b in latcols:
                dist=[]
                for k,e in union.items():
                    x,y=pre.number(d.iloc[k][a]),pre.number(d.iloc[k][b])
                    if x is not None and y is not None and -180<=x<=180 and -90<=y<=90:
                        _,_,z=v2.GEO.inv(x,y,*event[e]["xy"]);dist.append(z)
                if dist:
                    spatial.append({"lon_field":a,"lat_field":b,"pairs":len(dist),"distance_quantiles_m":np.quantile(dist,[0,.5,.95,1]).tolist()})
        # If documented exact coordinate fields exist and contradict exact identity/time, stop.
        if spatial and all(x["distance_quantiles_m"][2]>25 for x in spatial):conflict=True;pos=set()
    r={"header_index_zero_based":header,"source_url":u,"doi":meta["doi"],"bytes":len(raw),"md5":hashlib.md5(raw).hexdigest(),"sha256":sha(raw),"rows":len(d),"fields":cols,"identity_candidates":identities,"time_candidates":list(times),"parsed_time_counts":{k:sum(t is not None for t in v) for k,v in times.items()},"identity_membership":{k:{f:sum((f,i) in g["index"] for i in d[k].str.strip()) for f in ["who","tag"]} for k in identities},"key_support":{c:{"nonempty":int((d[c].str.strip()!="").sum()),"unique":int(d[c].nunique())} for c in set(identities+temporal)},"crosswalks":candidates,"coordinate_diagnostics":spatial,"mapping_conflict":conflict,"accepted_exact_unique_endpoints":len(pos),"accepted_exact_rows":len(union) if pos else 0,"accepted_individuals":len({event[e]["who"] for e in pos}),"status":"EXACT_POSITIVE_ENDPOINTS_ADMITTED" if pos else "AUTHOR_CROSSWALK_STOP"}
    return pos,r


def fit_flight(g,pos):
    ev=g["events"];ps={}
    for a,b in g["pairs"]:
        ea,eb=ev[a],ev[b]
        k=(ea["who"],*ea["xy"],*eb["xy"],eb["t"]-ea["t"])
        ps.setdefault(k,[]).append((a,b))
    # First enforce the pre-environment positive support gate.
    ap=[(a,b) for a,b in g["pairs"] if b in pos and g["prev"].get(b)==a];cnt=Counter(ev[a]["who"] for a,b in ap)
    kept=[(a,b) for a,b in ap if cnt[ev[a]["who"]]>=10]
    r={"candidate_positive_pairs":len(ap),"candidate_positive_individuals":len(cnt),"candidate_after_10_pairs":len(kept),"candidate_after_10_individuals":len({ev[a]["who"] for a,b in kept})}
    if len(kept)<150 or r["candidate_after_10_individuals"]<8:r["status"]="CANDIDATE_SUPPORT_STOP";return r
    sr={};d,status=v2.prep("eidolon",sr)
    need(d is not None,"v2 prep "+status)
    old=json.loads((v1.HERE/"v2_eidolon_receipt.json").read_text())
    need(len(d["ids"])==2102 and len(set(d["ids"]))==35 and sr["raw_sha256"]==old["raw_sha256"] and sr["height_reference_diagnostics"]["exact_counts"]==old["height_reference_diagnostics"]["exact_counts"],"v2 replay")
    mask=[];amb=0
    for xy,i,dt in zip(d["xy"],d["ids"],d["dt"]):
        k=(str(i),*xy.ravel(),round(dt*1e6));p=ps.get(k,[])
        if len(p)!=1:amb+=1;mask.append(False);continue
        a,b=p[0];mask.append(b in pos and g["prev"].get(b)==a)
    mask=np.array(mask,bool);ids=d["ids"];c=Counter(ids[mask]);keep=mask&np.isin(ids,[i for i,n in c.items() if n>=10])
    r.update(v2_replay=True,unmatched_or_ambiguous_v2_keys=amb,positive_pairs=int(mask.sum()),positive_individuals=len(c),eligible_positive_pairs=int(keep.sum()),eligible_positive_individuals=len(set(ids[keep])))
    if keep.sum()<150 or len(set(ids[keep]))<8:r["status"]="ENVIRONMENT_SUPPORT_STOP";return r
    modes={}
    for mode,ff in v2.folds_for(d).items():
        pred=np.full((len(ids),6),np.nan);held=np.zeros(len(ids),bool);folds=[];stops=Counter()
        for tr,te in ff:
            t=tr&keep;e=te&keep
            if e.sum()<10 or t.sum()<50 or len(set(ids[t]))<5:stops["support"]+=1;continue
            need(not set(ids[t]).intersection(ids[e]) and not (held&e).any(),"holdout leakage")
            try:
                a=v2.fit(d,tr,2,30);b=v2.fit(d,t,2,30);x,_,_,_=v2.predict(d,e,2,a);z,_,_,_=v2.predict(d,e,2,b)
            except ValueError as ex:stops[str(ex)]+=1;continue
            pred[e]=np.column_stack([x[:,[0,1,4]],z[:,[0,1,4]]]);held[e]=True;folds.append({"train_all":int(tr.sum()),"train_positive":int(t.sum()),"test":int(e.sum())})
        if not held.any():modes[mode]={"status":"SUPPORT_STOP","stops":dict(stops)};continue
        u=sorted(set(ids[held]));W=np.array([pred[held&(ids==i)].mean(0) for i in u]);rng=np.random.default_rng(20261203);boot=rng.integers(len(u),size=(1999,len(u)));names=["E","T0","LG30"];gains={}
        for j,m in enumerate(names):
            v=W[:,j]-W[:,j+3];gains[m]={"gain":float(v.mean()),"interval":np.quantile(v[boot].mean(1),[.025,.975]).tolist(),"positive":int((v>0).sum()),"individuals":len(u)}
        coverage=float(held.sum()/keep.sum());support=(coverage==1 if mode=="individual" else coverage>=.7 and len(u)>=5)
        modes[mode]={"status":"SCORED" if support else "SUPPORT_LIMITED","pairs":int(held.sum()),"coverage":coverage,"individuals":len(u),"all_moving_train_loss":dict(zip(names,W[:,:3].mean(0).tolist())),"positive_train_loss":dict(zip(names,W[:,3:].mean(0).tolist())),"matched_gain":gains,"folds":folds,"stops":dict(stops)}
    r["validation"]=modes;r["status"]="CONDITIONAL_POSITIVE_FLIGHT_SCORED"
    return r
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"status":"START","not_independent_replication":True}
    try:
        g=gps_source();r["gps"]=g["receipt"];pos,ar=author_join(g);r["author"]=ar
        r["flight"] = fit_flight(g,pos) if pos else {"status":"AUTHOR_CROSSWALK_STOP"}
        r["status"]="V4C_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    v1.write(a.out/"receipt.json",r);print("GPS_3D_V4C_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
