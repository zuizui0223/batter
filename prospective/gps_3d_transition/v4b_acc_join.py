#!/usr/bin/env python3
"""V4B actual bounded acceleration burst and published flight endpoint join."""
import argparse,csv,io,json,hashlib,re,math
from pathlib import Path
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import requests,numpy as np,pandas as pd
import v2
from v4a_behavior import get_json,bounded
v1=v2.v1;pre=v1.pre;wall=v1.wall;need=v1.need
ACC="https://datarepository.movebank.org/server/api/core/bitstreams/462df183-3df4-4629-b222-4b36bb360e6f/content"
SIZE=1250177435;CHUNK=12000000;PREFIX="6ecb868055eb150b4a24f9d2510d281095806d19d9ff499478a03d956b4b79ad"
SUP="https://api.figshare.com/v2/articles/8209307";SUPMD5="c3d0599768e50e14090ce7296a5332b4"
def sha(b):return hashlib.sha256(b).hexdigest()
def time_key(t):return round(t.timestamp()*1e6)
def ts(s):
    t=pre.time(str(s))
    return time_key(t) if t is not None else None
def norm(s):return re.sub(r"[^a-z0-9]+","_",str(s).lower()).strip("_")
def gps_source():
    s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]=="eidolon")
    raw=wall.get(s["url"],120);inv=pre.inventory(raw,s)
    need(inv["rows"]==18154 and hashlib.md5(raw).hexdigest()=="5f301a9e28c74d9b4823b6c5aa70cacf","GPS identity")
    rd=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""));cols={norm(k):k for k in rd.fieldnames}
    def val(a,k):return (a.get(cols.get(norm(k),""),"") or "").strip()
    events=[];groups=defaultdict(list);index=defaultdict(list);keys=defaultdict(list)
    for a in rd:
        who=val(a,s["iid"]);tag=val(a,"tag-local-identifier");t=ts(val(a,s["time"]))
        if not pre.present(who) or t is None:continue
        if not pre.present(tag):tag=""
        x,y=(pre.number(val(a,k)) for k in s["xy"])
        bad=val(a,"visible").lower() in pre.FALSE or any(val(a,k).lower() in pre.TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier"))
        valid=not bad and x is not None and y is not None and -180<=x<=180 and -90<=y<=90
        e=dict(who=who,tag=tag,t=t,xy=(x,y) if valid else None,valid=valid,event=val(a,"event-id"))
        k=len(events);events.append(e);groups[(who,tag)].append(k);keys[(who,t)].append(k)
        if valid:
            for field in ["who","tag"]:
                if e[field]:index[(field,e[field])].append(k)
    prev={}
    for key,seq in groups.items():
        seq.sort(key=lambda k:events[k]["t"]);times=Counter(events[k]["t"] for k in seq)
        for a,b in zip(seq[:-1],seq[1:]):
            if times[events[a]["t"]]==times[events[b]["t"]]==1:prev[b]=a
    for z in index.values():z.sort(key=lambda k:events[k]["t"])
    original=wall.get;wall.get=lambda u,timeout=90:raw if u==s["url"] else original(u,timeout)
    receipt={};xy,h,ids,t,dt=v1.source("eidolon",receipt)
    pairs=[];amb=0
    for a,i,tt,dd in zip(xy,ids,t,dt):
        ka=keys.get((str(i),round(tt*1e6)),[]);kb=keys.get((str(i),round((tt+dd)*1e6)),[])
        if len(ka)!=1 or len(kb)!=1:amb+=1;continue
        a0,b0=ka[0],kb[0];ea,eb=events[a0],events[b0]
        if not ea["valid"] or not eb["valid"] or ea["tag"]!=eb["tag"] or not ea["tag"] or not np.array_equal(np.array([ea["xy"],eb["xy"]]),a):amb+=1;continue
        pairs.append((a0,b0))
    need(len(pairs)+amb==len(ids),"pair reconciliation")
    low={}
    for lag,tol in [(150,5),(1800,60)]:
        out=[]
        for key,seq in groups.items():
            j=0
            while j+1<len(seq):
                a,b=seq[j:j+2];ea,eb=events[a],events[b]
                dt=(eb["t"]-ea["t"])/1e6
                if ea["tag"] and prev.get(b)==a and ea["valid"] and eb["valid"] and abs(dt-lag)<=tol:
                    _,_,d=v2.GEO.inv(*ea["xy"],*eb["xy"])
                    if d<=50:out.append((a,b));j+=2;continue
                j+=1
        low[str(lag)]=out
    return dict(events=events,groups=groups,index=index,prev=prev,pairs=pairs,low=low,receipt={"source_sha256":inv["sha256"],"raw_rows":inv["rows"],"valid_position_events":sum(e["valid"] for e in events),"candidate_moving":len(ids),"moving_exact_same_tag":len(pairs),"unmatched_or_ambiguous_moving":amb,"raw_groups":len(groups)})
def author_join(g):
    meta=get_json(SUP);need(meta.get("doi","").lower()=="10.3389/fevo.2019.00200.s001","supplement DOI")
    files=[f for f in meta.get("files",[]) if f.get("size")==724418 and f.get("computed_md5")==SUPMD5]
    need(len(files)==1,"supplement file identity")
    f=files[0];u=f.get("downloadUrl") or f.get("download_url")
    need(bool(u),"publisher file URL")
    raw=bounded(u,25_000_000);need(len(raw)==724418 and hashlib.md5(raw).hexdigest()==SUPMD5,"publisher checksum")
    d=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
    cols=[str(c) for c in d.columns]
    need(d.shape[0]>0 and len(cols)==len(set(cols)),"supplement table")
    identities=[c for c in cols if re.search(r"(^id$|animal|individual|tag|bat|identifier|^id_)",norm(c))]
    temporal=[c for c in cols if re.search(r"time|date",norm(c))]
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
    r={"source_url":u,"doi":meta["doi"],"bytes":len(raw),"md5":hashlib.md5(raw).hexdigest(),"sha256":sha(raw),"rows":len(d),"fields":cols,"identity_candidates":identities,"time_candidates":list(times),"key_support":{c:{"nonempty":int((d[c].str.strip()!="").sum()),"unique":int(d[c].nunique())} for c in set(identities+temporal)},"crosswalks":candidates,"coordinate_diagnostics":spatial,"mapping_conflict":conflict,"accepted_exact_unique_endpoints":len(pos),"accepted_exact_rows":len(union) if pos else 0,"accepted_individuals":len({event[e]["who"] for e in pos}),"status":"EXACT_POSITIVE_ENDPOINTS_ADMITTED" if pos else "AUTHOR_CROSSWALK_STOP"}
    return pos,r
def read_chunk(i,start,end):
    with requests.get(ACC,headers={"Range":f"bytes={start}-{end}","User-Agent":"batter-bounded-acc-audit/1.0"},stream=True,timeout=120) as r:
        r.raise_for_status();need(r.status_code==206 and r.headers.get("Content-Range")==f"bytes {start}-{end}/{SIZE}","exact Range response")
        buf=bytearray()
        for c in r.iter_content(262144):
            buf.extend(c);need(len(buf)<=end-start+1,"Range exceeded")
        need(len(buf)==end-start+1,"Range size")
    return i,start,end,bytes(buf)
def raw_acc():
    starts=[int(round(i*(SIZE-CHUNK)/9)) for i in range(10)]
    need(all(b>=a+CHUNK for a,b in zip(starts[:-1],starts[1:])),"chunk overlap")
    counts=Counter();axes=Counter();freqs=Counter();man=[];header=None;bursts={};dups=set();eventids={}
    # executor.map preserves byte order for header verification.
    with ThreadPoolExecutor(max_workers=4) as ex:
        futures=[ex.submit(read_chunk,i,a,a+CHUNK-1) for i,a in enumerate(starts)]
        for fut in futures:
            i,a,b,raw=fut.result();row={"index":i,"start":a,"end":b,"bytes":len(raw),"sha256":sha(raw)}
            lines=raw.split(b"\n")
            if a==0:
                need(sha(raw[:4000000])==PREFIX,"first 4MB prefix mismatch")
                header=next(csv.reader([lines[0].decode("utf-8-sig").rstrip("\r")]))
            need(header is not None,"header")
            ix={norm(x):k for k,x in enumerate(header)}
            req=["event_id","visible","eobs_acceleration_axes","eobs_acceleration_sampling_frequency_per_axis","eobs_accelerations_raw","eobs_start_timestamp","tag_local_identifier","individual_local_identifier"]
            need(all(x in ix for x in req),"ACC schema")
            body=lines[1:] if b==SIZE-1 else lines[1:-1]
            local=Counter()
            for line in body:
                if not line.strip():continue
                local["complete_lines"]+=1
                try:v=next(csv.reader([line.decode("utf-8").rstrip("\r")],strict=True))
                except Exception:local["csv_invalid"]+=1;continue
                if len(v)!=len(header):local["csv_invalid"]+=1;continue
                get=lambda k:v[ix[k]].strip()
                ax=get("eobs_acceleration_axes");axes[ax]+=1
                hz=pre.number(get("eobs_acceleration_sampling_frequency_per_axis"))
                if hz is not None:freqs[str(hz)]+=1
                if get("visible").lower() in pre.FALSE:local["flagged"]+=1;continue
                if re.sub(r"[^A-Z]","",ax.upper())!="XYZ":local["axis_not_exact_xyz"]+=1;continue
                if hz is None or not 10<=hz<=100:local["frequency_out_of_range"]+=1;continue
                t=ts(get("eobs_start_timestamp"));who=get("individual_local_identifier");tag=get("tag_local_identifier");eid=get("event_id")
                if t is None or not pre.present(who) or not pre.present(tag) or not pre.present(eid):local["missing_key"]+=1;continue
                s=get("eobs_accelerations_raw")
                if not re.fullmatch(r"\d+(?:\s+\d+)*",s):local["invalid_raw_vector"]+=1;continue
                x=np.fromstring(s,sep=" ",dtype=np.int32)
                if len(x)%3 or np.any(x<0) or np.any(x>4095) or not 5<=len(x)/3/hz<=30:local["invalid_vector_length_or_range"]+=1;continue
                x=x.reshape(-1,3).astype(float);x-=x.mean(0)
                _,u=np.linalg.eigh(x.T@x);pc=x@u[:,-1]
                p=abs(np.fft.rfft(pc*np.hanning(len(pc))))**2;f=np.fft.rfftfreq(len(pc),1/hz);p[0]=0
                if p.sum()>1e-12:
                    pk=int(np.argmax(p));peak=float(f[pk]);power=float(p[abs(f-peak)<=.3].sum()/p.sum())
                else:peak=0.;power=0.
                strong=2<=peak<=8 and power>=.5
                k=(who,tag,t);value=(t,t+round(len(x)/hz*1e6),strong,peak,power)
                if k in bursts:dups.add(k)
                if eid in eventids and eventids[eid]!=k:dups.add(k);dups.add(eventids[eid])
                eventids[eid]=k;bursts[k]=value;local["valid_burst_rows"]+=1
            counts.update(local);row["counts"]=dict(local);man.append(row)
    for k in dups:bursts.pop(k,None)
    by=defaultdict(list)
    for (who,tag,t),v in bursts.items():by[(who,tag)].append(v)
    for k in by:by[k].sort(key=lambda a:a[0])
    r={"status":"BOUNDED_SAMPLE_PARSED","source":ACC,"total_source_bytes":SIZE,"registry_md5_not_rehashed":"0b135d62eb1025d32a767f0dbf063953","actual_downloaded_bytes":sum(a["bytes"] for a in man),"byte_fraction":sum(a["bytes"] for a in man)/SIZE,"chunks":man,"header":header,"counts":dict(counts),"axis_codes":dict(axes),"sampling_rates_hz":dict(freqs),"ambiguous_duplicate_keys":len(dups),"unique_valid_bursts":len(bursts),"individuals":len({k[0] for k in by}),"individual_tag_groups":len(by),"strong_periodic_bursts":sum(x[2] for x in bursts.values()),"peak_quantiles_hz":np.quantile([x[3] for x in bursts.values()],[.05,.5,.95]).tolist() if bursts else [],"concentration_quantiles":np.quantile([x[4] for x in bursts.values()],[.05,.5,.95]).tolist() if bursts else []}
    return by,r
def summarize_intervals(g,by,positive,pairs,kind):
    es=g["events"];counts=Counter();ids=defaultdict(set);auth=Counter();authids=set()
    arr={k:np.array([x[0] for x in seq],dtype=np.int64) for k,seq in by.items()}
    for a,b in pairs:
        ea,eb=es[a],es[b];key=(ea["who"],ea["tag"]);t0,t1=ea["t"],eb["t"]
        if key!=(eb["who"],eb["tag"]):counts["tag_mismatch"]+=1;continue
        seq=by.get(key,[]);t=arr.get(key,np.array([],np.int64));l=np.searchsorted(t,t0);h=np.searchsorted(t,t1,side="left")
        found=[v for v in seq[l:h] if v[1]<=t1]
        dt=(t1-t0)/1e6;need_n=max(2,math.floor(dt/60)-1)
        cover=len(found)>=need_n
        if cover:
            gaps=[(found[0][0]-t0)/1e6,(t1-found[-1][1])/1e6]+[(y[0]-x[0])/1e6 for x,y in zip(found[:-1],found[1:])]
            cover=max(gaps)<=75
        state="insufficient"
        if cover:
            n=sum(x[2] for x in found)
            state="all_periodic" if n==len(found) else "none_periodic" if n==0 else "mixed"
        counts[state]+=1;ids[state].add(ea["who"])
        if b in positive:
            auth["positive_endpoint"]+=1;authids.add(ea["who"])
            if g["prev"].get(b)==a:
                auth["positive_adjacent"]+=1;auth["positive_adjacent_"+state]+=1
    need(sum(counts.values())==len(pairs),"interval tally")
    return {"kind":kind,"pairs":len(pairs),"individuals":len({es[a]["who"] for a,b in pairs}),"states":dict(counts),"individuals_by_state":{k:len(v) for k,v in ids.items()},"author_positive_counts":dict(auth),"author_positive_individuals":len(authids)}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"status":"START","no_height_outcome_scoring":True,"no_negative_behavior_labels":True}
    try:
        g=gps_source();r["gps"]=g["receipt"]
        try:pos,ar=author_join(g);r["author"]=ar
        except Exception as e:pos=set();r["author"]={"status":"AUTHOR_SOURCE_OR_QC_STOP","type":type(e).__name__,"reason":str(e)[:200]}
        try:by,ar=raw_acc();r["acceleration"]=ar
        except Exception as e:by={};r["acceleration"]={"status":"ACC_SOURCE_OR_QC_STOP","type":type(e).__name__,"reason":str(e)[:200]}
        r["moving"]=summarize_intervals(g,by,pos,g["pairs"],"v2_candidate_150")
        r["low_motion"]=[summarize_intervals(g,by,pos,ps,"low_motion_"+k) for k,ps in g["low"].items()]
        es=g["events"];ps=[(a,b) for a,b in g["pairs"] if b in pos and g["prev"].get(b)==a];cnt=Counter(es[a]["who"] for a,b in ps);kept=[(a,b) for a,b in ps if cnt[es[a]["who"]]>=10]
        r["author_candidate_support"]={"positive_adjacent_pairs":len(ps),"individuals":len(cnt),"pairs_after_10":len(kept),"individuals_after_10":len({es[a]["who"] for a,b in kept}),"support_pre_gate":len(kept)>=150 and len({es[a]["who"] for a,b in kept})>=8}
        r["status"]="ACC_JOIN_SUPPORT_AUDIT_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    v1.write(a.out/"receipt.json",r);print("GPS_3D_V4B_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
