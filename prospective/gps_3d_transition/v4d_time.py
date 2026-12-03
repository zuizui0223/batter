#!/usr/bin/env python3
"""Diagnostic of publisher timestamp encodings, without inferred offsets."""
import argparse,io,json,hashlib,re
from pathlib import Path
from collections import Counter
from datetime import datetime,timezone
from decimal import Decimal,InvalidOperation
import numpy as np,pandas as pd
from v4b_acc_join import gps_source,ts,sha,SUP,SUPMD5,get_json,bounded,v1,need
from v4c_author_flight import fit_flight
LO=datetime(2009,1,1,tzinfo=timezone.utc).timestamp()
HI=datetime(2015,1,1,tzinfo=timezone.utc).timestamp()
def parsefmt(v,fmt):
    try:
        d=datetime.strptime(v,fmt)
        d=d.replace(tzinfo=timezone.utc) if d.tzinfo is None else d.astimezone(timezone.utc)
        return round(d.timestamp()*1e6) if LO<=d.timestamp()<HI else None
    except (ValueError,OverflowError):return None
def numeric(v,div):
    try:
        if not re.fullmatch(r"[+-]?\d+(?:\.\d+)?",v):return None
        d=Decimal(v)/Decimal(div)
        return int(round(d*1000000)) if LO<=d<HI else None
    except (InvalidOperation,ValueError,OverflowError):return None
def audit(g):
    meta=get_json(SUP);need(meta["doi"].lower()=="10.3389/fevo.2019.00200.s001","doi")
    f=[x for x in meta["files"] if x["size"]==724418 and x.get("computed_md5")==SUPMD5];need(len(f)==1,"source identity")
    raw=bounded(f[0].get("downloadUrl") or f[0]["download_url"],25000000);need(len(raw)==724418 and hashlib.md5(raw).hexdigest()==SUPMD5,"publisher hash")
    d=pd.read_csv(io.BytesIO(raw),header=2,dtype=str,keep_default_na=False);need(len(d)==3391 and "indID" in d and "timestamp" in d,"publisher schema")
    vals=d["timestamp"].str.strip().tolist();ids=d["indID"].str.strip().tolist()
    patterns=Counter(re.sub(r"\d","D",x) for x in vals)
    # Pattern preserves punctuation/letter classes, not raw timestamps.
    patterns={re.sub(r"[A-Za-z]+",lambda m:m.group() if set(m.group())=={"D"} else "A",k):v for k,v in patterns.items()}
    parsers={"ISO":lambda v:ts(v),"Unix_seconds":lambda v:numeric(v,1),"Unix_milliseconds":lambda v:numeric(v,1000)}
    dates=["%Y/%m/%d","%Y-%m-%d","%m/%d/%Y","%d/%m/%Y","%d.%m.%Y","%d-%m-%Y","%m/%d/%y","%d/%m/%y","%d.%m.%y","%Y.%m.%d","%Y%m%d","%d-%b-%Y"]
    clocks=["%H:%M:%S","%H:%M:%S.%f","%H:%M","%I:%M:%S %p","%I:%M %p","%H:%M:%S %Z","%H:%M:%S.%f %Z"]
    for da in dates:
        for cl in clocks:
            fmt=da+" "+cl;parsers[fmt]=lambda v,f=fmt:parsefmt(v,f)
    es=g["events"];index={}
    for k,v in g["index"].items():index[k]=(np.array([es[i]["t"] for i in v],np.int64),v)
    rows=[];qualified=[]
    for name,parser in parsers.items():
        tt=[parser(v) for v in vals];n=sum(t is not None for t in tt)
        if not n:continue
        for field in ["who","tag"]:
            m={};near=0;amb=0
            for k,(i,t) in enumerate(zip(ids,tt)):
                if t is None or (field,i) not in index:continue
                a,seq=index[(field,i)];l=np.searchsorted(a,t,"left");h=np.searchsorted(a,t,"right")
                if h-l==1:m[k]=seq[l]
                elif h-l>1:amb+=1
                else:
                    l=np.searchsorted(a,t-1000000,"left");h=np.searchsorted(a,t+1000000,"right")
                    if h-l==1:near+=1
            row={"format":name,"gps_key":field,"parsed":n,"exact":len(m),"unique_near_1s":near,"ambiguous":amb};rows.append(row)
            if len(m)>=.8*len(d):qualified.append((row,m))
    out={"source_sha256":sha(raw),"rows":len(d),"timestamp_patterns":patterns,"parser_count":len(parsers),"parsed_formats":rows,"status":"TIMESTAMP_CROSSWALK_STOP"}
    q=[float(v) for v in vals if re.fullmatch(r"[+-]?\d+(?:\.\d+)?",v)]
    if q:out["numeric_count"]=len(q);out["numeric_range"]=[min(q),max(q)]
    union={};conflict=False
    for row,m in qualified:
        for i,e in m.items():
            if i in union and union[i]!=e:conflict=True
            union[i]=e
    out["qualified_formats"]=[r for r,m in qualified];out["mapping_conflict"]=conflict
    if not qualified or conflict:return set(),out
    pos=set(union.values());out.update(status="EXACT_TIMESTAMP_CROSSWALK_ADMITTED",exact_rows=len(union),unique_endpoints=len(pos),individuals=len({es[e]["who"] for e in pos}))
    return pos,out
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"status":"START"}
    try:
        g=gps_source();r["gps"]=g["receipt"];pos,ar=audit(g);r["diagnostic"]=ar;r["flight"]=fit_flight(g,pos) if pos else {"status":"CROSSWALK_STOP"};r["status"]="V4D_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    v1.write(a.out/"receipt.json",r);print("GPS_3D_V4D_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
