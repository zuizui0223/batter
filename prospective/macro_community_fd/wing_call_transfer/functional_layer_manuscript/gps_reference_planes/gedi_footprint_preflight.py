#!/usr/bin/env python3
"""Bounded direct L2A footprint coverage: no numeric GPS height values or raw point export."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
import csv
import hashlib
import io
import json
import logging
import os
from pathlib import Path
import urllib.request
import numpy as np
import requests
from pyproj import Transformer
from scipy.spatial import cKDTree
import h5py
import source_preflight as pre

HERE=Path(__file__).resolve().parent
CMR="https://cmr.earthdata.nasa.gov/search/"
EXPECTED={"hypsignathus":1372,"phyllostomus_2022":5620,"phyllostomus_2023":2576}
RADII=(30,100,250)
DAY=86400
EPOCH=datetime(2018,1,1,tzinfo=timezone.utc)
logging.disable(logging.CRITICAL)
def need(a,msg):
    if not a: raise ValueError(msg)

def points(s):
    req=urllib.request.Request(s["url"],headers={"User-Agent":"batter-gps-gedi-preflight/1.0"})
    with urllib.request.urlopen(req,timeout=120) as r: raw=r.read()
    receipt=pre.inventory(raw,s)
    need(receipt["counts"]["movement_pairs_GEDI_time_lat_upper_bound"]==EXPECTED[s["id"]],"preflight count mismatch")
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
    cols={pre.norm(k):k for k in reader.fieldnames}
    def val(r,k): return r.get(cols.get(pre.norm(k),""),"") or ""
    by=defaultdict(list)
    for r in reader:
        if val(r,"visible").strip().lower() in pre.FALSE or any(val(r,k).strip().lower() in pre.TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier")): continue
        iid=val(r,s["iid"]).strip()
        t=pre.time(val(r,s["time"]))
        x,y=(pre.number(val(r,k)) for k in s["xy"])
        if not pre.present(iid) or t is None or x is None or y is None or not(-180<=x<=180 and -90<=y<=90) or not pre.present(val(r,s["height"])): continue
        by[iid].append((t,x,y))
    endpoints=[]; ids=[]
    for iid,seq in by.items():
        seq.sort(); dup=Counter(r[0] for r in seq); i=0
        while i+1<len(seq):
            a,b=seq[i:i+2]; dt=(b[0]-a[0]).total_seconds()
            if dup[a[0]]==dup[b[0]]==1 and 0<dt<=1800 and 2<=pre.distance(a[1:],b[1:])/dt<=60:
                if a[0]>=pre.GEDI_START and b[0]>=pre.GEDI_START and abs(a[2])<=51.6 and abs(b[2])<=51.6:
                    endpoints.extend([a,b]);ids.append(iid)
                i+=2
            else: i+=1
    need(len(ids)==EXPECTED[s["id"]],"pair reconstruction")
    return endpoints,ids,receipt["sha256"]

def query_json(path,params):
    r=requests.get(CMR+path,params=params,timeout=60)
    r.raise_for_status()
    rows=r.json()["feed"]["entry"]
    if "CMR-Hits" in r.headers: need(int(r.headers["CMR-Hits"])<=len(rows),"truncated CMR result")
    return rows
def inventory(p):
    xy=np.array([r[1:] for r in p],float); t0=min(r[0] for r in p);t1=max(r[0] for r in p)
    left,bottom=xy.min(0)-.02;right,top=xy.max(0)+.02
    need(right-left<=2 and top-bottom<=2 and -180<=left<right<=180,"bounded region stop")
    coll=query_json("collections.json",{"short_name":"GEDI02_A","version":"002","provider":"LPCLOUD","page_size":20})
    coll=[r for r in coll if r.get("short_name")=="GEDI02_A" and r.get("version_id")=="002"]
    need(len(coll)==1,"collection ambiguity")
    concept=coll[0]["id"]
    times=",".join(t.isoformat().replace("+00:00","Z") for t in [max(pre.GEDI_START,t0-timedelta(days=365)),t1+timedelta(days=365)])
    rows=query_json("granules.json",{"collection_concept_id":concept,"bounding_box":",".join(map(str,[left,bottom,right,top])),"temporal":times,"page_size":2000})
    def order(r):
        t=pre.time(r.get("time_start",""))
        need(t is not None,"granule time")
        return (max((t0-t).total_seconds(),(t-t1).total_seconds(),0),t,r["title"])
    selected=sorted(rows,key=order)[:6]
    return concept,rows,selected,(left,bottom,right,top)
def inspect(s,report):
    p,ids,sha=points(s)
    report.update(candidate_pairs=len(ids),candidate_individuals=len(set(ids)),raw_sha256=sha)
    concept,allg,selected,bbox=inventory(p)
    report.update(collection=concept,cmr_count=len(allg),selected_count=len(selected),
                  selected=[{"id":r["id"],"title":r["title"]} for r in selected],
                  bounded_incomplete=len(allg)>len(selected))
    if not selected:
        report["status"]="NO_CATALOG_GRANULE";return
    need(bool(os.getenv("EARTHDATA_TOKEN")),"Earthdata token unavailable")
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False)
    need(auth.authenticated,"Earthdata authentication")
    fs=earthaccess.get_fsspec_https_session()
    lon,lat=np.median(np.array([r[1:] for r in p]),axis=0)
    epsg=(32600 if lat>=0 else 32700)+min(60,max(1,int((lon+180)//6)+1))
    tr=Transformer.from_crs(4326,epsg,always_xy=True)
    xx,yy=tr.transform([r[1] for r in p],[r[2] for r in p]); xy=np.column_stack([xx,yy])
    times=np.array([(r[0]-EPOCH).total_seconds() for r in p])
    best=np.full(len(p),np.inf); best_time=np.full(len(p),np.inf)
    best_shot=np.full(len(p),"",dtype="U40")
    left,bottom,right,top=bbox
    gc=Counter(); completed=[]
    for g in selected:
        links=sorted({l["href"] for l in g.get("links",[]) if l.get("href","").startswith("https://") and l["href"].endswith(".h5") and not l.get("inherited") and "/data#" in l.get("rel","")})
        need(len(links)==1,"granule data link")
        with fs.open(links[0],mode="rb",block_size=1024*1024,cache_type="blockcache") as f,h5py.File(f,"r") as h:
            for beam in sorted(k for k in h if k.startswith("BEAM")):
                b=h[beam]
                lon=b["lon_lowestmode"][:];lat=b["lat_lowestmode"][:]
                need(len(lon)==len(lat)==len(b["shot_number"]),"beam geometry")
                ix=np.flatnonzero((lon>=left)&(lon<=right)&(lat>=bottom)&(lat<=top)&np.isfinite(lon)&np.isfinite(lat))
                if not len(ix):continue
                gc["bbox_shots"]+=len(ix)
                q=b["quality_flag"][ix];d=b["degrade_flag"][ix];sens=b["sensitivity"][ix];t=b["delta_time"][ix]
                good=(q==1)&(d==0)&np.isfinite(sens)&(sens>=.9)&(sens<=1)&np.isfinite(t)
                ix=ix[good];t=t[good]
                gc["quality_shots"]+=len(ix)
                if not len(ix):continue
                sx,sy=tr.transform(lon[ix],lat[ix]);a=np.column_stack([sx,sy])
                tree=cKDTree(a)
                shot=b["shot_number"][ix]
                near=tree.query_ball_point(xy,r=max(RADII))
                for j,ns in enumerate(near):
                    if not ns:continue
                    k=np.asarray(ns,int);dt=np.abs(t[k]-times[j]);k=k[dt<=365*DAY]
                    if not len(k):continue
                    ds=np.linalg.norm(a[k]-xy[j],axis=1);dt=np.abs(t[k]-times[j])
                    k0=np.lexsort((k,dt,ds))[0]
                    if (ds[k0],dt[k0])<(best[j],best_time[j]):
                        best[j],best_time[j]=ds[k0],dt[k0];best_shot[j]=str(int(shot[k[k0]]))
        completed.append(g["id"]);report["granules_completed"]=len(completed)
    report["shot_counts"]=dict(gc)
    report["coverage"]=[]
    for radius in RADII:
        good=best<=radius
        matched=good.reshape(-1,2).all(1)
        distinct=matched & (best_shot[::2]!=best_shot[1::2])
        c=Counter(i for i,v in zip(ids,distinct) if v)
        report["coverage"].append({"radius_m":radius,"matched_endpoints":int(good.sum()),"matched_pairs":int(matched.sum()),"distinct_shot_pairs":int(distinct.sum()),
                                  "individuals_with_20_distinct_pairs":sum(x>=20 for x in c.values()),
                                  "distinct_shots":len(set(best_shot[good]))})
    report["status"]="BOUNDED_FOOTPRINT_COVERAGE_COMPLETE"
    report["scoring_admission"]=(not report["bounded_incomplete"] and report["coverage"][0]["individuals_with_20_distinct_pairs"]>=3)

def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=list(EXPECTED),required=True)
    p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    s=next(r for r in json.loads((HERE/"sources.json").read_text())["sources"] if r["id"]==a.panel)
    report={"panel":a.panel,"status":"START","numeric_GPS_height_values_parsed":False,"reference_plane_score":"NOT_RUN","scoring_admission":False}
    try:inspect(s,report)
    except Exception as e:
        report.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__)
        # No exception contents: avoid exposing raw coordinates, tokens or signed URLs.
    a.out.write_text(json.dumps(report,indent=2)+"\n");print(json.dumps(report),flush=True)
if __name__=="__main__":main()
