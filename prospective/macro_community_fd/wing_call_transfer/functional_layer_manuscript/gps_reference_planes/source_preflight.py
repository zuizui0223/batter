#!/usr/bin/env python3
"""Raw-source admission without opening numeric height values or exporting coordinates."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from collections import Counter, defaultdict
import hashlib
import io
import json
import math
from pathlib import Path
import urllib.request

HERE = Path(__file__).resolve().parent
GEDI_START = datetime(2019, 4, 18, tzinfo=timezone.utc)
MISSING = {"", "na", "nan", "null", "none"}
FALSE = {"false", "f", "0", "no", "n"}
TRUE = {"true", "t", "1", "yes", "y"}

def norm(x):
    return x.strip().lower().replace("-", "_").replace(" ", "_").replace(".", "_")
def present(x):
    return str(x or "").strip().lower() not in MISSING
def time(x):
    try:
        t = datetime.fromisoformat(x.strip().replace("Z", "+00:00"))
        return t.replace(tzinfo=timezone.utc) if t.tzinfo is None else t.astimezone(timezone.utc)
    except (ValueError, AttributeError):
        return None
def number(x):
    try:
        y = float(x)
        return y if math.isfinite(y) else None
    except (TypeError, ValueError):
        return None
def distance(a, b):
    x1, y1 = map(math.radians, a)
    x2, y2 = map(math.radians, b)
    h = math.sin((y2-y1)/2)**2 + math.cos(y1)*math.cos(y2)*math.sin((x2-x1)/2)**2
    return 12742000*math.asin(math.sqrt(min(1, max(0,h))))

def inventory(raw, s, check_hash=True):
    if check_hash:
        for k,v in s["hash"].items():
            if hashlib.new(k, raw).hexdigest() != v:
                raise ValueError("pinned source digest mismatch")
        if "expected_bytes" in s and len(raw) != s["expected_bytes"]:
            raise ValueError("pinned byte count mismatch")
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
    if not reader.fieldnames:
        raise ValueError("missing CSV header")
    cols={norm(k):k for k in reader.fieldnames}
    required=[*s["xy"],s["height"],s["iid"],s["time"]]
    if any(norm(k) not in cols for k in required):
        raise ValueError("required fields missing: "+str([k for k in required if norm(k) not in cols]))
    if len(cols) != len(reader.fieldnames):
        raise ValueError("ambiguous normalized headers")
    def val(r,k): return r.get(cols.get(norm(k),""),"") or ""
    by=defaultdict(list)
    n=0
    counts=Counter()
    taxa=Counter()
    years=Counter()
    date_lo=date_hi=None
    geo=s["xy_crs"]=="EPSG:4326"
    for r in reader:
        n+=1
        if val(r,"visible").strip().lower() in FALSE or any(
            val(r,k).strip().lower() in TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier")):
            counts["explicit_flag_excluded"]+=1
            continue
        iid=val(r,s["iid"]).strip()
        t=time(val(r,s["time"]))
        x,y=(number(val(r,k)) for k in s["xy"])
        if not present(iid) or t is None or x is None or y is None or (geo and not(-180<=x<=180 and -90<=y<=90)):
            counts["invalid_xy_time_id"]+=1
            continue
        counts["valid_xy_time_id"]+=1
        if not present(val(r,s["height"])):
            counts["height_missing"]+=1
            continue
        counts["native_height_present"]+=1
        tx=val(r,"individual-taxon-canonical-name").strip()
        if tx:
            taxa[tx]+=1
        years[t.year]+=1
        date_lo=t if date_lo is None else min(date_lo,t)
        date_hi=t if date_hi is None else max(date_hi,t)
        if geo:
            if abs(y)<=51.6:
                counts["GEDI_latitude_upper_bound"]+=1
            if t>=GEDI_START and abs(y)<=51.6:
                counts["GEDI_latitude_and_date_upper_bound"]+=1
        by[iid].append((t,x,y))
    if check_hash and "expected_rows" in s and n != s["expected_rows"]:
        raise ValueError("pinned row count mismatch")
    movement_individuals=0
    if geo:
        for seq in by.values():
            seq.sort()
            # Duplicate timestamps cannot define an unambiguous trajectory segment.
            dup=Counter(r[0] for r in seq)
            m=0
            i=0
            while i+1<len(seq):
                a,b=seq[i:i+2]
                dt=(b[0]-a[0]).total_seconds()
                if dup[a[0]]==dup[b[0]]==1 and 0<dt<=1800 and 2<=distance(a[1:],b[1:])/dt<=60:
                    counts["nonoverlapping_movement_candidate_pairs"]+=1
                    m+=1
                    if a[0]>=GEDI_START and b[0]>=GEDI_START and abs(a[2])<=51.6 and abs(b[2])<=51.6:
                        counts["movement_pairs_GEDI_time_lat_upper_bound"]+=1
                    i+=2
                else:
                    i+=1
            movement_individuals+=m>=20
    return {"status":"SOURCE_SCHEMA_READY" if geo else "CRS_STOP_FOR_SPATIAL_JOIN",
            "rows":n,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),
            "native_height_field":s["height"],"numeric_height_values_parsed":False,
            "datum":s["datum"],"recorded_taxon_labels":dict(taxa),"counts":dict(counts),
            "individuals_with_height_presence":len(by),"date_start":date_lo.date().isoformat() if date_lo else None,
            "date_end":date_hi.date().isoformat() if date_hi else None,"rows_by_year":dict(years),
            "individuals_with_20_movement_candidate_pairs":movement_individuals if geo else None,
            "movement_initial_gate":movement_individuals>=3 if geo else None,
            "quality_columns":[c for c in reader.fieldnames if any(k in c.lower() for k in ("dop","satellite","accuracy","error","outlier","visible","speed","behavior","behaviour"))],
            "actual_GEDI_footprint_match":"NOT_ATTEMPTED","height_reference_score":"NOT_COMPUTED"}
def acquire(s, cache):
    try:
        path=cache/(s["id"]+".csv")
        if path.exists():
            raw=path.read_bytes()
        else:
            req=urllib.request.Request(s["url"],headers={"User-Agent":"batter-gps-reference-preflight/1.0"})
            with urllib.request.urlopen(req,timeout=120) as r:
                raw=r.read()
        return {"id":s["id"],"taxon":s["taxon"],**inventory(raw,s)}
    except Exception as e:
        return {"id":s["id"],"taxon":s["taxon"],"status":"SOURCE_STOP","error":type(e).__name__+": "+str(e),"numeric_height_values_parsed":False}
def selftest():
    # Artificial CSV checks: height string stays unopened, visible/outlier filtering,
    # pre-GEDI dates and nonoverlapping segments. No ecological scores.
    s={"xy":["location-long","location-lat"],"xy_crs":"EPSG:4326","height":"height-above-msl",
       "iid":"animal-id","time":"timestamp","datum":"MSL_native_geoid_unverified","hash":{}}
    raw=("animal-id,timestamp,location-long,location-lat,height-above-msl,visible\n"
         "a,2022-01-01T00:00:00Z,10,20,unopened,true\n"
         "a,2022-01-01T00:01:00Z,10.003,20,unopened,true\n"
         "a,2022-01-01T00:02:00Z,10.006,20,unopened,true\n"
         "a,2022-01-01T00:03:00Z,10.009,20,unopened,false\n"
         "b,2016-01-01T00:00:00Z,10,20,unopened,true\n").encode()
    r=inventory(raw,s,False)
    assert r["counts"]["native_height_present"]==4
    assert r["counts"]["GEDI_latitude_and_date_upper_bound"]==3
    assert r["counts"]["nonoverlapping_movement_candidate_pairs"]==1
    assert r["counts"]["explicit_flag_excluded"]==1
    assert not r["numeric_height_values_parsed"]
    print("SYNTHETIC_PREFLIGHT_CHECK_OK",flush=True)
def main():
    a=argparse.ArgumentParser()
    a.add_argument("--cache",type=Path,default=HERE/"cache")
    a.add_argument("--out",type=Path,default=HERE/"source_preflight_result.json")
    a.add_argument("--self-test-only",action="store_true")
    args=a.parse_args()
    selftest()
    if args.self_test_only: return
    sources=json.loads((HERE/"sources.json").read_text())["sources"]
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(lambda s:acquire(s,args.cache),sources))
    result={"status":"SOURCE_PREFLIGHT_COMPLETE","sources":rows,
            "raw_ready":sum(x["status"]=="SOURCE_SCHEMA_READY" for x in rows),
            "projection_stop":sum(x["status"]=="CRS_STOP_FOR_SPATIAL_JOIN" for x in rows),
            "source_stop":sum(x["status"]=="SOURCE_STOP" for x in rows),
            "new_reference_plane_test":"NOT_RUN",
            "note":"Native height presence only; not numeric height or actual footprint coverage. No raw fixes exported."}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(json.dumps(result),flush=True)
if __name__=="__main__": main()
