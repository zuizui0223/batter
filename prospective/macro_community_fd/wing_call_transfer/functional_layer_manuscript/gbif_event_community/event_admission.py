#!/usr/bin/env python3
"""Bounded public registry census, original DwC-A event/occurrence join, aggregate-only."""
import argparse, concurrent.futures as cf, csv, datetime as dt, hashlib, io, json, math, re, time, zipfile, posixpath
from collections import Counter,defaultdict
from pathlib import Path
from urllib.parse import urlparse
from xml.etree import ElementTree as ET
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
from pyproj import Transformer

API="https://api.gbif.org/v1/"
START=dt.date(2019,4,17);END=dt.date(2023,3,16)
TERMS=["bat","bats","Chiroptera","chiropteran","chiropteros","quirópteros","chauves-souris","mammal","Mammalia"]
EXPLICIT=["b3ce45d1-52bf-4cc3-9b8c-45191a6301a2","a5c98799-aed8-4ee1-9776-98f75475638d","ee4df7bb-706e-4ea3-9fdb-ce2ac20ee6f9","166dae2d-563f-4ccd-ad93-8ce3b01db975","cdc6399f-98d5-4ca7-9b26-49587c47e2ae","e886c37d-6c52-4516-808c-3484c33e1931"]
NAMES=["scientificName","taxonRank","order","family","genus","specificEpithet","occurrenceStatus","individualCount","occurrenceID"]
EVENT=["eventID","parentEventID","eventDate","decimalLatitude","decimalLongitude","geodeticDatum","coordinateUncertaintyInMeters","locationID","samplingProtocol","sampleSizeValue","sampleSizeUnit","samplingEffort","countryCode","country","habitat"]
def sha(x):return hashlib.sha256(x).hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
def write(o,p):p.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
def session():
    s=requests.Session();s.headers["User-Agent"]="batter-macro-academic-source-audit/1.0 (GBIF event archive research)"
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=2,backoff_factor=1,status_forcelist=[429,500,502,503,504],allowed_methods=["GET"],respect_retry_after_header=False)))
    return s
def get(s,path,params=None):
    r=s.get(API+path,params=params,timeout=(15,45));r.raise_for_status();return r.json()
def discover(out):
    s=session();m=get(s,"species/match",{"name":"Chiroptera","rank":"ORDER"})
    need(m.get("rank")=="ORDER" and m.get("matchType")=="EXACT" and m.get("canonicalName",m.get("scientificName","")).lower()=="chiroptera","exact order backbone match")
    key=m["usageKey"];p={"taxonKey":key,"eventDate":f"{START},{END}","limit":0}
    f=get(s,"occurrence/search",{**p,"facet":"datasetKey","facetLimit":1000})
    facets=next(x["counts"] for x in f["facets"] if x["field"].replace("_","").lower()=="datasetkey")
    facet={v["name"]:int(v["count"]) for v in facets}
    found=set(EXPLICIT);census=[]
    for term in TERMS:
        offset=0;keys=set();total=None
        while offset<500:
            j=get(s,"dataset/search",{"type":"SAMPLING_EVENT","q":term,"limit":100,"offset":offset})
            total=int(j["count"]);rows=j["results"]
            keys.update(r["key"] for r in rows if r.get("type")=="SAMPLING_EVENT")
            offset+=len(rows)
            if not rows or j.get("endOfRecords") or offset>=total:break
        found.update(keys);census.append({"term":term,"reported_count":total,"retrieved_keys":len(keys),"truncated":bool(total and offset<total)})
    # Registry-wide cross-reference of the bounded occurrence facet. No claim of an exhaustive bat dataset list.
    j=get(s,"dataset/search",{"type":"SAMPLING_EVENT","limit":100,"offset":0});total=int(j["count"])
    enumeration={"registry_reported_count":total,"complete":False}
    if total<=20000:
        keys=set();offset=0
        while True:
            rows=j["results"];keys.update(r["key"] for r in rows if r.get("type")=="SAMPLING_EVENT")
            offset+=len(rows)
            if not rows or j.get("endOfRecords") or offset>=total:break
            j=get(s,"dataset/search",{"type":"SAMPLING_EVENT","limit":100,"offset":offset})
        enumeration.update(complete=offset>=total,retrieved=len(keys),rows=offset,facet_matches=len(keys&set(facet)))
        found.update(keys&set(facet))
    else:
        enumeration["reason"]="registry budget"
    def candidate(k):
        try:
            z=session();n=facet[k] if k in facet else (0 if sum(facet.values())==f["count"] else int(get(z,"occurrence/search",{**p,"datasetKey":k})["count"]))
            if n==0 and k not in EXPLICIT:return {"key":k,"indexed_bats_in_period":n,"status":"INDEX_ZERO"}
            d=get(z,"dataset/"+k)
            ep=d.get("endpoints",[]) or get(z,"dataset/"+k+"/endpoint")
            if isinstance(ep,dict):ep=ep.get("results",[])
            urls=sorted(set(v["url"] for v in ep if v.get("type")=="DWC_ARCHIVE" and v.get("url")))
            meta={"key":k,"title":d.get("title"),"doi":d.get("doi"),"publisher_key":d.get("publishingOrganizationKey"),"license":d.get("license"),
                  "type":d.get("type"),"modified":d.get("modified"),"indexed_bats_in_period":n,
                  "citation":(d.get("citation") or {}).get("text") if isinstance(d.get("citation"),dict) else d.get("citation"),
                  "archive_urls":urls,"description":str(d.get("description",""))[:4000],
                  "sampling_description":str(d.get("samplingDescription",{}))[:4000],"project":str(d.get("project",{}))[:1500]}
            meta["status"]="CANDIDATE" if d.get("type")=="SAMPLING_EVENT" else "TYPE_STOP"
            return meta
        except Exception as e:return {"key":k,"status":"REGISTRY_OR_COUNT_STOP","error_type":type(e).__name__}
    with cf.ThreadPoolExecutor(max_workers=5) as pool:rows=list(pool.map(candidate,sorted(found)))
    c=[r for r in rows if r["status"]=="CANDIDATE"]
    report={"status":"DISCOVERY_COMPLETE","period":[str(START),str(END)],"order_key":key,"order_match":m,
        "indexed_bat_records":f["count"],"facet_keys":len(facet),"facet_record_sum":sum(facet.values()),
        "registry_queries":census,"registry_enumeration":enumeration,"queried_keys":len(found),
        "status_counts":dict(Counter(r["status"] for r in rows)),"candidates":len(c),"rows":rows}
    write(report,out/"discovery.json");print("DISCOVERY_SUMMARY "+json.dumps({k:v for k,v in report.items() if k!="rows"}),flush=True)
    return c,report

def local(x):return x.rsplit("}",1)[-1].rsplit("/",1)[-1].rsplit("#",1)[-1]
def child(node,name):return next((x for x in node if local(x.tag)==name),None)
def decode_delim(s):
    return s.replace("\\t","\t").replace("\\n","\n").replace("\\r","\r")
def schema(z):
    meta=[p for p in z.namelist() if Path(p).name.lower()=="meta.xml"]
    need(len(meta)==1,"meta.xml uniqueness");raw=z.read(meta[0]);t=ET.fromstring(raw);base=posixpath.dirname(meta[0])
    c=[v for v in t if local(v.tag)=="core"]
    e=[v for v in t if local(v.tag)=="extension" and local(v.attrib.get("rowType",""))=="Occurrence"]
    need(len(c)==1 and local(c[0].attrib.get("rowType",""))=="Event" and len(e)==1,"event core/one occurrence extension")
    def spec(node,idtype):
        files=child(node,"files");need(files is not None,"files");locs=[(v.text or "").strip() for v in files if local(v.tag)=="location"]
        need(len(locs)==1,"single core/extension table")
        path=posixpath.normpath(posixpath.join(base,locs[0]));need(path in z.namelist(),"table member")
        ix=child(node,idtype);need(ix is not None and "index" in ix.attrib,"core/link index")
        fields={}
        for x in node:
            if local(x.tag)!="field":continue
            n=local(x.attrib.get("term",""));i=x.attrib.get("index");d=x.attrib.get("default","")
            if n in fields:
                need(fields[n]==(int(i) if i is not None else None,d),"duplicate field "+n)
            fields[n]=(int(i) if i is not None else None,d)
        return {"path":path,"id_index":int(ix.attrib["index"]),"fields":fields,"encoding":node.attrib.get("encoding","UTF-8"),
                "delimiter":decode_delim(node.attrib.get("fieldsTerminatedBy","\\t")),
                "quote":decode_delim(node.attrib.get("fieldsEnclosedBy","")),"skip":int(node.attrib.get("ignoreHeaderLines","0"))}
    return spec(c[0],"id"),spec(e[0],"coreid"),sha(raw)
def read_rows(z,sp,terms):
    q=sp["quote"];need(len(sp["delimiter"])==1 and len(q)<=1,"CSV separators")
    # Interpret explicit default and field index from meta.xml; never guess by header position.
    with z.open(sp["path"]) as f,io.TextIOWrapper(f,encoding=sp["encoding"],newline="",errors="strict") as h:
        rd=csv.reader(h,delimiter=sp["delimiter"],quotechar=q or None,quoting=csv.QUOTE_MINIMAL if q else csv.QUOTE_NONE)
        for _ in range(sp["skip"]):next(rd)
        for row in rd:
            if not row or not any(row):continue
            need(len(row)>sp["id_index"],"short row")
            o={"_id":row[sp["id_index"]].strip()}
            for term in terms:
                i,d=sp["fields"].get(term,(None,""))
                if i is not None:
                    need(i<len(row),"short declared field "+term)
                    o[term]=row[i].strip() or d
                else:o[term]=d
            yield o
def norm(x):return re.sub(r"\s+"," ",str(x).strip().lower().replace("_"," "))
def num(s):
    try:v=float(s);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
def day_interval(s):
    # Do not promote year/month precision to an exact date.
    try:
        a=s.split("/")
        if len(a)>2 or any(not re.match(r"^\d{4}-\d{2}-\d{2}(?:$|T)",v) for v in a):return None
        lo=dt.date.fromisoformat(a[0][:10]);hi=dt.date.fromisoformat(a[-1][:10])
        return (lo,hi) if lo<=hi else None
    except ValueError:return None
def method(p,title):
    p=norm(p);t=norm(title)
    if re.search(r"roost|hibern|abrigos|winter count",p+" "+t):return "roost"
    if re.search(r"acoust|ultraso|echoloc|detector|audiomoth|sonic|ultrasón",p):return "acoustic"
    if re.search(r"mist.?net|harp.?trap|capture|netting|trapping",p):return "capture"
    return "other_or_unverified"

def source_meta(a):
    m=a.metadata.read_bytes()
    need(hashlib.sha1(b"blob "+str(len(m)).encode()+b"\0"+m).hexdigest()=="f2538374945f602f7c148d1a534be491895cd6e1","metadata blob")
    t=pd.read_csv(io.BytesIO(m));t=t[t["Order.1.2"]=="Chiroptera"]
    allnames=set(t["Binomial.1.2"].map(norm));pos=set(t.loc[t["Number.Cells.Current.Range"]>0,"Binomial.1.2"].map(norm))
    need(len(allnames)==1162 and len(pos)==1141,"species roster")
    fam=set(t["Family.1.2"].map(norm));gen=set(t["Genus.1.2"].map(norm))
    b=a.environment.read_bytes();need(sha(b)=="e2f8ff743ee52ae7c5fd300e84174f7713725345e7121eb0f3357f22d21bc114","expanded archive")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        raw=z.read("all_eligible_cells.csv");need(sha(raw)=="6b16187cd6e7c0fa725f67e8c95b4beeb3db8f1f1b08f1fe412fbd932b800f8d","expanded cells")
    e=pd.read_csv(io.BytesIO(raw));need(len(e)==3038 and not e.cell.duplicated().any(),"environment roster")
    return allnames,pos,fam,gen,set(e.cell.astype(int))
def load_archive(row):
    urls=row.get("archive_urls",[])
    if len(urls)!=1:return None,"ARCHIVE_ENDPOINT_STOP",None
    url=urls[0]
    if urlparse(url).scheme not in ("http","https"):return None,"ARCHIVE_SCHEME_STOP",None
    # The registry sometimes retains historical HTTP links. Prefer the same endpoint over HTTPS.
    trial=[url.replace("http://","https://",1),url] if url.startswith("http://") else [url]
    errors=[]
    for u in dict.fromkeys(trial):
        try:
            buf=bytearray()
            with session().get(u,stream=True,timeout=(20,90)) as r:
                r.raise_for_status()
                if r.headers.get("Content-Length"):need(int(r.headers["Content-Length"])<=120*1024**2,"compressed archive budget")
                for x in r.iter_content(1024*1024):
                    buf.extend(x);need(len(buf)<=120*1024**2,"compressed archive budget")
            return bytes(buf),"OK",u
        except Exception as e:errors.append(type(e).__name__)
    return None,"ARCHIVE_DOWNLOAD_STOP",errors

def audit_one(row,refs):
    allnames,pos,fam,gen,eligible=refs
    base={k:row.get(k) for k in ["key","title","doi","publisher_key","license","citation","indexed_bats_in_period"]}
    base["status"]="START";base["candidate_method_metadata"]=method("",row.get("title",""))
    try:
        lic=str(row.get("license","")).lower()
        if not (lic in ["cc0_1_0","cc_by_4_0","cc_by_nc_4_0"] or re.search(r"creativecommons\.org/(?:publicdomain/zero/1\.0|licenses/by(?:-nc)?/4\.0)",lic)):
            base["status"]="LICENSE_STOP";return base
        b,status,ep=load_archive(row)
        if b is None:base.update(status=status,transport=ep);return base
        base.update(archive_sha256=sha(b),bytes=len(b),endpoint=ep)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            need(sum(x.file_size for x in z.infolist())<=400*1024**2,"uncompressed budget")
            need(z.testzip() is None,"CRC")
            es,os,mh=schema(z);base.update(meta_sha256=mh,core_fields=sorted(es["fields"]),occurrence_fields=sorted(os["fields"]))
            em=[n for n in z.namelist() if Path(n).name.lower()=="eml.xml"]
            base["eml_sha256"]=sha(z.read(em[0])) if len(em)==1 else None
            events={};seen=set();dups=0;parent=set()
            for e in read_rows(z,es,EVENT):
                need(e["_id"] and e["eventID"],"missing event identity")
                need(e["_id"] not in events,"duplicate core id")
                if e["eventID"] in seen:dups+=1
                seen.add(e["eventID"]);events[e["_id"]]=e
                if e["parentEventID"]:parent.add(e["parentEventID"])
            base.update(core_events=len(events),duplicate_eventIDs=dups)
            need(dups==0,"duplicate eventIDs")
            c=Counter();det=defaultdict(lambda:{"all":set(),"mapped":set(),"status":0,"conflict":False,"unresolved_status":False,"nonbat":0})
            taxa=set();detected=set();record_ids=set()
            for o in read_rows(z,os,NAMES):
                c["occurrence_rows"]+=1
                if o["_id"] not in events:c["orphan_occurrence_rows"]+=1;continue
                name=norm(o["scientificName"]);tokens=name.split()
                two=" ".join(tokens[:2]);g=norm(o["genus"])
                bat=(norm(o["order"])=="chiroptera" or norm(o["family"]) in fam or g in gen or (tokens and tokens[0] in gen) or two in allnames or name=="chiroptera")
                if not bat:det[o["_id"]]["nonbat"]+=1;continue
                c["bat_candidate_rows"]+=1
                if o["occurrenceID"]:
                    if o["occurrenceID"] in record_ids:c["duplicate_bat_occurrenceID_rows"]+=1
                    record_ids.add(o["occurrenceID"])
                status=norm(o["occurrenceStatus"]);n=num(o["individualCount"])
                if status in ("present","absent"):c["explicit_"+status+"_rows"]+=1
                else:c["missing_or_other_status_rows"]+=1
                if status=="present" and n is not None and n<=0 or status=="absent" and n is not None and n>0:
                    c["status_count_conflict_rows"]+=1;det[o["_id"]]["conflict"]=True
                if status not in ("present","absent"):
                    det[o["_id"]]["unresolved_status"]=True
                    if n is not None and n>0:c["positive_count_without_status"]+=1
                    continue
                d=det[o["_id"]];d["status"]+=1
                if status=="present":
                    label=name or g or norm(o["family"]) or "unresolved bat"
                    # Do not split phonic groups or qualified identifications into species.
                    exact=norm(o["taxonRank"])=="species" and two in pos and not re.search(r"[/+|]|\b(?:cf|aff|complex|group|or|and|sensu lato)\b",name)
                    if g and (not tokens or g!=tokens[0]):exact=False
                    if o["specificEpithet"] and (len(tokens)<2 or norm(o["specificEpithet"])!=tokens[1]):exact=False
                    d["all"].add(two if exact else label)
                    if exact:d["mapped"].add(two);detected.add(two);c["positive_exact_rows"]+=1
                    else:c["positive_unresolved_rows"]+=1
                if two in pos:taxa.add(two)
            base["occurrence_census"]=dict(c)
            need(c["orphan_occurrence_rows"]==0,"orphan links")
            need(c["duplicate_bat_occurrenceID_rows"]==0,"duplicate bat occurrence ids")
            base.update(mapped_name_candidates=len(taxa),mapped_detected_species=len(detected))
            tr=Transformer.from_crs(4326,6933,always_xy=True);attr=Counter();permethod=defaultdict(Counter);groups=defaultdict(list);source_countries=set()
            for eid,e in events.items():
                d=det.get(eid)
                if not d or (not d["status"] and not d["unresolved_status"]):continue
                attr["events_with_bat_candidate"]+=1
                days=day_interval(e["eventDate"])
                if not days:attr["date_unresolved"]+=1;continue
                if not(START<=days[0]<=days[1]<=END):attr["outside_period"]+=1;continue
                attr["events_in_period"]+=1
                country=e["countryCode"] or e["country"]
                if country:source_countries.add(country)
                met=method(e["samplingProtocol"],row.get("title",""));permethod[met]["period_events"]+=1
                if d["all"]:attr["events_positive"]+=1
                if not d["status"] or d["conflict"] or d["unresolved_status"]:attr["status_gate_stop"]+=1;continue
                la,lo=num(e["decimalLatitude"]),num(e["decimalLongitude"]);unc=num(e["coordinateUncertaintyInMeters"])
                if la is None or lo is None or not(-90<=la<=90 and -180<=lo<=180) or norm(e["geodeticDatum"]).replace(" ","") not in ("wgs84","epsg:4326","epsg4326","wgs1984"):
                    attr["coordinate_or_datum_stop"]+=1;continue
                if unc is None or not 0<=unc<=1000:attr["uncertainty_stop"]+=1;continue
                if not e["locationID"] or not e["samplingProtocol"] or not country:attr["location_protocol_country_stop"]+=1;continue
                effort=num(e["sampleSizeValue"])
                if effort is None or effort<=0 or not e["sampleSizeUnit"]:attr["effort_stop"]+=1;continue
                if days[0].year!=days[1].year or (days[0].month-1)//3!=(days[1].month-1)//3:attr["cross_quarter_stop"]+=1;continue
                x,y=tr.transform(lo,la)
                r=int(np.floor((7348382-y)/96514.95774647887));j=int(np.floor((x+17367529)/96486.27222222222));cell=r*360+j if 0<=r<142 and 0<=j<360 else -1
                block=(math.floor(x/12000),math.floor(y/12000))
                attr["valid_events"]+=1;permethod[met]["valid_events"]+=1
                groups[(country,e["locationID"],days[0].year,(days[0].month-1)//3+1,norm(e["samplingProtocol"]),norm(e["sampleSizeUnit"]),effort,met)].append((block,cell,d["all"],d["mapped"],days))
            cand=defaultdict(list);gs=Counter();pooled_species=set();sites=set()
            for k,v in groups.items():
                country,loc,year,quarter,proto,unit,effort,met=k;gs["site_strata"]+=1
                if len(v)<3:gs["lt3_events"]+=1;continue
                if len(set(a[4] for a in v))<3:gs["lt3_distinct_event_dates"]+=1;continue
                if len(set(a[0] for a in v))!=1:gs["site_grid_inconsistent"]+=1;continue
                alltax=set().union(*(a[2] for a in v));mapped=set().union(*(a[3] for a in v))
                if len(mapped)<3:gs["lt3_species"]+=1;continue
                if len(mapped)/max(1,len(alltax))<.8:gs["lt80pct_exact"]+=1;continue
                gs["eligible_site_strata"]+=1;pooled_species.update(mapped);sites.add((country,loc));permethod[met]["eligible_site_strata"]+=1
                cells=set(a[1] for a in v);cell=next(iter(cells)) if len(cells)==1 else -1
                cand[(country,year,quarter,proto,unit,effort,met)].append((loc,v[0][0],cell,len(v),mapped))
            stratum=[]
            for k,v in sorted(cand.items()):
                country,year,quarter,proto,unit,effort,met=k
                n=len(set(a[0] for a in v));n12=len(set(a[1] for a in v));n96=len(set(a[2] for a in v if a[2] in eligible))
                good=[a for a in v if a[2] in eligible];ng=len(set(a[0] for a in good))
                stratum.append({"country":country,"year":year,"quarter":quarter,"method":met,"protocol":proto[:160],"effort_unit":unit[:60],"effort":effort,
                    "sites":n,"events":sum(a[3] for a in v),"analysis_blocks_12km":n12,"prior_coarse_env_cells":n96,"coarse_matched_sites":ng,
                    "mapped_species":len(set().union(*(a[4] for a in v))),"native_candidate":bool(n>=5 and n12>=3),
                    "coarse_candidate":bool(ng>=5 and len(set(a[1] for a in good))>=3 and n96>=2)})
            base.update(status="AUDITED",event_attrition=dict(attr),site_attrition=dict(gs),method_census={k:dict(v) for k,v in permethod.items()},
                        countries=sorted(source_countries),eligible_sites=len(sites),eligible_detected_species=len(pooled_species),
                        comparable_strata=stratum,native_candidate_strata=sum(x["native_candidate"] for x in stratum),
                        coarse_candidate_strata=sum(x["coarse_candidate"] for x in stratum),
                        limitation="Unverified program independence and automated protocol labels; 12km analysis blocks are not native GEDI-valid pixel support.")
        return base
    except Exception as e:
        base.update(status="SOURCE_QC_STOP",error_type=type(e).__name__)
        if isinstance(e,ValueError):base["reason"]=str(e)[:150]
        return base

def main():
    p=argparse.ArgumentParser()
    for k in ("metadata","environment","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    refs=source_meta(a)
    c,dis=discover(a.out)
    if len(c)>60:
        result={"status":"CANDIDATE_BUDGET_STOP","candidates":len(c),"rows":[]}
    else:
        rows=[]
        with cf.ThreadPoolExecutor(max_workers=2) as pool:
            for r in pool.map(lambda x:audit_one(x,refs),c):
                rows.append(r);write({"status":"PARTIAL","rows":rows},a.out/"admission.json")
                print("SOURCE_DONE "+json.dumps({k:r.get(k) for k in ["key","status","core_events","eligible_sites","native_candidate_strata","coarse_candidate_strata","reason"]}),flush=True)
        result={"status":"AUDIT_COMPLETE","candidates":len(c),"status_counts":dict(Counter(r["status"] for r in rows)),
                "rows":rows,"native_candidate_datasets":[r["key"] for r in rows if r.get("native_candidate_strata",0)>0],
                "coarse_candidate_datasets":[r["key"] for r in rows if r.get("coarse_candidate_strata",0)>0]}
    write(result,a.out/"admission.json")
    print("GBIF_EVENT_RESULT "+json.dumps({k:v for k,v in result.items() if k!="rows"}),flush=True)
if __name__=="__main__":main()
