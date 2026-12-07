import requests, csv, json, hashlib, gzip, time, threading, math
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
out=Path("gbif_plant_gap");out.mkdir(exist_ok=True)
names=Path(__file__).with_name("gbif_gap_names.txt").read_text().splitlines()
assert len(names)==len(set(names))==73
lock=threading.Lock();last=0.;stopped=threading.Event()
API="https://api.gbif.org/v1/"
headers={"User-Agent":"batter-research-source-audit (+https://github.com/zuizui0223/batter)"}
def get(path,params):
    global last
    with lock:
        if stopped.is_set():raise RuntimeError("RATE_LIMIT_STOP")
        wait=max(0,last+0.36-time.monotonic())
        if wait:time.sleep(wait)
        last=time.monotonic()
    with requests.get(API+path,params=params,headers=headers,timeout=(10,35)) as r:
        if r.status_code==429:stopped.set()
        receipt={"url":r.url,"http":r.status_code,"body_sha256":hashlib.sha256(r.content).hexdigest()}
        if r.status_code!=200:return None,receipt
        return r.json(),receipt
base=[("checklistKey","d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"),("decimalLatitude","-60,15"),("decimalLongitude","-90,-30"),("year","1950,2023"),("coordinateUncertaintyInMeters","0,10000"),("hasCoordinate","true"),("hasGeospatialIssue","false"),("occurrenceStatus","PRESENT"),("basisOfRecord","PRESERVED_SPECIMEN"),("basisOfRecord","HUMAN_OBSERVATION")]
fields=["key","datasetKey","license","basisOfRecord","speciesKey","taxonKey","species","scientificName","decimalLatitude","decimalLongitude","coordinateUncertaintyInMeters","year","countryCode","occurrenceStatus","hasGeospatialIssues","establishmentMeans","issues"]
def match(name):
    a={"query_name":name}
    try:
        d,rec=get("species/match",{"name":name,"rank":"SPECIES","kingdom":"Plantae","strict":"true"});a["match_request"]=rec;a["match_response"]=d
        if not d:a["status"]="MATCH_HTTP_STOP";return a
        canonical=str(d.get("canonicalName","")).casefold()
        if d.get("matchType")!="EXACT" or canonical!=name or d.get("rank")!="SPECIES" or d.get("kingdom")!="Plantae" or d.get("status") not in ("ACCEPTED","SYNONYM"):
            a["status"]="MATCH_NOT_ADMITTED";return a
        k=d.get("acceptedUsageKey",d.get("usageKey"))
        if not isinstance(k,int):a["status"]="KEY_STOP";return a
        a.update(status="MATCHED",accepted_key=k,taxonomic_status=d["status"])
    except Exception as e:a.update(status="MATCH_STOP",error=repr(e))
    return a
def page(k,offset):
    d,rec=get("occurrence/search",base+[("taxonKey",k),("limit",300),("offset",offset)])
    if d is None:return None,rec,[]
    rows=d.get("results")
    if not isinstance(rows,list):raise ValueError("invalid page")
    # Keep minimal observation fields; audit row constraints locally as well.
    selected=[{f:r.get(f) for f in fields} for r in rows]
    rec.update(count=d.get("count"),end=d.get("endOfRecords"),offset=d.get("offset"),rows=len(rows))
    return d,rec,selected
def first(a):
    if a["status"]!="MATCHED":return a,[]
    try:
        d,rec,rows=page(a["accepted_key"],0);a["pages"]=[rec]
        if d is None:a["status"]="OCCURRENCE_HTTP_STOP";return a,[]
        a.update(status="FIRST_PAGE",total_count=int(d["count"]),first_count=len(rows))
        return a,rows
    except Exception as e:a.update(status="OCCURRENCE_STOP",error=repr(e));return a,[]
with ThreadPoolExecutor(max_workers=4) as ex:matches=list(ex.map(match,names))
# Avoid querying the same accepted taxon under multiple input names.
keys={}
for a in matches:
    if a["status"]=="MATCHED":keys.setdefault(a["accepted_key"],[]).append(a)
for k,aa in keys.items():
    if len(aa)>1:
        for a in aa:a["status"]="DUPLICATE_KEY_STOP"
with ThreadPoolExecutor(max_workers=4) as ex:result=list(ex.map(first,matches))
additional=sum(max(0,math.ceil(a["total_count"]/300)-1) for a,rows in result if a["status"]=="FIRST_PAGE")
full_budget=(additional<=100 and not stopped.is_set())
if full_budget:
    def finish(item):
        a,rows=item
        if a["status"]!="FIRST_PAGE":return a,rows
        try:
            expected=a["total_count"]
            for offset in range(300,expected,300):
                d,rec,rr=page(a["accepted_key"],offset);a["pages"].append(rec)
                if d is None or int(d["count"])!=expected or d.get("offset")!=offset:raise ValueError("count/offset/HTTP changed")
                rows.extend(rr)
            if len(rows)==expected and len({x["key"] for x in rows})==len(rows):
                a["status"]="COMPLETE_QUERY"
            else:a["status"]="PAGING_CLOSURE_STOP"
        except Exception as e:a.update(status="PAGING_STOP",error=repr(e))
        return a,rows
    with ThreadPoolExecutor(max_workers=4) as ex:result=list(ex.map(finish,result))
else:
    for a,rows in result:
        if a["status"]=="FIRST_PAGE":
            if len(rows)==a["total_count"] and len({x["key"] for x in rows})==len(rows):a["status"]="COMPLETE_QUERY"
            else:a["status"]="FIRST_PAGE_LOWER_BOUND"
N=0
with gzip.open(out/"occurrences.csv.gz","wt",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f,fieldnames=["query_name","accepted_key","taxonomic_status"]+fields);w.writeheader()
    for a,rows in result:
        a["retrieved_rows"]=len(rows)
        for row in rows:
            w.writerow({"query_name":a["query_name"],"accepted_key":a.get("accepted_key"),"taxonomic_status":a.get("taxonomic_status"),**row});N+=1
report={"query_names":names,"base_filters":base,"additional_pages_required":additional,"full_budget_admitted":full_budget,"rate_limited":stopped.is_set(),"records_retrieved":N,"taxa":[a for a,_ in result]}
(out/"receipt.json").write_text(json.dumps(report,ensure_ascii=False,indent=2))
print(json.dumps({"names":len(names),"additional_pages":additional,"full_budget":full_budget,"rate_limited":stopped.is_set(),"rows":N,"statuses":{s:sum(a["status"]==s for a,_ in result) for s in set(a["status"] for a,_ in result)}}))
