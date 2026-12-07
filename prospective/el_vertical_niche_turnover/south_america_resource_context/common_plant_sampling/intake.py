import csv,json,hashlib,threading,time,requests,zipfile,io
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
O=Path("common_plant_facets");O.mkdir(exist_ok=True)
H=Path(__file__).parent
sha=lambda b:hashlib.sha256(b).hexdigest()
assert sha((H/"resource_names.csv").read_bytes())=="c1cf85bfe06003099fb20b04f83725ac96fea51801dbd84e90fadee5784da094"
assert sha((H/"candidate_cells.csv").read_bytes())=="425f94292bb0e8e9d423f247010b5d12b36821716049b55ad81e486d533bf8b3"
names=list(csv.DictReader((H/"resource_names.csv").open()))
cells=list(csv.DictReader((H/"candidate_cells.csv").open()))
assert len(names)==218 and len(cells)==298
lock=threading.Lock();last=0.;stop=threading.Event()
base=[("checklistKey","d7dddbf4-2cf0-4f39-9b2a-bb099caae36c"),("year","1950,2023"),("coordinateUncertaintyInMeters","0,10000"),("hasCoordinate","true"),("hasGeospatialIssue","false"),("occurrenceStatus","PRESENT"),("basisOfRecord","PRESERVED_SPECIMEN"),("basisOfRecord","HUMAN_OBSERVATION")]
def get(path,params):
    global last
    with lock:
        if stop.is_set():raise RuntimeError("RATE_LIMIT_STOP")
        wait=max(0,last+.36-time.monotonic())
        if wait:time.sleep(wait)
        last=time.monotonic()
    with requests.get("https://api.gbif.org/v1/"+path,params=params,timeout=(10,35),headers={"User-Agent":"batter public research source audit (+https://github.com/zuizui0223/batter)"}) as r:
        if r.status_code==429:stop.set()
        a={"url":r.url,"http":r.status_code,"sha256":sha(r.content)}
        if r.status_code!=200:return None,a
        return r.json(),a
def match(row):
    n=row["accepted_name"];q={"name":n}
    try:
        d,rec=get("species/match",{"name":n,"kingdom":"Plantae","rank":"SPECIES","strict":"true"})
        q.update(match=d,receipt=rec)
        if not d or d.get("matchType")!="EXACT" or str(d.get("canonicalName","")).casefold()!=n or d.get("rank")!="SPECIES" or d.get("kingdom")!="Plantae" or d.get("status") not in ("ACCEPTED","SYNONYM"):
            q["status"]="MATCH_STOP";return q
        k=d.get("acceptedUsageKey",d.get("usageKey"))
        if d["status"]=="SYNONYM":
            a,r=get("species/"+str(k),{});q.update(accepted=a,accepted_receipt=r)
            if not a or a.get("rank")!="SPECIES" or a.get("taxonomicStatus")!="ACCEPTED":q["status"]="ACCEPTED_STOP";return q
            g=a.get("genusKey")
        else:g=d.get("genusKey")
        if not isinstance(k,int) or not isinstance(g,int):q["status"]="KEY_STOP";return q
        q.update(status="MATCHED",key=k,genus_key=g,taxonomic_status=d["status"])
    except Exception as e:q.update(status="ERROR",error=repr(e)[:300])
    return q
raw=Path("prior_matches.zip").read_bytes()
assert sha(raw)=="e9db6b60acb570af836727bf4ab6ddfab6e146bcfaeee314c8cbe9b6b4b4422f"
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    assert z.testzip() is None
    matches=json.loads(z.read("matches.json"))
assert [q["name"] for q in matches]==[n["accepted_name"] for n in names]
assert all(q["status"]=="MATCHED" for q in matches)
(O/"matches.json").write_text(json.dumps(matches,indent=2,ensure_ascii=False))
good=[q for q in matches if q["status"]=="MATCHED"]
keys=sorted(set(q["key"] for q in good));genera=sorted(set(q["genus_key"] for q in good))
report={"names":len(names),"matched_names":len(good),"distinct_resource_keys":len(keys),"genus_keys":len(genera),"requested_cells":len(cells),"base_filters":base,"pilot":[],"status":"START"}
def save():
    (O/"receipt.json").write_text(json.dumps(report,indent=2))
    print(json.dumps({k:v for k,v in report.items() if k!="pilot"}),flush=True)
if len(good)<.9*len(names) or len(keys)<.9*len(names) or stop.is_set():
    report["status"]="TAXON_SUPPORT_STOP";save();raise SystemExit(0)
def facets(row,taxa,only=False):
    l=max(float(row["lon_min"]),-90);r=min(float(row["lon_max"]),-30)
    b=max(float(row["lat_min"]),-60);t=min(float(row["lat_max"]),15)
    assert l<r and b<t
    params=base+[("decimalLongitude",f"{l:.10f},{r-1e-9:.10f}"),("decimalLatitude",f"{b+1e-9:.10f},{t:.10f}"),("limit",0),("facet","speciesKey"),("facetLimit",100),("facetMincount",1)]
    if not only:params += [("facet","datasetKey")]
    params += [("taxonKey",k) for k in taxa]
    receipts=[];s={};ds={};total=None
    for offset in range(0,10000,100):
        d,rr=get("occurrence/search",params+[("facetOffset",offset)])
        receipts.append(rr)
        if d is None:return {"status":"HTTP_STOP","pages":receipts}
        assert d.get("limit")==0 and not d.get("results")
        if total is None:total=int(d["count"])
        assert int(d["count"])==total
        fs={str(x["field"]).replace("_","").lower():x["counts"] for x in d["facets"]}
        def table(field):
            a=fs.get(field,[]);v={str(x["name"]):int(x["count"]) for x in a}
            assert len(v)==len(a) and len(v)<=100 and all(n>0 for n in v.values())
            return v
        ss=table("specieskey");dd=table("datasetkey")
        assert not(set(s)&set(ss)) and not(set(ds)&set(dd))
        s.update(ss);ds.update(dd)
        rr.update(total=total,offset=offset,species_buckets=len(ss),dataset_buckets=len(dd))
        if len(ss)<100 and len(dd)<100:break
    else:return {"status":"FACET_TRUNCATION_STOP","pages":receipts,"total":total}
    assert sum(s.values())<=total and sum(ds.values())<=total and all(k.isdigit() for k in s)
    if total>0 and not s:return {"status":"SPECIES_SCHEMA_STOP","pages":receipts,"total":total}
    if not only and sum(ds.values())!=total:return {"status":"DATASET_CLOSURE_STOP","pages":receipts,"total":total,"dataset_count":sum(ds.values())}
    return {"status":"COMPLETE","pages":receipts,"total":total,"species":s,"datasets":ds}
ks=set(map(str,keys));cache={}
for j in [len(cells)//6,len(cells)//2,5*len(cells)//6]:
    row=cells[j];pid=int(row["parent_id"])
    try:
        a=facets(row,genera)
        chunks=[facets(row,keys[j:j+80],True) for j in range(0,len(keys),80)]
        b={"status":"COMPLETE","species":{},"chunks":chunks,"total":0}
        for q in chunks:
            if q["status"]!="COMPLETE":b["status"]="CHUNK_STOP";continue
            assert not (set(b["species"]) & set(q["species"]))
            b["species"].update(q["species"]);b["total"]+=q["total"]
        eq=a["status"]==b["status"]=="COMPLETE" and {k:v for k,v in a["species"].items() if k in ks}==b["species"] and set(b["species"])<=ks
        report["pilot"].append({"pid":pid,"passed":eq,"target_group":a,"resource_only":b})
        if eq:cache[pid]=a
    except Exception as e:report["pilot"].append({"pid":pid,"passed":False,"error":repr(e)[:300]})
if not all(q["passed"] for q in report["pilot"]) or not any(q.get("resource_only",{}).get("species") for q in report["pilot"]):
    report["status"]="FACET_PILOT_STOP";save();raise SystemExit(0)
def one(row):
    pid=int(row["parent_id"])
    try:return pid,facets(row,genera)
    except Exception as e:return pid,{"status":"ERROR","error":repr(e)[:300]}
with ThreadPoolExecutor(max_workers=5) as ex:
    cache.update(dict(ex.map(one,[r for r in cells if int(r["parent_id"]) not in cache])))
with (O/"cell_facets.jsonl").open("w") as f:
    for row in cells:
        pid=int(row["parent_id"]);f.write(json.dumps({"parent_id":pid,**cache[pid]},ensure_ascii=False,separators=(",",":"))+"\n")
report.update(status="FACET_INTAKE_COMPLETE",status_counts={s:sum(v["status"]==s for v in cache.values()) for s in set(v["status"] for v in cache.values())},rate_limited=stop.is_set(),facet_sha256=sha((O/"cell_facets.jsonl").read_bytes()))
save()
