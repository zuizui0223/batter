"""FG10 source-only intake: original Marcgravia workbooks and priority bibliography."""
import csv,io,hashlib,json,zipfile,sys,re,urllib.request,urllib.parse,concurrent.futures
from pathlib import Path
import openpyxl
ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def req(v,m):
    if not v:raise ValueError(m)
def arc(p,pin):
    b=p.read_bytes();req(sha(b)==pin,p.name+" SHA256");z=zipfile.ZipFile(io.BytesIO(b));req(z.testzip() is None,"CRC");return z
def member(z,n):
    a=[x for x in z.namelist() if Path(x).name==n];req(len(a)==1,n);return z.read(a[0])
def norm(s):return " ".join(str(s or "").strip().casefold().replace("_"," ").split())
def fetch(url,cap=12*1024**2,timeout=20):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"FG10 academic source retrieval","Accept":"application/json, */*"}),timeout=timeout) as r:
        b=r.read(cap+1);ct=r.headers.get("Content-Type","")
    req(len(b)<=cap,"size cap")
    return b,ct
A=arc(ROOT/"fg9_audit.zip","b5db0f36a02b6d9e4356252dd8ecc29c50c9aa24e27f1efd2e39bcc2bf49f3e7")
B=arc(ROOT/"fg8.zip","8a5ab30ccb1d7dcf1997dc82a4489cc2fcdeba1e21b56e3abffeb2f9fa070976")
P=list(csv.DictReader(io.StringIO(member(B,"plant_trait_ledger.csv").decode("utf-8-sig"))));req(len(P)==170,"170 plant roster")
ids={norm(r["taxon_name"]):r["id"] for r in P};req(len(ids)==170,"unique names")
q=list(csv.DictReader(io.StringIO(member(A,"phenology_candidate_queue.csv").decode("utf-8-sig"))))
q=[r for r in q if all(norm(r[k])=="true" for k in ("direct_marked","not_litter_trap","species_ge30"))];req(len(q)==35,"35 frozen study rows")
(OUT/"priority_rows.csv").write_text(member(A,"phenology_candidate_queue.csv").decode("utf-8-sig"))
groups={}
for r in q:groups.setdefault((r["Reference"],r["URL ref"]),[]).append(r)
def crossref(item):
    (ref,url),rows=item
    out={"reference":ref,"source_url":url,"study_ids":[r["ID"] for r in rows],"countries":sorted({r["Country"] for r in rows}),"status":"NO_DOI_IN_INVENTORY"}
    m=re.search(r"10\.\d{4,9}/[^\s]+",url)
    if not m:return out
    doi=m.group(0).rstrip(".")
    out["doi"]=doi
    try:
        b,ct=fetch("https://api.crossref.org/works/"+urllib.parse.quote(doi,safe=""),cap=2*1024**2,timeout=10)
        v=json.loads(b)["message"]
        req(norm(v.get("DOI"))==norm(doi),"DOI identity")
        n=sha(b)[:16]+".json";(OUT/n).write_bytes(b)
        ab=re.sub(r"<[^>]+>"," ",v.get("abstract",""))
        out.update(status="METADATA_ONLY",title=v.get("title",[]),abstract=ab,links=v.get("link",[]),source_hash=sha(b),metadata_file=n,relation=v.get("relation",{}))
    except Exception as e:out.update(status="METADATA_STOP",error=str(e))
    return out
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:queue=list(ex.map(crossref,groups.items()))
(OUT/"priority_metadata.json").write_text(json.dumps(queue,indent=2,ensure_ascii=False)+"\n")
report={"stage":"FG10","food_roster_match":ids.get("marcgravia longifolia"),"priority_study_rows":len(q),"priority_unique_reference_url":len(groups),"metadata_status":dict(__import__("collections").Counter(r["status"] for r in queue)),"new_bat_outcomes_read":False,"marcgravia":{}}
def zenodo(record):
    r={"record":record,"status":"SOURCE_STOP","files":[]}
    try:
        b,_=fetch("https://zenodo.org/api/records/"+str(record),cap=3*1024**2)
        m=json.loads(b);req(str(m["id"])==str(record),"record ID")
        r.update(title=m["metadata"]["title"],doi=m["metadata"].get("doi"),metadata_sha256=sha(b))
        (OUT/f"zenodo_{record}.json").write_bytes(b)
        for f in m.get("files",[]):
            key=f["key"];req(Path(key).name==key,"safe filename")
            url=f"https://zenodo.org/records/{record}/files/"+urllib.parse.quote(key)+"?download=1"
            e={"name":key,"url":url,"publisher_checksum":f["checksum"],"publisher_size":f["size"]}
            try:
                if f["size"]>10*1024**2:raise ValueError("file exceeds intake limit")
                raw,ct=fetch(url);req(len(raw)==f["size"],"size")
                method,h=f["checksum"].split(":",1);req(hashlib.new(method,raw).hexdigest()==h,"publisher checksum")
                path=OUT/f"{record}_{key}";path.write_bytes(raw)
                e.update(status="PASS",sha256=sha(raw),bytes=len(raw))
                if key.lower().endswith(".xlsx"):
                    wb=openpyxl.load_workbook(path,read_only=True,data_only=True)
                    tabs=[]
                    for i,s in enumerate(wb):
                        a=list(s.values);p=OUT/f"{record}_{Path(key).stem}_{i}.csv"
                        with p.open("w",newline="",encoding="utf-8") as fp:csv.writer(fp).writerows(a)
                        # Data sheets: schema/header only, definitions sheet can be inspected in full.
                        defs=bool(re.search(r"description|definition|explanation|legend|read.?me|metadata",s.title,re.I))
                        tabs.append({"sheet":s.title,"rows":len(a),"columns":s.max_column,"file":p.name,"header":a[:min(len(a),1)],"definitions":a if defs else None})
                    e["sheets"]=tabs
            except Exception as ex:e.update(status="SOURCE_STOP",error=str(ex))
            r["files"].append(e)
        r["status"]="PASS" if r["files"] and all(e["status"]=="PASS" for e in r["files"]) else "PARTIAL"
    except Exception as e:r["error"]=str(e)
    return r
report["marcgravia"]=zenodo(6799010)
# Legitimate public OA metadata check only, not access circumvention.
doi="10.1111/j.1744-7429.2002.tb00535.x"
try:
    raw,_=fetch("https://api.openalex.org/works/https://doi.org/"+doi,cap=3*1024**2)
    x=json.loads(raw);req(norm(x["doi"]).endswith(doi),"OpenAlex identity")
    (OUT/"schaefer_openalex.json").write_bytes(raw)
    report["venezuela"]={"title":x.get("title"),"oa":x.get("open_access"),"locations":[{"landing_page_url":a.get("landing_page_url"),"pdf_url":a.get("pdf_url"),"is_oa":a.get("is_oa")} for a in x.get("locations",[])],"status":"METADATA_ONLY"}
except Exception as e:report["venezuela"]={"status":"METADATA_STOP","error":str(e)}
# Do not print original full article text; retain source metadata for audit.
report["priority_summary"]=[{"reference":r["reference"],"study_ids":r["study_ids"],"status":r["status"],"doi":r.get("doi"),"title":r.get("title"),"abstract_present":bool(r.get("abstract")),"links_n":len(r.get("links",[]))} for r in queue]
(OUT/"intake.json").write_text(json.dumps(report,indent=2,ensure_ascii=False,default=str)+"\n")
print("FG10_INTAKE",json.dumps(report,ensure_ascii=False,default=str),flush=True)
