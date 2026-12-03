"""FD12 bounded retrieval of public processed dietary source files."""
import hashlib,json,pathlib,re,io,zipfile
from urllib.parse import urlparse,quote
import requests
root=pathlib.Path("fd12_intake");root.mkdir(exist_ok=True);raw=root/"raw";raw.mkdir(exist_ok=True)
S=requests.Session();S.headers.update({"User-Agent":"vertical-FD-source-audit/1.0 academic reproducibility","Accept-Encoding":"identity"})
R={"stage":"FD12","records":[],"errors":[],"metadata":{}}
def save(): (root/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False))
def get(url,cap=30*1024*1024):
    if urlparse(url).scheme!="https":raise ValueError("not HTTPS")
    with S.get(url,timeout=(8,20),stream=True) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>cap:raise ValueError("size cap")
        return bytes(b),r.url,r.headers.get("Content-Type","")
def getj(url):return json.loads(get(url,4*1024*1024)[0])
def record(source,name,b,u,ct,expected=None):
    if not b or b"<html" in b[:1024].lower() or b"<!doctype html" in b[:1024].lower():raise ValueError("empty or HTML")
    if expected:
        algo,h=expected.split(":",1)
        if hashlib.new(algo,b).hexdigest()!=h:raise ValueError("digest mismatch")
    p=raw/(source+"__"+re.sub(r"[^a-zA-Z0-9_.-]","_",pathlib.PurePosixPath(name).name))
    if p.exists():raise ValueError("duplicate name")
    p.write_bytes(b);R["records"].append({"source":source,"name":name,"file":p.name,"url":u,"content_type":ct,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest(),"expected_digest":expected});save()
def attempt(source,name,url,expected=None):
    try:
        b,u,c=get(url);record(source,name,b,u,c,expected)
    except Exception as e:R["errors"].append({"source":source,"name":name,"error":str(e)[:500]});save()
try:
    coll=getj("https://api.figshare.com/v2/collections/3306933/articles?page_size=100")
    R["metadata"]["elton_collection"]=coll;save()
    for a in coll:
        z=getj("https://api.figshare.com/v2/articles/"+str(a["id"]));R["metadata"]["figshare_"+str(a["id"])]=z;save()
        for f in z.get("files",[]):
            name=f["name"]
            if re.search(r"mam(func|mal)|readme|metadata",name,re.I) and f.get("size",0)<20*1024*1024:
                md5=f.get("computed_md5") or f.get("supplied_md5")
                attempt("elton",name,f["downloadUrl"],"md5:"+md5 if md5 else None)
except Exception as e:R["errors"].append({"source":"elton_metadata","error":str(e)[:500]});save()
for id,source in [(3610756,"alberdi"),(5076026,"andriollo")]:
    try:
        z=getj("https://zenodo.org/api/records/"+str(id))
        R["metadata"][source]={"title":z.get("metadata",{}).get("title"),"doi":z.get("doi"),"files":z.get("files",[])};save()
        for f in z.get("files",[]):
            name=f["key"];size=f.get("size",0)
            if size>20*1024*1024 or not re.search(r"\.(csv|tsv|txt|xlsx|rds|rdata|zip|r|json)$",name,re.I) or re.search(r"fastq|raw.read|sequence.read|bam|genome",name,re.I):continue
            if source=="andriollo" and name!="Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv":continue
            attempt(source,name,f["links"]["self"],f.get("checksum"))
    except Exception as e:R["errors"].append({"source":source+"_metadata","error":str(e)[:500]});save()
attempt("alberdi_publisher","41467_2020_14961_MOESM4_ESM.zip","https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-020-14961-2/MediaObjects/41467_2020_14961_MOESM4_ESM.zip")
try:
    repo=getj("https://api.github.com/repos/Perea1332/WinterBatDiet");branch=repo["default_branch"]
    h=getj("https://api.github.com/repos/Perea1332/WinterBatDiet/commits/"+quote(branch,safe=""));sha=h["sha"]
    t=getj("https://api.github.com/repos/Perea1332/WinterBatDiet/git/trees/"+sha+"?recursive=1")
    R["metadata"]["mexico"]={"sha":sha,"tree":t};save()
    for f in t.get("tree",[]):
        name=f["path"]
        if f["type"]!="blob" or f.get("size",0)>8*1024*1024 or not re.search(r"\.(csv|tsv|txt|xlsx|r|rmd|md)$",name,re.I):continue
        if re.search(r"fastq|raw.read|sequence.read",name,re.I):continue
        attempt("mexico",name,"https://raw.githubusercontent.com/Perea1332/WinterBatDiet/"+sha+"/"+quote(name))
except Exception as e:R["errors"].append({"source":"mexico_metadata","error":str(e)[:500]});save()
R["status"]="INTAKE_ONLY" if R["records"] else "ACCESS_STOP";save()
print(json.dumps({"status":R["status"],"records":R["records"],"errors":R["errors"]},indent=2))
