"""FD9 bounded original-data acquisition; records failure explicitly, never treats HTTP 200 HTML as data."""
import csv, hashlib, io, json, pathlib, re, time
from urllib.parse import quote, urljoin, urlparse
import requests
OUT=pathlib.Path("fd9_source_intake"); OUT.mkdir(exist_ok=True)
RAW=OUT/"raw"; RAW.mkdir(exist_ok=True)
MAX=35*1024*1024
S=requests.Session(); S.headers.update({"User-Agent":"vertical-FD-research-source-audit/1.0 (academic data reproducibility)","Accept-Encoding":"identity"})
receipt={"stage":"FD9","status":"ACQUISITION_ONLY","records":[],"errors":[],"dryad":{}}
def save(): (OUT/"receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False))
def get(url, limit=MAX):
    if urlparse(url).scheme!="https": raise ValueError("non-HTTPS")
    with S.get(url,timeout=(8,20),stream=True) as r:
        r.raise_for_status()
        chunks=[]; total=0
        for x in r.iter_content(65536):
            total+=len(x)
            if total>limit: raise ValueError("size cap")
            chunks.append(x)
        return b"".join(chunks),r.url,r.headers.get("Content-Type","")
def safe_name(name):
    return re.sub(r"[^A-Za-z0-9_.-]","_",pathlib.PurePosixPath(name).name)
def record(source,name,data,url,ct,md5=None):
    if md5 and hashlib.md5(data).hexdigest()!=md5: raise ValueError("MD5 mismatch")
    if not data or b"<html" in data[:1024].lower() or b"<!doctype html" in data[:1024].lower(): raise ValueError("empty or HTML")
    path=RAW/(source+"__"+safe_name(name))
    if path.exists(): raise ValueError("duplicate file")
    path.write_bytes(data)
    x={"source":source,"file":name,"url":url,"content_type":ct,"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"md5":hashlib.md5(data).hexdigest(),"expected_md5":md5}
    if name.lower().endswith(".csv"):
        txt=data.decode("utf-8-sig",errors="strict"); rows=csv.reader(io.StringIO(txt)); hdr=next(rows); n=0; bad=0
        for row in rows:
            n+=1; bad+=len(row)!=len(hdr)
        x.update({"header":hdr,"data_rows":n,"ragged_rows":bad})
    receipt["records"].append(x); save()
def err(source,e):
    receipt["errors"].append({"source":source,"error":str(e)[:500]}); save()
# Explicit open Zenodo v2 file pins (repository record 4265167).
ZEN={"Bats.csv":"8c5b8fa181096759996b77f2ae17bed8","Bats_Unconsolidated.csv":"0243272c2ca4a4029c8c7c37ec1a4c2c","Headers.txt":"3df46e61fa3ef867b1d729fd4e69f55c","Headers_Unconsolidated.txt":"fd043d09dd669edc49a422129a325ac3","Hourly_Models.R":"d76f967e701c3bda3359baf0e517c193"}
# Dryad API access only through documented public endpoint.
base="https://datadryad.org"
try:
    identifier=quote("doi:10.5061/dryad.cjsxksn6m",safe="")
    b,u,ct=get(base+"/api/v2/datasets/"+identifier,2*1024*1024)
    ds=json.loads(b); receipt["dryad"]["dataset"]=ds; save()
    links=ds.get("_links",{}); v=links.get("stash:version",{}).get("href")
    if not v: raise ValueError("No current version link")
    vb,vu,_=get(urljoin(base,v),2*1024*1024); ver=json.loads(vb)
    receipt["dryad"]["version"]=ver; save()
    href=ver.get("_links",{}).get("stash:files",{}).get("href")
    if not href: raise ValueError("No version file list link")
    nexturl=urljoin(base,href); files=[]; pages=0
    while nexturl:
        pages+=1
        if pages>8: raise ValueError("page cap")
        fb,fu,_=get(nexturl,3*1024*1024); f=json.loads(fb)
        files+=f.get("_embedded",{}).get("stash:files",[])
        nxt=f.get("_links",{}).get("next",{}).get("href"); nexturl=urljoin(base,nxt) if nxt else None
    receipt["dryad"]["files"]=files; save()
    if not files: raise ValueError("empty Dryad file list")
    for f in files:
        name=f.get("path") or f.get("filename") or f.get("name")
        if not name: err("dryad_file",ValueError("missing filename")); continue
        if f.get("size",0)>MAX: err("dryad:"+name,ValueError("size cap")); continue
        href=f.get("_links",{}).get("stash:download",{}).get("href")
        if not href: err("dryad:"+name,ValueError("no public download link")); continue
        try:
            b,u,ct=get(urljoin(base,href)); record("erasmy",name,b,u,ct)
        except Exception as e: err("dryad:"+name,e)
except Exception as e: err("dryad_metadata",e)
for name,md5 in ZEN.items():
    try:
        b,u,ct=get("https://zenodo.org/records/4265167/files/"+quote(name)+"?download=1")
        record("gomes",name,b,u,ct,md5)
    except Exception as e: err("zenodo:"+name,e)
receipt["status"]="SOURCE_BYTES_RETRIEVED_SCHEMA_REVIEW_REQUIRED" if receipt["records"] else "SOURCE_ACCESS_STOP"
save()
print(json.dumps({"status":receipt["status"],"records":[{k:v for k,v in x.items() if k!="url"} for x in receipt["records"]],"errors":receipt["errors"]},indent=2))
