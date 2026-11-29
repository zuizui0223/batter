"""V33d: source admission only, no outcome-dependent relabeling."""
import hashlib,io,json,re
from pathlib import Path
import pandas as pd
import requests
from urllib.parse import urljoin,quote,urlparse
OUT=Path("v33d_guild_source_inventory.json")
S=requests.Session()
S.headers["User-Agent"]="batter research source audit"
MAX=10*1024**2
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V33D_INVENTORY="+json.dumps(o,allow_nan=False),flush=True)
def get(url):
    assert url.startswith("https://")
    r=S.get(url,timeout=(15,60));r.raise_for_status();return r.json()
def download(url,size=None):
    assert url.startswith("https://")
    if size is not None and int(size)>MAX:raise ValueError("source size cap")
    with S.get(url,stream=True,timeout=(15,60)) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>MAX:raise ValueError("source size cap")
    if size is not None:assert len(b)==int(size)
    return bytes(b)
def inspect(name,raw):
    info={"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw),"name":name}
    if name.lower().endswith((".xlsx",".csv",".tsv")):
        if name.lower().endswith(".xlsx"):
            x=pd.ExcelFile(io.BytesIO(raw));sheets={n:pd.read_excel(x,sheet_name=n,header=None,nrows=8,dtype=str) for n in x.sheet_names}
        else:sheets={"table":pd.read_csv(io.BytesIO(raw),header=None,nrows=8,sep="\t" if name.lower().endswith(".tsv") else ",",dtype=str)}
        info["schema_preview"]={k:d.fillna("").astype(str).iloc[:8,:40].values.tolist() for k,d in sheets.items()}
    return info
def dryad(o):
    host="https://datadryad.org";doi="doi:10.5061/dryad.84q03k0"
    d=get(host+"/api/v2/datasets/"+quote(doi,safe=""))
    o["dataset"]={"identifier":d.get("identifier"),"title":d.get("title"),"links":d.get("_links")}
    href=d["_links"]["stash:version"]["href"]
    ver=get(urljoin(host,href))
    files=get(urljoin(host,ver["_links"]["stash:files"]["href"]))
    o["files"]=[]
    for f in files["_embedded"]["stash:files"]:
        item={"path":f.get("path"),"size":f.get("size"),"links":f.get("_links")}
        o["files"].append(item)
        if str(f.get("path","")).lower().endswith((".xlsx",".csv",".tsv")):
            raw=download(urljoin(host,f["_links"]["stash:download"]["href"]),f.get("size"))
            item["inspection"]=inspect(f["path"],raw)
def figshare(o):
    # Collection ID from published DOI 10.6084/m9.figshare.c.4188098.
    base="https://api.figshare.com/v2"
    c=get(base+"/collections/4188098")
    o["collection"]={"id":c.get("id"),"title":c.get("title"),"doi":c.get("doi")}
    o["articles"]=[]
    for a in get(base+"/collections/4188098/articles?page_size=100"):
        detail=get(base+"/articles/"+str(a["id"]))
        item={"id":detail["id"],"title":detail.get("title"),"doi":detail.get("doi"),"files":[]}
        o["articles"].append(item)
        for f in detail.get("files",[]):
            rec={k:f.get(k) for k in ("id","name","size","downloadUrl","computed_md5","supplied_md5")}
            item["files"].append(rec)
            if f["name"].lower().endswith((".xlsx",".csv",".tsv")) and int(f["size"])<=MAX:
                try:
                    raw=download(f["downloadUrl"],f["size"])
                    if f.get("computed_md5"):assert hashlib.md5(raw).hexdigest()==f["computed_md5"]
                    rec["inspection"]=inspect(f["name"],raw)
                except Exception as e:rec["error_type"]=type(e).__name__
def main():
    o={"status":"START","scope":"independent bat-specific guild source admission; no bat outcome scored","source_dois":["10.5061/dryad.84q03k0","10.6084/m9.figshare.c.4188098"],"sources":{}}
    save(o)
    for name,fn in [("dryad",dryad),("figshare",figshare)]:
        rec={};o["sources"][name]=rec
        try:fn(rec);rec["status"]="INSPECTED"
        except Exception as e:rec["status"]="STOP";rec["error_type"]=type(e).__name__
        save(o)
    o["status"]="SOURCE_AUDIT_COMPLETE";save(o)
if __name__=="__main__":main()
