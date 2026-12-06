"""B60I exact Sivault et al. original data source gate, no scoring."""
import hashlib,io,json,re,sys,zipfile
from pathlib import Path
from urllib.parse import quote,urljoin,urlparse
import requests,pandas as pd
from bs4 import BeautifulSoup
OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
D="10.5061/dryad.ns1rn8pww";NAMES={"Environmental_data.csv","Mt.W_data.csv","README.md.txt","Regional_data.csv"}
s=requests.Session();s.headers["User-Agent"]="EcologicalSourceAudit/1.0"
out={"stage":"B60I","effect_scoring":False,"dataset":D,"status":"SOURCE_STOP","requests":[],"files":[],"catalogue":[]}
def get(u,cap=5_000_000):
    try:
        with s.get(u,timeout=(15,25),stream=True) as r:
            t={"url":u.split("?")[0],"http":r.status_code,"content_type":r.headers.get("Content-Type")};out["requests"].append(t)
            if not r.ok:return None
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>cap:t["stop"]="size cap";return None
            t["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:out["requests"].append({"url":u.split("?")[0],"error":type(e).__name__});return None
def save(raw,name,meta):
    if name not in NAMES:return
    if raw.lstrip().lower().startswith((b"<!doctype",b"<html",b"<?xml")):
        out["requests"].append({"file":name,"stop":"HTML/XML not original tabular bytes"});return
    if meta.get("size") is not None and int(meta["size"])!=len(raw):
        out["requests"].append({"file":name,"stop":"size mismatch"});return
    md=meta.get("digest") or meta.get("checksum")
    if isinstance(md,str):
        m=md.split(":")[-1].lower()
        if re.fullmatch("[0-9a-f]{32}",m) and hashlib.md5(raw).hexdigest()!=m: return
        if re.fullmatch("[0-9a-f]{64}",m) and hashlib.sha256(raw).hexdigest()!=m: return
    f={"name":name,"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"advertised_size":meta.get("size")}
    if name.endswith(".csv"):
        try:
            t=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False);f.update(rows=len(t),columns=list(t.columns),preview=t.head(4).to_dict("records"))
        except Exception:return
    else:f["preview"]=raw.decode("utf-8",errors="replace")[:4000]
    (OUT/name).write_bytes(raw);out["files"].append(f)
api="https://datadryad.org/api/v2/datasets/"+quote("doi:"+D,safe="")
b=get(api)
if b:
    j=json.loads(b);(OUT/"dataset_metadata.json").write_bytes(b)
    out["title"]=j.get("title");v=j.get("_links",{}).get("stash:version",{}).get("href")
    if v:
        vb=get(urljoin(api,v))
        if vb:
            vv=json.loads(vb);(OUT/"version_metadata.json").write_bytes(vb)
            u=vv.get("_links",{}).get("stash:files",{}).get("href")
            if u:
                fb=get(urljoin(api,u))
                if fb:
                    (OUT/"file_catalogue.json").write_bytes(fb);files=json.loads(fb).get("_embedded",{}).get("stash:files",[])
                    out["catalogue"]=[{"path":f.get("path"),"size":f.get("size"),"download":f.get("_links",{}).get("stash:download",{}).get("href")} for f in files]
                    for f in files:
                        n=f.get("path");link=f.get("_links",{}).get("stash:download",{}).get("href")
                        if n in NAMES and link:
                            raw=get(urljoin(api,link))
                            if raw:save(raw,n,f)
# Official landing-page links only. No attempts to circumvent an authenticated download requirement.
p=get("https://datadryad.org/dataset/doi:"+D)
if p:
    (OUT/"landing.html").write_bytes(p);soup=BeautifulSoup(p,"html.parser")
    for a in soup.find_all("a",href=True):
        n=a.get_text(" ",strip=True)
        if n in NAMES and not any(f["name"]==n for f in out["files"]):
            u=urljoin("https://datadryad.org",a["href"])
            if urlparse(u).hostname!="datadryad.org":continue
            raw=get(u)
            if raw:save(raw,n,next((f for f in out["catalogue"] if f["path"]==n),{}))
out["status"]="ORIGINAL_TABLES_READY_SCHEMA_REVIEW_REQUIRED" if {f["name"] for f in out["files"]}==NAMES else ("PARTIAL_SOURCE" if out["files"] else "SOURCE_STOP")
out["limits"]="Independent bat survey along same named elevation gradient, not measured flight heights; confirm field years, species, sampling method and effort. Authors previously used fruiting plant richness, so do not rebrand earlier result."
(OUT/"result.json").write_text(json.dumps(out,ensure_ascii=False,indent=2));print("B60I_RESULT",json.dumps(out,ensure_ascii=False),flush=True)
