"""G32 public source intake. No attack or altitude outcomes scored."""
from pathlib import Path
import requests,hashlib,io,zipfile,json
import pandas as pd,numpy as np,openpyxl
from urllib.parse import quote,urljoin
out=Path("output");out.mkdir(exist_ok=True)
rec={"attempts":[],"files":[],"catalogs":{}}
def get(url,cap=5_000_000):
    try:
        with requests.get(url,timeout=(10,25),stream=True) as r:
            a={"url":url,"status":r.status_code,"type":r.headers.get("Content-Type")};rec["attempts"].append(a)
            if r.status_code!=200:return None
            b=bytearray()
            for chunk in r.iter_content(65536):
                b.extend(chunk)
                if len(b)>cap:a["stop"]="size limit";return None
            a["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:rec["attempts"].append({"url":url,"error":str(e)[:250]});return None
def js(url):
    b=get(url)
    if b:
        try:return json.loads(b)
        except Exception:rec["attempts"][-1]["stop"]="not JSON"
def fields(x):
    return {"rows":len(x),"columns":[str(c) for c in x.columns],
       "nonmissing":[int(x[c].notna().sum()) for c in x.columns],
       "types":[str(x[c].dtype) for c in x.columns]}
def save(src,n,b,expected=None,size=None):
    f={"source":src,"name":n,"bytes":len(b),"md5":hashlib.md5(b).hexdigest(),"sha256":hashlib.sha256(b).hexdigest(),"expected":expected,"size":size}
    rec["files"].append(f)
    if size and len(b)!=int(size):f["stop"]="size mismatch";return
    if expected and expected.split(":")[-1].lower() not in [f["md5"],f["sha256"]]:f["stop"]="digest mismatch";return
    if b.lstrip().lower().startswith((b"<html",b"<!doctype")):f["stop"]="HTML";return
    p=out/src/Path(n).name;p.parent.mkdir(exist_ok=True);p.write_bytes(b)
    try:
        if n.lower().endswith(".xlsx"):
            w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
            f["sheets"]=[{"name":s.title,"rows":s.max_row,"columns":s.max_column,"header":[str(x)[:100] if x is not None else None for x in next(s.values)]} for s in w]
        elif n.lower().endswith(".csv"):
            f.update(fields(pd.read_csv(io.BytesIO(b),sep=None,engine="python",encoding_errors="replace")))
        elif n.lower().endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                assert z.testzip() is None
                f["members"]=[{"name":v.filename,"bytes":v.file_size} for v in z.infolist()]
        elif n.lower().endswith((".md",".txt",".r",".m",".py")):
            f["preview"]=b.decode("utf8",errors="replace")[:5000]
    except Exception as e:f["parse_error"]=str(e)[:350]
base="https://datadryad.org"
doi="10.5061/dryad.mgqnk993n"
j=js(base+"/api/v2/datasets/"+quote("doi:"+doi,safe=""))
if isinstance(j,dict):
    rec["catalogs"]["dryad"]={k:j.get(k) for k in ["identifier","title","versionNumber","_links","storageSize"]}
    links=j.get("_links",{})
    href=links.get("stash:version",{}).get("href")
    if href:
        v=js(urljoin(base,href))
        if isinstance(v,dict):
            rec["catalogs"]["dryad_version"]={k:v.get(k) for k in ["versionNumber","_links","storageSize"]}
            fl=v.get("_links",{}).get("stash:files",{}).get("href")
            if fl:
                ff=js(urljoin(base,fl))
                if isinstance(ff,dict):
                    fs=ff.get("_embedded",{}).get("stash:files",[])
                    rec["catalogs"]["dryad_files"]=fs
                    for f in fs:
                        n=f.get("path","");u=f.get("_links",{}).get("stash:download",{}).get("href")
                        if u and n.lower().endswith((".csv",".xlsx",".kml",".md",".txt")) and int(f.get("size",0))<4_000_000:
                            b=get(urljoin(base,u))
                            if b:save("niga",n,b,f.get("digest"),f.get("size"))
# Public archive catalogue search, only download if exact DOI or matching title.
if not any(f["source"]=="niga" and not f.get("stop") for f in rec["files"]):
    zz=js("https://zenodo.org/api/records?q="+quote('doi:"'+doi+'"')+"&size=10")
    if isinstance(zz,dict):
        hits=zz.get("hits",{}).get("hits",[])
        rec["catalogs"]["zenodo"]=[{"id":x.get("id"),"title":x.get("metadata",{}).get("title"),"doi":x.get("doi")} for x in hits]
        for x in hits:
            if x.get("doi")!=doi:continue
            for f in x.get("files",[]):
                if f.get("size",0)>4_000_000:continue
                u=f.get("links",{}).get("self")
                if u:
                    b=get(u)
                    if b:save("niga",f["key"],b,f.get("checksum"),f.get("size"))
# Ordinary public Mendeley endpoint. Inspect folder manifest, no auth or hidden data.
mb="https://data.mendeley.com/public-api/datasets/9gnxdgxm95"
root=js(mb+"/files?folder_id=root&version=4")
if isinstance(root,dict):root=root.get("files",root.get("data",[]))
if isinstance(root,list):
    rec["catalogs"]["mendeley_root"]=[{k:v for k,v in f.items() if k in ("id","filename","name","type","size","content_details","folder_id","download_url")} for f in root if isinstance(f,dict)]
    # list TagData folder if exposed
    for f in root:
        if not isinstance(f,dict) or "tagdata" not in str(f.get("filename",f.get("name",""))).lower():continue
        folder=f.get("id")
        if folder:
            sub=js(mb+"/files?folder_id="+quote(str(folder))+"&version=4")
            rec["catalogs"]["mendeley_TagData"]=sub
            if isinstance(sub,dict):sub=sub.get("files",sub.get("data",[]))
            if isinstance(sub,list):
                for x in sub:
                    n=x.get("filename",x.get("name",""));c=x.get("content_details",{}) or {}
                    u=c.get("download_url",x.get("download_url"))
                    size=x.get("size",c.get("size"))
                    if u and n.lower().endswith((".csv",".xlsx",".mat",".txt",".md",".r",".m",".zip")) and isinstance(size,(int,float)) and 0<size<=4_000_000:
                        b=get(u)
                        if b:save("lasiopterus",n,b,None,size)
# Supplement catalog (public metadata); no figure PDF interpretation.
fig=js("https://api.figshare.com/v2/collections/6700022/articles")
if isinstance(fig,list):
    rec["catalogs"]["figshare_collection"]=[{"id":x.get("id"),"title":x.get("title"),"doi":x.get("doi")} for x in fig]
(out/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
print("G32_INTAKE="+json.dumps(rec,default=str,separators=(",",":")),flush=True)
