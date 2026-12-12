"""G19 public data intake; do not infer or bypass missing records."""
import requests,hashlib,json,csv,io
from pathlib import Path
from urllib.parse import urljoin,urlparse
from bs4 import BeautifulSoup
out=Path("output");out.mkdir(exist_ok=True)
base="https://datadryad.org"
doi="10.5061/dryad.4mw6m90fr"
receipt={"doi":doi,"attempts":[],"files":[]}
def get(url,limit=3000000):
    try:
        with requests.get(url,timeout=20,stream=True) as r:
            info={"url":url,"status":r.status_code,"final_url":r.url,"type":r.headers.get("Content-Type")}
            receipt["attempts"].append(info)
            if r.status_code!=200:return None
            buf=bytearray()
            for chunk in r.iter_content(65536):
                buf.extend(chunk)
                if len(buf)>limit:
                    info["stop"]="byte cap";return None
            info["bytes"]=len(buf);return bytes(buf)
    except requests.RequestException as e:
        receipt["attempts"].append({"url":url,"error":str(e)[:350]});return None
def jget(url):
    b=get(url)
    if b is None:return None
    try:return json.loads(b)
    except Exception:return None
dataset=jget(base+"/api/v2/datasets/doi%3A10.5061%2Fdryad.4mw6m90fr")
if dataset:
    receipt["dataset"]={k:dataset.get(k) for k in ["identifier","title","versionNumber","_links","license"]}
    versions=dataset.get("_links",{}).get("stash:version",{}).get("href")
    ver=jget(urljoin(base,versions)) if versions else None
    if ver:
        receipt["version"]={k:ver.get(k) for k in ["versionNumber","versionStatus","_links","id"]}
        fl=ver.get("_links",{}).get("stash:files",{}).get("href")
        files=jget(urljoin(base,fl)) if fl else None
        if files:
            entries=files.get("_embedded",{}).get("stash:files",[])
            for e in entries:
                name=e.get("path") or e.get("filename") or ""
                if not (name.lower().endswith(".csv") or name.lower()=="readme.md"):continue
                meta={k:e.get(k) for k in ["path","size","digest","digestType","_links","id"]}
                receipt["files"].append(meta)
                dl=e.get("_links",{}).get("stash:download",{}).get("href")
                if dl and (e.get("size") or 0)<500000:
                    b=get(urljoin(base,dl),500000)
                    if b is not None:
                        md=hashlib.md5(b).hexdigest();sh=hashlib.sha256(b).hexdigest()
                        meta.update(received_bytes=len(b),md5=md,sha256=sh)
                        expected=e.get("digest")
                        if expected and expected.lower() not in (md,sh):
                            meta["stop"]="digest mismatch";continue
                        try:
                            t=b.decode("utf-8-sig")
                            if t.lstrip().lower().startswith(("<html","<!doctype")):raise ValueError("HTML not data")
                            if name.lower().endswith(".csv"):
                                rows=list(csv.reader(io.StringIO(t)))
                                if len(rows)<2 or len(rows[0])<2:raise ValueError("not tabular data")
                                meta.update(rows=len(rows),header=rows[0],first_rows=rows[:4])
                            (out/Path(name).name).write_bytes(b)
                        except Exception as x:meta["parse_error"]=str(x)
# Public landing page may advertise individual file links; only follow actual links.
page=get(base+"/dataset/doi:10.5061/dryad.4mw6m90fr")
if page:
    soup=BeautifulSoup(page,"html.parser")
    links=[]
    for a in soup.find_all("a",href=True):
        href=urljoin(base,a["href"]);t=a.get_text(" ",strip=True)
        if ("table" in t.lower() and ".csv" in t.lower()) or t.lower()=="readme.md":
            if urlparse(href).hostname=="datadryad.org":links.append((t,href))
    receipt["public_file_links"]=links
    for name,url in links[:4]:
        if not any(f.get("received_bytes") for f in receipt["files"] if f.get("path")==name):
            b=get(url,500000)
            if b is None:continue
            try:
                t=b.decode("utf-8-sig")
                if t.lstrip().lower().startswith(("<html","<!doctype")):raise ValueError("HTML not data")
                if ".csv" in name.lower():
                    rows=list(csv.reader(io.StringIO(t)))
                    if len(rows)<2 or len(rows[0])<2:raise ValueError("not tabular")
                else:rows=[]
                receipt["files"].append({"path":name,"url":url,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"rows":len(rows),"header":rows[0] if rows else None,"first_rows":rows[:4]})
                (out/Path(name).name).write_bytes(b)
            except Exception as x:receipt["attempts"][-1]["parse_error"]=str(x)
(out/"receipt.json").write_text(json.dumps(receipt,indent=2,default=str)+"\n")
print("G19_INTAKE="+json.dumps(receipt,default=str,separators=(",",":")))
