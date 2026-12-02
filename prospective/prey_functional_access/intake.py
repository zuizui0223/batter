"""Bounded public source intake; schema only, not an ecological fit."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote, urljoin, urlparse
import hashlib, io, json, re, zipfile
import pandas as pd
import requests

OUT=Path("prey-source-intake")
CAP=12*1024*1024
session_headers={"User-Agent":"batter-research-data-intake/1.0"}
def get(url, cap=CAP):
    with requests.get(url,headers=session_headers,stream=True,timeout=(10,20)) as r:
        r.raise_for_status()
        if int(r.headers.get("Content-Length","0"))>cap: raise ValueError("content length exceeds cap")
        b=bytearray()
        for chunk in r.iter_content(65536):
            b.extend(chunk)
            if len(b)>cap: raise ValueError("stream exceeds cap")
        return bytes(b),r.url,r.headers.get("Content-Type","")
def metadata(url):
    return json.loads(get(url,2*1024*1024)[0])
def checksum(b):
    return {"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest()}
def schema(b,name):
    low=name.lower()
    if low.endswith((".xlsx",".xls")):
        if not zipfile.is_zipfile(io.BytesIO(b)): raise ValueError("not a valid xlsx ZIP")
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if sum(x.file_size for x in z.infolist())>24*1024*1024: raise ValueError("xlsx expansion exceeds cap")
        book=pd.ExcelFile(io.BytesIO(b))
        return [{"sheet":s,"rows":len(d),"columns":list(map(str,d.columns))[:150],"ncolumns":len(d.columns)}
                for s in book.sheet_names for d in [book.parse(s)]]
    if low.endswith((".csv",".tab",".tsv")):
        d=pd.read_csv(io.BytesIO(b),sep=None,engine="python",encoding="utf-8-sig")
        return {"rows":len(d),"columns":list(map(str,d.columns))[:150],"ncolumns":len(d.columns)}
    if low.endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            info=z.infolist()
            if sum(x.file_size for x in info)>24*1024*1024: raise ValueError("archive expansion exceeds cap")
            return {"members":[{"name":x.filename,"size":x.file_size,
                "schema":schema(z.read(x),x.filename) if x.filename.lower().endswith((".csv",".tab",".tsv",".xlsx")) else None} for x in info]}
    return {"format":"metadata_or_other"}
def checked(url,name,expected=None):
    b,final,ctype=get(url)
    c=checksum(b)
    if expected:
        typ,hexvalue=expected.split(":",1)
        if typ not in c or c[typ]!=hexvalue: raise ValueError("publisher checksum mismatch")
    return {"name":name,"url":final,"content_type":ctype,**c,"publisher_checksum":expected,
            "schema":schema(b,name)}
def zenodo(id,filename=None,expected=None):
    if filename and expected:
        # Publisher file name and MD5 are independently documented.
        return checked("https://zenodo.org/records/"+id+"/files/"+quote(filename)+"?download=1",filename,expected)
    j=metadata("https://zenodo.org/api/records/"+id)
    return {"doi":j.get("doi"),"license":j.get("metadata",{}).get("license"),
            "files":[{"name":f.get("key"),"size":f.get("size"),"checksum":f.get("checksum")} for f in j.get("files",[])]}
def dryad(doi,select):
    base="https://datadryad.org"
    j=metadata(base+"/api/v2/datasets/"+quote("doi:"+doi,safe=""))
    link=j["_links"]["stash:version"]["href"]
    v=metadata(urljoin(base,link))
    fs=metadata(urljoin(base,v["_links"]["stash:files"]["href"]))
    files=fs["_embedded"]["stash:files"]
    chosen=[f for f in files if select(f["path"])]
    if len(chosen)!=1: raise ValueError("expected exactly one selected file, got "+str([f["path"] for f in chosen]))
    f=chosen[0]
    expected=f.get("digest")
    typ=f.get("digestType","").lower().replace("-","")
    if expected and typ in ("md5","sha256"): expected=typ+":"+expected
    else: expected=None
    r=checked(urljoin(base,f["_links"]["stash:download"]["href"]),f["path"],expected)
    return {"doi":doi,"version":v.get("versionNumber"),"license":j.get("license"),"files":r}
def ceh():
    base="https://data-package.ceh.ac.uk/data/8f9bb7c8-42b6-46f3-9718-84755810be7a"
    b,final,ctype=get(base)
    if zipfile.is_zipfile(io.BytesIO(b)):
        return {"url":final,**checksum(b),"schema":schema(b,"traits.zip")}
    # Only a public directory listing; use listed links, not guessed paths.
    html=b.decode("utf-8",errors="replace")
    links=[urljoin(final,h) for h in re.findall(r'href=["\']([^"\']+)["\']',html,re.I)]
    files=sorted({l for l in links if urlparse(l).netloc=="data-package.ceh.ac.uk" and
                  urlparse(l).path.lower().endswith((".csv",".zip")) and
                  "8f9bb7c8-42b6-46f3-9718-84755810be7a" in l})
    if not files: return {"status":"NO_LISTED_DATA_LINK","url":final,"content_type":ctype}
    return {"files":[checked(l,Path(urlparse(l).path).name) for l in files[:5]]}
def gro():
    base="https://data.goettingen-research-online.de"
    j=metadata(base+"/api/datasets/:persistentId/?persistentId="+quote("doi:10.25625/WF4GFC",safe=""))
    ver=j["data"]["latestVersion"]
    found=[x["dataFile"] for x in ver["files"] if x["dataFile"]["filename"]=="Species_Traits.tab"]
    if len(found)!=1: raise ValueError("expected exact trait table")
    f=found[0]
    e=f.get("checksum",{})
    expected=e.get("type","").lower().replace("-","")+":"+e.get("value","")
    return {"license":ver.get("license"),"data":checked(base+"/api/access/datafile/"+str(f["id"]),f["filename"],
            expected if expected.startswith(("md5:","sha256:")) else None)}
SOURCES={
 "france_diet":lambda:dryad("10.5061/dryad.kv02g",lambda n:n.endswith("Table_of_abundance_after_filtering.xlsx")),
 "plecotus_diet":lambda:zenodo("5076026","Metabarcoding_sequences_with_sampling_information_and_taxonomic_ID.csv","md5:c0c99c954b3e441a6942a9c067b5edd6"),
 "alberdi_metadata":lambda:zenodo("3610756"),
 "england_moth_traits":ceh,
 "geometrid_diel":lambda:dryad("10.5061/dryad.n5tb2rc3j",lambda n:n.lower().endswith(".csv")),
 "erebid_diel":gro,
}
def run(item):
    k,fn=item
    try:
        result=fn()
        return k,{"status":result.get("status","ACQUIRED_SCHEMA"),"receipt":result}
    except Exception as e:
        return k,{"status":"STOP_SOURCE","error":str(e)[:800]}
if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=6) as pool:
        result=dict(pool.map(run,SOURCES.items()))
    (OUT/"receipt.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,default=str))
    print(json.dumps(result,indent=2,ensure_ascii=False,default=str),flush=True)
