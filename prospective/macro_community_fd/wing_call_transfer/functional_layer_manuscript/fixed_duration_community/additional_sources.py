#!/usr/bin/env python3
"""Acquire and inspect independent nationwide/multisite public sources without exporting rows."""
import argparse,hashlib,io,json,re,tempfile,zipfile
from pathlib import Path
from urllib.parse import quote,urljoin
import requests
import pandas as pd
import numpy as np
import pyreadr
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
ROOT="https://datadryad.org"
DOI={"polesia":"10.5061/dryad.kd51c5bj3","hedgerows":"10.5061/dryad.9s4mw6mvz"}
FILE={"polesia":"species_occurence_activity.zip","hedgerows":"Dataset_hegderow_bat_activity_2025.csv"}
MAX=100*1024**2
def sha(b):return hashlib.sha256(b).hexdigest()
def need(x,m):
    if not x:raise ValueError(m)
def get_session():
    s=requests.Session();s.headers["User-Agent"]="batter academic public survey audit/1.0"
    s.mount("https://",HTTPAdapter(max_retries=Retry(total=1,backoff_factor=1,status_forcelist=[429,500,502,503,504],allowed_methods=["GET"])))
    return s
def write(r,path):
    path.write_text(json.dumps(r,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
def get_json(s,u):
    r=s.get(u,timeout=(15,45));r.raise_for_status();return r.json()
def retrieve(s,url,limit=MAX):
    with s.get(url,stream=True,timeout=(15,60)) as r:
        r.raise_for_status();buf=bytearray()
        if r.headers.get("Content-Length"):need(int(r.headers["Content-Length"])<=limit,"download size")
        for x in r.iter_content(1024*1024):
            buf.extend(x);need(len(buf)<=limit,"download size")
    return bytes(buf)
def census(d):
    r={"rows":len(d),"columns":[{"name":str(c),"dtype":str(d.iloc[:,i].dtype),"nonmissing":int(d.iloc[:,i].notna().sum())} for i,c in enumerate(d.columns)],"candidate_fields":{}}
    for i,c in enumerate(d.columns):
        c=str(c);n=re.sub("[^a-z0-9]","",c.lower());s=d.iloc[:,i]
        if re.search(r"(site|survey|square|plot|location|species|taxon|year|date|night|duration|effort|method|protocol|sampling|session|recordingtime|monitor|activity|presence|absence|detection|hedge|region|country|longitude|latitude|grid|east|north|coordinate)",n):
            o={"nonmissing":int(s.notna().sum()),"distinct_nonmissing":int(s.nunique(dropna=True))}
            # Only disclose range of dates and numeric effort/year fields, never coordinates or location identifiers.
            if "year"==n or n in ("surveyyear","samplingyear","recordingyear"):
                v=pd.to_numeric(s,errors="coerce");o["numeric_year_counts"]={str(int(k)):int(x) for k,x in v[v.between(1900,2100)&v.mod(1).eq(0)].value_counts().sort_index().items()}
            elif ("date" in n or pd.api.types.is_datetime64_any_dtype(s.dtype)) and s.notna().any():
                t=pd.to_datetime(s.astype(str),errors="coerce")
                o["date_parse_rows"]=int(t.notna().sum())
                if t.notna().any():o["parsed_date_min"]=str(t.min().date());o["parsed_date_max"]=str(t.max().date())
            if re.search(r"^(?:nights|nnight|nnights|numnights|effort|samplingeffort|duration|recordingduration|recordinghours|nightsrecorded|surveyhours|recordingnights)$",n):
                t=pd.to_numeric(s,errors="coerce");t=t[np.isfinite(t)]
                if len(t):o["numeric_quantiles"]=t.quantile([0,.25,.5,.75,1]).tolist()
            r["candidate_fields"][c]=o
    return r
def tables(raw,name):
    result=[]
    def table(b,n):
        if n.lower().endswith((".csv",".tsv",".txt")):
            d=pd.read_csv(io.BytesIO(b),sep="\t" if n.lower().endswith(".tsv") else ",",low_memory=False)
            result.append({"member":n,"sha256":sha(b),**census(d)})
        elif n.lower().endswith((".rds",".rda",".rdata")):
            with tempfile.TemporaryDirectory() as tmp:
                p=Path(tmp)/Path(n).name;p.write_bytes(b)
                try:
                    obj=pyreadr.read_r(str(p))
                    for k,d in obj.items():result.append({"member":n,"object":k,"sha256":sha(b),**census(d)})
                    if not obj:result.append({"member":n,"status":"UNSUPPORTED_R_OBJECT","sha256":sha(b)})
                except Exception as e:result.append({"member":n,"status":"R_READ_STOP","error_type":type(e).__name__,"sha256":sha(b)})
        else:result.append({"member":n,"status":"NOT_TABULAR","sha256":sha(b)})
    if zipfile.is_zipfile(io.BytesIO(raw)):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            need(sum(x.file_size for x in z.infolist())<=300*1024**2 and z.testzip() is None,"zip budget/CRC")
            for n in z.namelist():
                if n.endswith("/"):continue
                if Path(n).suffix.lower() in (".csv",".tsv",".rds",".rda",".rdata"):table(z.read(n),n)
                else:result.append({"member":n,"status":"NOT_TABULAR","bytes":z.getinfo(n).file_size})
    else:table(raw,name)
    return result
def england(s,r):
    # Official CKAN metadata determines the exact download, not guessed URLs.
    u="https://ckan.publishing.service.gov.uk/api/3/action/package_show?id=5aab3da3-6074-48cc-9828-fa51d9972ee7"
    j=get_json(s,u);need(j.get("success"),"CKAN package")
    x=j["result"];r["registry"]={"id":x.get("id"),"title":x.get("title"),"license_id":x.get("license_id"),"metadata_modified":x.get("metadata_modified"),"resources":[{"name":z.get("name"),"format":z.get("format")} for z in x.get("resources",[])]}
    q=[z for z in x["resources"] if "national woodland bat survey data 2021-24" in str(z.get("name","")).lower() and str(z.get("format","")).lower()=="csv"]
    need(len(q)==1,"exact CSV resource");r["resource_id"]=q[0].get("id");return q[0]["url"],"National Woodland Bat Survey Data 2021-24.csv"
def dryad(s,key,r):
    doi=DOI[key];d=get_json(s,ROOT+"/api/v2/datasets/"+quote("doi:"+doi,safe=""))
    r["registry"]={"doi":doi,"title":d.get("title"),"version":d.get("versionNumber"),"publicationDate":d.get("publicationDate"),"lastModificationDate":d.get("lastModificationDate"),"license":d.get("license")}
    h=d.get("_links",{}).get("stash:version",{}).get("href");need(h,"version link")
    v=get_json(s,urljoin(ROOT,h));r["version"]={k:v.get(k) for k in ["versionNumber","identifier","publicationDate","lastModificationDate","id"]}
    f=v.get("_links",{}).get("stash:files",{}).get("href");need(f,"files link")
    listing=get_json(s,urljoin(ROOT,f));files=listing.get("_embedded",{}).get("stash:files",[])
    r["file_inventory"]=[{"path":z.get("path"),"size":z.get("size"),"digest":z.get("digest")} for z in files]
    q=[z for z in files if Path(str(z.get("path",""))).name==FILE[key]]
    need(len(q)==1,"exact file member");z=q[0];link=z.get("_links",{}).get("stash:download",{}).get("href")
    need(link,"download link");r["declared_bytes"]=z.get("size")
    return urljoin(ROOT,link),FILE[key]
def main():
    p=argparse.ArgumentParser();p.add_argument("--source",choices=["england","polesia","hedgerows"],required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(exist_ok=True,parents=True);r={"source":a.source,"status":"START"};s=get_session()
    try:
        u,name=england(s,r) if a.source=="england" else dryad(s,a.source,r)
        r["status"]="METADATA_COMPLETE";r["file_name"]=name;write(r,a.out/"source.json")
        b=retrieve(s,u);r.update(status="BYTES_ACQUIRED",bytes=len(b),sha256=sha(b));write(r,a.out/"source.json")
        r["tables"]=tables(b,name);r["status"]="AUDITED_SCHEMA"
    except Exception as e:
        r["failed_at"]=r["status"];r["status"]="SOURCE_OR_SCHEMA_STOP";r["error_type"]=type(e).__name__
        if isinstance(e,ValueError):r["reason"]=str(e)[:150]
        if isinstance(e,requests.HTTPError):r["http_status"]=e.response.status_code
    write(r,a.out/"source.json");print("ADDITIONAL_SOURCE_RESULT "+json.dumps(r,allow_nan=False,default=str,separators=(",",":")),flush=True)
if __name__=="__main__":main()
