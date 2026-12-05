"""ACP3 source-intake and observation-confound audit. No ecological fits."""
import json,hashlib,io,math,csv,zipfile
from pathlib import Path
from urllib.parse import quote,urljoin
from concurrent.futures import ThreadPoolExecutor
import requests
import pandas as pd
from openpyxl import load_workbook

OUT=Path("acp3_intake");OUT.mkdir(exist_ok=True)
ROOT="https://datadryad.org"
SOURCES={"aviator":"10.5061/dryad.mgqnk993n","noctula":"10.5061/dryad.63q3283"}
MAX=6*1024*1024

def get(url):
    r=requests.get(url,timeout=20,headers={"User-Agent":"batter research public data intake/1.0"},stream=True)
    receipt={"url":url,"final_url":r.url,"status":r.status_code,"content_type":r.headers.get("Content-Type")}
    if not r.ok:r.close();return None,receipt
    chunks=[];n=0
    for c in r.iter_content(65536):
        n+=len(c)
        if n>MAX:r.close();receipt["error"]="size_limit";return None,receipt
        chunks.append(c)
    b=b"".join(chunks);receipt.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    return b,receipt

def save_meta(name,raw):
    if raw is not None:(OUT/name).write_bytes(raw)

def jsonget(url,name,receipts):
    b,r=get(url);receipts.append(r);save_meta(name,b)
    if b is None:return None
    try:return json.loads(b)
    except Exception:return None

def inspect_file(name,b):
    suffix=Path(name).suffix.lower()
    if suffix==".csv":
        for enc in ["utf-8-sig","cp932","latin-1"]:
            try:
                x=pd.read_csv(io.BytesIO(b),encoding=enc)
                return {"rows":len(x),"columns":[str(c) for c in x.columns],"nonmissing":{str(c):int(x[c].notna().sum()) for c in x.columns}}
            except (UnicodeError,pd.errors.ParserError):pass
    if suffix==".xlsx":
        w=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        return {"sheets":[{"name":s.title,"rows":s.max_row,"columns":s.max_column,
            "header":[str(v)[:100] if v is not None else None for v in next(s.iter_rows(min_row=1,max_row=1,values_only=True))]} for s in w]}
    if suffix in [".txt",".md"]:
        return {"readme":b.decode("utf-8-sig",errors="replace")[:8000]}
    return {}

def dryad(site,doi):
    rr=[];files=[];errors=[]
    meta=jsonget(ROOT+"/api/v2/datasets/"+quote("doi:"+doi,safe=""),site+"_dataset.json",rr)
    if meta is None:
        # Discover an independently published mirror through the DOI metadata, not a denied endpoint.
        dc=jsonget("https://api.datacite.org/dois/"+doi,site+"_datacite.json",rr)
    else:
        dc=jsonget("https://api.datacite.org/dois/"+doi,site+"_datacite.json",rr)
        link=meta.get("_links",{}).get("stash:versions",{}).get("href")
        if link:
            v=jsonget(urljoin(ROOT,link),site+"_versions.json",rr)
            vers=(v or {}).get("_embedded",{}).get("stash:versions",[])
            if vers:
                latest=vers[0];link=latest.get("_links",{}).get("stash:files",{}).get("href")
                if not link and latest.get("versionNumber") is not None and latest.get("id") is not None:
                    link="/api/v2/versions/"+str(latest["id"])+"/files"
                if link:
                    fm=jsonget(urljoin(ROOT,link),site+"_files.json",rr)
                    for f in (fm or {}).get("_embedded",{}).get("stash:files",[]):
                        name=f.get("path") or f.get("name") or ""
                        if Path(name).suffix.lower() not in [".csv",".xlsx",".txt",".md"]:continue
                        if f.get("size",0)>MAX:continue
                        href=f.get("_links",{}).get("stash:download",{}).get("href")
                        if not href:continue
                        b,r=get(urljoin(ROOT,href));rr.append(r)
                        if b is not None:
                            (OUT/(site+"__"+Path(name).name)).write_bytes(b)
                            try:files.append({"name":name,"receipt":r,"schema":inspect_file(name,b)})
                            except Exception as e:errors.append(str(e))
                        if r["status"] in (401,403):break
    # Explicit Zenodo related DOI is permitted only if DataCite indicates same-version/identical relationship.
    attrs=(dc or {}).get("data",{}).get("attributes",{})
    related=[i for i in attrs.get("relatedIdentifiers",[]) if "10.5281/zenodo." in i.get("relatedIdentifier","") and i.get("relationType") in ("IsIdenticalTo","IsVersionOf","HasVersion","IsNewVersionOf","IsPreviousVersionOf")]
    if not files:
        for item in related[:1]:
            rid=item["relatedIdentifier"].rsplit(".",1)[-1]
            z=jsonget("https://zenodo.org/api/records/"+rid,site+"_zenodo.json",rr)
            for f in (z or {}).get("files",[]):
                name=f["key"]
                if Path(name).suffix.lower() not in [".csv",".xlsx",".txt",".md"] or f.get("size",0)>MAX:continue
                b,r=get(f["links"]["self"]);rr.append(r)
                if b is not None:
                    (OUT/(site+"__"+Path(name).name)).write_bytes(b)
                    try:files.append({"name":name,"receipt":r,"schema":inspect_file(name,b)})
                    except Exception as e:errors.append(str(e))
                if r["status"] in (401,403):break
    return {"site":site,"doi":doi,"related":related,"requests":rr,"files":files,"errors":errors}

def safe_dryad(item):
    try:return dryad(*item)
    except Exception as e:return {"site":item[0],"doi":item[1],"error":repr(e)}

def movebank():
    # Metadata-only public endpoint. Do not download if terms/authentication are required.
    try:
        url="https://www.movebank.org/movebank/service/direct-read?entity_type=study&id=297041945"
        b,r=get(url);save_meta("roeleke_public_metadata.txt",b)
        result={"receipt":r,"state":"metadata_only_not_verified_downloadable"}
        if b is not None:
            try:
                x=pd.read_csv(io.BytesIO(b));result["columns"]=list(x.columns)
                for c in ["id","name","i_can_see_data","i_have_download_access","license_type","there_are_data_which_i_cannot_see"]:
                    if c in x:result[c]=x[c].astype(str).tolist()
            except Exception as e:result["parse_error"]=repr(e)
        return result
    except Exception as e:return {"error":repr(e)}

def main():
    with ThreadPoolExecutor(max_workers=3) as pool:
        fut=pool.submit(movebank)
        result=list(pool.map(safe_dryad,SOURCES.items()))
        mv=fut.result()
    scale=287.05*285/(9.80665*970)
    report={"status":"INTAKE_ONLY","sources":result,"roeleke":mv,
            "pressure_reference_scenario":{"temperature_K":285,"pressure_hPa":970,"m_per_hPa":scale,"mismatch_hPa":[1,3,5],"absolute_height_error_m_linear":[i*scale for i in [1,3,5]],"not_empirical_error":True},
            "comparative_mechanism_admitted":False}
    (OUT/"summary.json").write_text(json.dumps(report,ensure_ascii=False,indent=2))
    print(json.dumps(report,ensure_ascii=False),flush=True)
if __name__=="__main__":main()
