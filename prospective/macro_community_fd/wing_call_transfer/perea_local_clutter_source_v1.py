"""Public workbook source admission only; no ecological fits or raw rows exported."""
import hashlib, io, json, pathlib, re
import urllib.parse
import requests
from openpyxl import load_workbook

OUT = pathlib.Path("perea_local_clutter_source")
OUT.mkdir(exist_ok=True)
NAME = "sfMSOM_data_available.xlsx"
TITLE = "bat winter foraging habitat use in working forests"
DOI = "10.5061/dryad.m0cfxpp9f"
S = requests.Session()
S.headers.update({"User-Agent":"Public ecological data source audit (batter repository)"})
report = {"status":"SOURCE_STOP","doi":DOI,"protocol_commit":"c3be6e075568a6f55ce18c8f565e8e8c16a5d50a","attempts":[],"stage_C":"SOURCE_STOP","ecological_fit":False}
def save():
    (OUT/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
def get(url):
    u=urllib.parse.urlparse(url)
    if u.scheme!="https" or u.hostname not in {"zenodo.org","datadryad.org","api.datadryad.org","www.datadryad.org"}:
        raise ValueError("unapproved initial URL")
    r=S.get(url,timeout=40)
    r.raise_for_status()
    return r
def inspect(payload, source, expected=None):
    if not payload.startswith(b"PK") or len(payload)>2_000_000:
        raise ValueError("not a small XLSX archive")
    sha=hashlib.sha256(payload).hexdigest()
    md5=hashlib.md5(payload).hexdigest()
    if expected:
        method,sep,digest=expected.partition(":")
        if not sep: raise ValueError("unsupported checksum")
        if method=="md5": actual=md5
        elif method=="sha256": actual=sha
        else: raise ValueError("unsupported checksum")
        if actual.lower()!=digest.lower(): raise ValueError("metadata checksum mismatch")
    wb=load_workbook(io.BytesIO(payload),read_only=True,data_only=True)
    sheets=[]
    for w in wb.worksheets:
        rows=list(w.iter_rows(values_only=True))
        nonempty=[i for i,r in enumerate(rows) if any(v is not None for v in r)]
        if not nonempty: continue
        h=nonempty[0]; headers=[str(v).strip() if v is not None else "" for v in rows[h]]
        data=[r for r in rows[h+1:] if any(v is not None for v in r)]
        cols=[]
        for j,name in enumerate(headers):
            if not name: continue
            vals=[r[j] for r in data]
            nn=[v for v in vals if v is not None and str(v).strip()!=""]
            kinds=sorted({type(v).__name__ for v in nn})
            # Summaries only. Never export raw row data, values, private keys or coordinates.
            item={"column":name,"nonempty":len(nn),"missing_or_blank":len(vals)-len(nn),"types":kinds,"distinct_count":len(set(map(str,nn)))}
            if nn and all(isinstance(v,(int,float,bool)) for v in nn):
                item["binary_0_1_only"]=all(v in (0,1) for v in nn)
            cols.append(item)
        sheets.append({"sheet":w.title,"first_nonempty_row":h+1,"nonempty_rows_after_header":len(data),"columns":cols})
    wb.close()
    if not sheets: raise ValueError("no workbook content")
    report.update(status="WORKBOOK_RETRIEVED_SCHEMA_REVIEW_REQUIRED",source=source,
                  filename=NAME,sha256=sha,md5=md5,bytes=len(payload),advertised_checksum=expected,
                  sheets=sheets)
    save()
def zenodo(rid):
    meta=get(f"https://zenodo.org/api/records/{rid}").json()
    if TITLE not in str(meta.get("metadata",{}).get("title","")).lower():
        raise ValueError("Zenodo title does not match")
    files=meta.get("files",[])
    report["attempts"].append({"source":f"Zenodo {rid}","advertised_files":[x.get("key") for x in files]})
    f=[x for x in files if str(x.get("key","")).casefold()==NAME.casefold()]
    if len(f)!=1: raise ValueError("exact workbook not advertised")
    url=f[0].get("links",{}).get("self") or f[0].get("links",{}).get("download")
    if not url: raise ValueError("missing download link")
    inspect(get(url).content,{"record":rid,"url":url,"doi":meta.get("doi")},f[0].get("checksum"))
def dryad():
    base="https://datadryad.org"
    meta=get(base+"/api/v2/datasets/"+urllib.parse.quote("doi:"+DOI,safe="")).json()
    if TITLE not in str(meta.get("title","")).lower(): raise ValueError("Dryad title does not match")
    def link(obj,key):
        href=obj.get("_links",{}).get(key,{}).get("href")
        if not href: raise ValueError("missing Dryad link "+key)
        return urllib.parse.urljoin(base,href)
    versions=get(link(meta,"stash:versions")).json()
    vs=versions.get("_embedded",{}).get("stash:versions",[])
    if not vs: raise ValueError("no Dryad versions")
    # Public release listed 2025-02-14; if multiple versions exist, inspect only that date.
    if len(vs)==1: v=vs[0]
    else:
        keep=[x for x in vs if str(x.get("publicationDate",x.get("published",""))).startswith("2025-02-14")]
        if len(keep)!=1: raise ValueError("published version ambiguous")
        v=keep[0]
    files=get(link(v,"stash:files")).json().get("_embedded",{}).get("stash:files",[])
    report["attempts"].append({"source":"Dryad","advertised_files":[x.get("path") for x in files]})
    matches=[x for x in files if pathlib.PurePosixPath(str(x.get("path",""))).name.casefold()==NAME.casefold()]
    if len(matches)!=1: raise ValueError("exact workbook not advertised")
    f=matches[0]; url=link(f,"stash:download")
    checksum=f.get("digest"); typ=f.get("digestType")
    expect=(str(typ).lower().replace("-","")+":"+str(checksum)) if checksum and typ else None
    inspect(get(url).content,{"doi":DOI,"url":url},expect)
save()
for label,fn in [("Zenodo published record",lambda:zenodo(14680637)),("Zenodo concept record",lambda:zenodo(14680636)),("Dryad",dryad)]:
    try:
        fn()
        if report["status"]=="WORKBOOK_RETRIEVED_SCHEMA_REVIEW_REQUIRED": break
    except (requests.RequestException,ValueError,KeyError,TypeError,AttributeError,io.UnsupportedOperation,Exception) as e:
        report["attempts"].append({"source":label,"error":type(e).__name__+": "+str(e)[:400]})
        save()
save()
print("PEREA_SOURCE_REPORT="+json.dumps(report,allow_nan=False),flush=True)
