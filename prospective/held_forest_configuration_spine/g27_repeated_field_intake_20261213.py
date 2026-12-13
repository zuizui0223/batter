"""G27 public source intake: read data only, never execute third-party code."""
import requests,hashlib,json,io,zipfile
from pathlib import Path
import pandas as pd
import pyreadr
import openpyxl
import numpy as np
import rdata
out=Path("output");out.mkdir(exist_ok=True)
rec={"attempts":[],"files":[],"catalogs":{}}
def get(url,limit=5_000_000):
    try:
        with requests.get(url,timeout=(10,25),stream=True) as r:
            a={"url":url,"status":r.status_code,"final_url":r.url,"type":r.headers.get("Content-Type")};rec["attempts"].append(a)
            if r.status_code!=200:return None
            b=bytearray()
            for chunk in r.iter_content(65536):
                b.extend(chunk)
                if len(b)>limit:a["stop"]="size cap";return None
            a["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:
        rec["attempts"].append({"url":url,"error":str(e)[:250]});return None
def describe(x):
    if hasattr(x,"shape"):
        a=np.asarray(x)
        d={"shape":list(a.shape),"dtype":str(a.dtype)}
        if a.dtype.kind in "fiub":
            finite=a[np.isfinite(a)]
            d.update(finite=int(finite.size),nonfinite=int(a.size-finite.size),min=float(finite.min()) if finite.size else None,max=float(finite.max()) if finite.size else None,unique_first=np.unique(finite)[:30].tolist(),sum=float(finite.sum()))
        if hasattr(x,"dims"):d["dims"]=list(x.dims);d["coords"]={str(k):np.asarray(v).tolist()[:60] for k,v in x.coords.items()}
        if isinstance(x,pd.DataFrame):d["columns"]=list(x.columns);d["preview"]=x.head(3).astype(str).to_dict("records")
        return d
    if isinstance(x,dict):return {"keys":list(x),"children":{str(k):describe(v) for k,v in list(x.items())[:25]}}
    if isinstance(x,(list,tuple)):return {"len":len(x),"preview":str(x[:4])[:500]}
    return {"type":str(type(x)),"preview":str(x)[:500]}
def inspect(n,b,path):
    if n.lower().endswith((".rdata",".rda",".rds")):
        data=rdata.read_rda(path) if not n.lower().endswith(".rds") else rdata.read_rds(path)
        return {"objects":describe(data)}
    if n.lower().endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert z.testzip() is None
            return {"members":[{"name":x.filename,"bytes":x.file_size} for x in z.infolist()]}
    if n.lower().endswith(".xlsx"):
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        return {"sheets":[{"name":s.title,"rows":s.max_row,"cols":s.max_column,"preview":[list(r) for r in s.iter_rows(min_row=1,max_row=min(4,s.max_row),values_only=True)]} for s in w]}
    if n.lower().endswith((".csv",".tsv")):
        x=pd.read_csv(io.BytesIO(b),sep=None,engine="python")
        return describe(x)
    return {"preview":b.decode("utf-8",errors="replace")[:12000]}
def save(src,n,b,expected=None,size=None):
    md=hashlib.md5(b).hexdigest();sha=hashlib.sha256(b).hexdigest()
    f={"source":src,"name":n,"bytes":len(b),"md5":md,"sha256":sha,"expected":expected,"size":size}
    rec["files"].append(f)
    if expected and expected.split(":")[-1].lower() not in (md,sha):
        f["stop"]="checksum mismatch";return
    if size and size!=len(b):f["stop"]="size mismatch";return
    p=out/src/Path(n).name;p.parent.mkdir(exist_ok=True);p.write_bytes(b)
    try:f.update(inspect(n,b,p))
    except Exception as e:f["parse_error"]=str(e)[:500]
# Published Zenodo file URLs with fixed public checksums.
for n,md in [("array.rdata","f8c12cd9ebf63011ac751aeea3576691"),("model_notrait_for_supplement.R","e5d5990eb9f0fde2dbf37678b9360061"),("model_with_trait_for_supplement.R","dc6c0f9f5ada1dcec80b0cf98f59ae4c")]:
    b=get("https://zenodo.org/records/5021472/files/"+n+"?download=1")
    if b:save("frank",n,b,md)
b=get("https://zenodo.org/api/records/7814619",1_000_000)
if b:
    try:
        j=json.loads(b);rec["catalogs"]["diniz"]={"title":j.get("metadata",{}).get("title"),"doi":j.get("doi"),"related":j.get("metadata",{}).get("related_identifiers"),"files":j.get("files",[])}
        for f in j.get("files",[]):
            n=f["key"];u=f.get("links",{}).get("self")
            if u and f.get("size",0)<5_000_000:
                x=get(u)
                if x:save("diniz",n,x,f.get("checksum"),f.get("size"))
    except Exception as e:rec["diniz_error"]=str(e)
# BioTIME individual advertised endpoints; do not bypass terms or forms.
for sid in [515,675]:
    for tag in ["rawdata","metadata"]:
        b=get("https://biotime.st-andrews.ac.uk/dl_request.php?dl="+tag+"&study="+str(sid))
        if b:
            if b[:2]==b"PK":save("biotime"+str(sid),tag+".zip",b)
            elif b.lstrip().lower().startswith((b"<html",b"<!doctype")):
                rec["attempts"][-1]["stop"]="HTML or download form, not observations"
            else:save("biotime"+str(sid),tag+".csv",b)
(out/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
for f in rec["files"]:print("G27_FILE="+json.dumps(f,default=str,separators=(",",":")))
print("G27_CATALOG="+json.dumps({"attempts":rec["attempts"],"catalogs":rec["catalogs"],"errors":{k:v for k,v in rec.items() if k.endswith("error")}},default=str,separators=(",",":")))
