"""Public author data retrieval and schema gate; no fitted outcomes."""
import requests,hashlib,json,io,zipfile
from pathlib import Path
import openpyxl
from scipy.io import whosmat
out=Path("output");out.mkdir(exist_ok=True)
rec={"attempts":[],"files":[]}; remaining=12_000_000
def get(url,limit):
    try:
        with requests.get(url,timeout=(10,20),stream=True) as r:
            a={"url":url,"status":r.status_code,"final_url":r.url};rec["attempts"].append(a)
            if r.status_code!=200:return None
            b=bytearray()
            for chunk in r.iter_content(65536):
                b.extend(chunk)
                if len(b)>limit:a["stop"]="byte cap";return None
            a["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:
        rec["attempts"].append({"url":url,"error":str(e)[:250]});return None
def save(n,b,meta=None):
    f={"name":n,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest(),"metadata":meta}
    rec["files"].append(f)
    try:
        if n.endswith(".xlsx"):
            w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
            f["sheets"]=[{"name":s.title,"rows":s.max_row,"columns":s.max_column,"preview":[list(r) for r in s.iter_rows(min_row=1,max_row=min(5,s.max_row),values_only=True)]} for s in w]
        elif n.endswith(".mat"):
            f["variables"]=whosmat(io.BytesIO(b))
        elif n.lower().endswith((".r",".m",".csv",".txt",".md")):
            f["preview"]=b.decode("utf-8",errors="replace")[:8000 if n.lower().endswith((".r",".m")) else 1200]
        elif n.endswith(".zip"):
            f["members"]=[{"name":x.filename,"bytes":x.file_size} for x in zipfile.ZipFile(io.BytesIO(b)).infolist()]
        (out/Path(n).name).write_bytes(b)
    except Exception as e:f["parse_error"]=str(e)
n="elife-84190-supp1-v1.xlsx"
b=get("https://cdn.elifesciences.org/articles/84190/"+n,1000000)
if b:save(n,b)
base="https://data.mendeley.com/public-api/datasets/smx7n93syw/files?version=1&folder_id=root"
b=get(base,1000000)
if b:
    try:
        d=json.loads(b);rec["catalog"]=d
        items=d if isinstance(d,list) else d.get("files",[])
        for f in items:
            n=f.get("filename") or f.get("name") or ""
            c=f.get("content_details") or {};url=c.get("download_url") or f.get("download_url")
            size=c.get("size") or f.get("size") or 0
            if not url or not n or size>remaining or not n.lower().endswith((".mat",".csv",".r",".m",".xlsx",".txt",".md",".zip")):continue
            x=get(url,min(remaining,max(size+1024,1000000)))
            if x is None:continue
            expected=c.get("sha256_hash") or c.get("sha256")
            if expected and expected!=hashlib.sha256(x).hexdigest():
                rec["attempts"][-1]["stop"]="checksum mismatch";continue
            if size and len(x)!=size:rec["attempts"][-1]["stop"]="size mismatch";continue
            remaining-=len(x);save(n,x,{"id":f.get("id"),"size":size,"expected_sha256":expected})
    except Exception as e:rec["catalog_error"]=str(e)
(out/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
print("G20B_INTAKE="+json.dumps(rec,default=str,separators=(",",":")))
