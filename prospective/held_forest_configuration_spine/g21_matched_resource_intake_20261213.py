"""G21 public source gate; no fitted ecological outcomes."""
import requests,hashlib,json,io,csv,zipfile,gzip
from pathlib import Path
from urllib.parse import urlparse
import pandas as pd
import openpyxl
out=Path("output");out.mkdir(exist_ok=True)
receipt={"attempts":[],"sources":{}}
def get(url,limit=20_000_000):
    try:
        with requests.get(url,timeout=(10,30),stream=True) as r:
            a={"url":url,"status":r.status_code,"final_url":r.url};receipt["attempts"].append(a)
            if r.status_code!=200:return None
            b=bytearray()
            for chunk in r.iter_content(65536):
                b.extend(chunk)
                if len(b)>limit:a["stop"]="byte cap";return None
            a["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:
        receipt["attempts"].append({"url":url,"error":str(e)[:400]});return None
def inspect(n,b):
    if n.lower().endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            return {"members":[{"name":x.filename,"size":x.file_size} for x in z.infolist()]}
    if n.lower().endswith((".xlsx",".xlsm")):
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        return {"sheets":[{"name":s.title,"rows":s.max_row,"columns":s.max_column,"preview":[list(r) for r in s.iter_rows(min_row=1,max_row=min(4,s.max_row),values_only=True)]} for s in w]}
    if n.lower().endswith((".csv",".tsv",".csv.gz")):
        if n.lower().endswith(".gz"):b=gzip.decompress(b)
        df=pd.read_csv(io.BytesIO(b),sep=None,engine="python")
        return {"rows":len(df),"columns":list(df.columns),"preview":df.head(3).fillna("").astype(str).to_dict("records"),"nonmissing":df.notna().sum().to_dict()}
    if n.lower().endswith((".r",".txt",".md",".xml",".json")):
        return {"preview":b.decode("utf-8",errors="replace")[:2500]}
    return {"note":"unparsed"}
def fetchfiles(source,entries):
    remaining=20_000_000;files=[]
    for n,url,size,expected in entries:
        if not n.lower().endswith((".csv",".tsv",".csv.gz",".xlsx",".zip",".r",".txt",".md",".xml",".json",".rds",".rdata")):continue
        if size and size>remaining:continue
        b=get(url,min(remaining,size+1024) if size else remaining)
        if b is None:continue
        sha=hashlib.sha256(b).hexdigest();md5=hashlib.md5(b).hexdigest()
        f={"name":n,"bytes":len(b),"sha256":sha,"md5":md5,"expected":expected,"expected_size":size}
        files.append(f)
        if size and len(b)!=size:f["stop"]="size mismatch";continue
        if expected and expected.lower().split(":")[-1] not in [sha,md5]:f["stop"]="checksum mismatch";continue
        remaining-=len(b)
        (out/source).mkdir(exist_ok=True)
        (out/source/Path(n).name).write_bytes(b)
        try:f.update(inspect(n,b))
        except Exception as e:f["parse_error"]=str(e)[:300]
    return files
b=get("https://zenodo.org/api/records/14821225",1000000)
if b:
    try:
        j=json.loads(b);receipt["sources"]["appel"]={"title":j.get("metadata",{}).get("title"),"doi":j.get("doi"),"catalog":j.get("files",[])}
        entries=[(x["key"],x["links"]["self"],x.get("size"),x.get("checksum")) for x in j.get("files",[]) if x.get("links",{}).get("self")]
        receipt["sources"]["appel"]["files"]=fetchfiles("appel",entries)
    except Exception as e:receipt["sources"]["appel_error"]=str(e)
b=get("https://www.sciencebase.gov/catalog/item/62eafa71d34eacf53971d30b?format=json",2000000)
if b:
    try:
        j=json.loads(b);receipt["sources"]["metcalfe"]={"title":j.get("title"),"catalog":j.get("files",[])}
        entries=[]
        for x in j.get("files",[]):
            if not x.get("url"):continue
            expected=x.get("checksum")
            if isinstance(expected,dict):expected=expected.get("value")
            if not isinstance(expected,str) or len(expected.split(":")[-1]) not in (32,64):expected=None
            entries.append((x["name"],x["url"],x.get("size"),expected))
        receipt["sources"]["metcalfe"]["files"]=fetchfiles("metcalfe",entries)
    except Exception as e:receipt["sources"]["metcalfe_error"]=str(e)
(out/"receipt.json").write_text(json.dumps(receipt,indent=2,default=str)+"\n")
print("G21_INTAKE="+json.dumps(receipt,default=str,separators=(",",":")))
