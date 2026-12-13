"""G29 public intake; no third-party code execution."""
import requests,json,hashlib,io
from pathlib import Path
import pandas as pd,openpyxl
out=Path("output");out.mkdir(exist_ok=True)
rec={"attempts":[],"files":[]}
def get(url,cap=3000000):
    try:
        with requests.get(url,timeout=(10,25),stream=True) as r:
            a={"url":url,"status":r.status_code,"final_url":r.url};rec["attempts"].append(a)
            if r.status_code!=200:return None
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>cap:a["stop"]="byte cap";return None
            a["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:rec["attempts"].append({"url":url,"error":str(e)[:300]});return None
def save(src,n,b,expected=None,size=None):
    h=hashlib.sha256(b).hexdigest();md=hashlib.md5(b).hexdigest()
    f={"source":src,"name":n,"bytes":len(b),"sha256":h,"md5":md,"expected":expected,"size":size}
    rec["files"].append(f)
    if expected and expected.lower().split(":")[-1] not in (h,md):f["stop"]="hash mismatch";return
    if b.lstrip().lower().startswith((b"<html",b"<!doctype")):f["stop"]="HTML";return
    p=out/src/Path(n).name;p.parent.mkdir(exist_ok=True);p.write_bytes(b)
    try:
        if n.lower().endswith(".xlsx"):
            w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
            f["sheets"]=[]
            for s in w:
                rows=[list(r) for r in s.values];rows=[r for r in rows if any(x is not None for x in r)]
                f["sheets"].append({"name":s.title,"rows":len(rows),"cols":s.max_column,"preview":rows[:4]})
        elif n.lower().endswith(".csv"):
            d=pd.read_csv(io.BytesIO(b),sep=None,engine="python")
            f.update(rows=len(d),columns=d.columns.tolist(),preview=d.head(3).fillna("").astype(str).to_dict("records"),distinct=d.nunique(dropna=False).to_dict(),missing=d.isna().sum().to_dict())
        else:f["preview"]=b.decode("utf8",errors="replace")[:24000]
    except Exception as e:f["parse_error"]=str(e)[:400]
u="https://www.envidat.ch/api/action/package_show?id=a7d16ee7-974d-42e4-a16c-36351a0ee09c"
b=get(u)
if b:
    try:
        j=json.loads(b)["result"];rec["catalog"]={"title":j.get("title"),"license":j.get("license_id"),"resources":[{k:r.get(k) for k in ("id","name","url","size","hash","format")} for r in j["resources"]]}
        for r in j["resources"]:
            n=r["name"];z=n.lower()
            if "data_bats" in z or not z.endswith((".csv",".xlsx",".r",".txt")):continue
            if r.get("size") and isinstance(r["size"],int) and r["size"]>3000000:continue
            x=get(r["url"])
            if x:save("moser",n,x,r.get("hash") if len(str(r.get("hash","")))==32 or len(str(r.get("hash","")))==64 else None,r.get("size"))
    except Exception as e:rec["catalog_error"]=str(e)[:400]
# Exact public archived file with published MD5.
n="Nurul-Ain et al_Reproductive phenology of tropical insectivorous bats.xlsx"
from urllib.parse import quote
b=get("https://zenodo.org/records/5011766/files/"+quote(n)+"?download=1")
if b:save("nurul",n,b,"2671526f8d08db6c5af470e3573c4bc3")
(out/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
print("G29_CATALOG="+json.dumps({k:v for k,v in rec.items() if k!="files"},default=str,separators=(",",":")))
for f in rec["files"]:print("G29_FILE="+json.dumps(f,default=str,separators=(",",":")))
