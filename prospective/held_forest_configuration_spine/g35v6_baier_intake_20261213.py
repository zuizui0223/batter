"""G35: public Baier v6 file admission, no outcome analysis."""
import requests,hashlib,json,io,re,zipfile
from pathlib import Path
import pandas as pd,openpyxl
OUT=Path("output");OUT.mkdir(exist_ok=True)
base="https://data.mendeley.com/public-api/datasets/f6y5m7skz5"
ver=6
rec={"dataset":"10.17632/f6y5m7skz5.6","attempts":[],"manifest":[],"files":[]}
def get(u,params=None,cap=9000000):
    try:
        with requests.get(u,params=params,timeout=(8,25),stream=True) as r:
            a={"url":r.url.split("?")[0],"status":r.status_code};rec["attempts"].append(a)
            if r.status_code!=200:return None
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>cap:a["stop"]="size cap";return None
            a["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:
        rec["attempts"].append({"url":u.split("?")[0],"error":str(e)[:120]});return None
def js(u,p=None):
    b=get(u,p,2000000)
    if b is None:return None
    return json.loads(b)
folders=js(base+"/folders/"+str(ver));assert isinstance(folders,list)
rec["folders"]=[{"id":x["id"],"name":x.get("name"),"parent_id":x.get("parent_id")} for x in folders]
paths={x["id"]:x.get("name","") for x in folders}
print("G35V6_FOLDERS="+json.dumps(rec["folders"],separators=(",",":")),flush=True)
total=0
for f in [{"id":"root","name":"root"}]+folders:
    fid=f["id"];name=f.get("name","")
    if re.search(r"(?i)audio|video|figures|wav|rawsound",name):continue
    a=js(base+"/files",{"folder_id":fid,"version":ver,"$start":0,"$limit":1000})
    if not isinstance(a,list):continue
    for x in a:
        c=x.get("content_details",{}) or {};n=x["filename"];size=c.get("size",x.get("size"));h=c.get("sha256_hash");fileid=x["id"];u=c.get("download_url")
        rec["manifest"].append({"folder":name,"id":fileid,"name":n,"size":size,"sha256":h})
        if not re.search(r"(?i)\.(xlsx|xlsm|csv|tsv|txt|md|r|rmd|rdata|rds|mat|m|zip|sav)$",n):continue
        if not isinstance(size,(int,float)) or not 0<size<=8000000 or total+size>30000000 or not u:continue
        b=get(u)
        if b is None:continue
        sha=hashlib.sha256(b).hexdigest()
        v={"folder":name,"id":fileid,"name":n,"size":len(b),"sha256":sha,"expected":h};rec["files"].append(v)
        if len(b)!=size or h!=sha:v["stop"]="size or hash mismatch";continue
        p=OUT/fileid/Path(n).name;p.parent.mkdir(exist_ok=True);p.write_bytes(b);total+=len(b)
        try:
            if n.lower().endswith((".xlsx",".xlsm")):
                w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
                v["sheets"]=[{"name":s.title,"rows":s.max_row,"cols":s.max_column,"header":[str(z)[:180] if z is not None else None for z in next(s.values)]} for s in w]
            elif n.lower().endswith((".csv",".tsv")):
                d=pd.read_csv(io.BytesIO(b),sep=None,engine="python")
                v.update(rows=len(d),columns=list(d),nonmissing=d.notna().sum().to_dict(),distinct=d.nunique().to_dict())
            elif n.lower().endswith(".zip"):
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    assert z.testzip() is None
                    v["members"]=[{"name":i.filename,"size":i.file_size} for i in z.infolist()][:150]
            elif n.lower().endswith(".mat"):
                from scipy.io import whosmat
                v["variables"]=whosmat(io.BytesIO(b))
            elif n.lower().endswith((".rdata",".rds",".sav")):v["note"]="binary format not parsed in intake"
            else:
                lines=b.decode("utf8",errors="replace").splitlines()
                v["relevant_lines"]=[l[:400] for l in lines if re.search(r"(?i)read[._](csv|excel|table)|success|fail|attempt|search|wait|forag|flight|mastication|duration|prey|time_budget|hunting",l)][:100]
        except Exception as e:v["parse_error"]=str(e)[:180]
        print("G35V6_FILE="+json.dumps(v,separators=(",",":"),default=str),flush=True)
(OUT/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
print("G35V6_MANIFEST="+json.dumps({"manifest":rec["manifest"],"attempts":rec["attempts"]},separators=(",",":"),default=str),flush=True)
