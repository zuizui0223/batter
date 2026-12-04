"""Public Figshare v3 small tabular source intake, no outcome scoring."""
import urllib.request,urllib.error,urllib.parse,io,json,hashlib,zipfile,csv,re
from pathlib import Path
import openpyxl
OUT=Path("road_height_source");OUT.mkdir(exist_ok=True)
URL="https://api.figshare.com/v2/articles/26124277/versions/3"
o={"status":"START","requests":{},"selected":[],"files":[]}
def get(k,url,cap):
    rec={"url":url.split("?")[0]};o["requests"][k]=rec
    try:
        with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"Academic public data verification","Accept":"*/*"}),timeout=45) as r:
            rec["http"]=r.status
            b=r.read(cap+1);assert len(b)<=cap,"download cap"
            rec.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            return b
    except Exception as e:
        if isinstance(e,urllib.error.HTTPError):rec["http"]=e.code
        rec["error"]=type(e).__name__+": "+str(e)[:160]
        return b""
def schema(b,name):
    ext=Path(name).suffix.lower()
    if ext==".xlsx":
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        s=[]
        for sh in w:
            r=next(sh.iter_rows(min_row=1,max_row=1,values_only=True),[])
            s.append({"sheet":sh.title,"rows":sh.max_row,"columns":[str(x)[:100] for x in r]})
        w.close()
        return {"sheets":s}
    if ext in (".csv",".tsv"):
        t=b.decode("utf-8-sig",errors="strict")
        sample=t[:4096]
        try:dia=csv.Sniffer().sniff(sample,delimiters=",;\t")
        except csv.Error:dia=csv.excel
        it=csv.reader(io.StringIO(t),dia);h=next(it,[]);n=0;bad=0
        for r in it:n+=1;bad+=len(r)!=len(h)
        return {"columns":h[:150],"rows":n,"ragged":bad}
    if ext==".zip" and zipfile.is_zipfile(io.BytesIO(b)):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            if sum(x.file_size for x in z.infolist())>50*1024**2:return {"archive_schema_stop":"unpacked cap"}
            assert z.testzip() is None
            return {"members":[{"name":x.filename,"bytes":x.file_size} for x in z.infolist() if not x.is_dir()]}
    return {"text_lines":len(b.decode("utf-8",errors="replace").splitlines())}
def main():
    b=get("metadata",URL,2*1024**2)
    if not b:o["status"]="METADATA_ACCESS_STOP";return
    j=json.loads(b)
    o["metadata"]={k:j.get(k) for k in ("id","version","doi","title","published_date","license","is_public")}
    assert j["id"]==26124277 and j["version"]==3
    if j.get("is_public") is False:o["status"]="NOT_PUBLIC_STOP";return
    fs=j.get("files",[])
    o["files"]=[{k:x.get(k) for k in ("id","name","size","computed_md5","supplied_md5","downloadUrl","download_url")} for x in fs]
    allow={".csv",".tsv",".xlsx",".xls",".r",".rmd",".txt",".md",".zip",".rds"}
    sel=[x for x in fs if Path(x["name"]).suffix.lower() in allow and int(x["size"])<=10*1024**2 and not re.search(r"video|movie|\\.mp4|\\.avi",x["name"],re.I)]
    if not sel or sum(int(x["size"]) for x in sel)>30*1024**2:o["status"]="FILE_BUDGET_OR_SCHEMA_STOP";return
    (OUT/"metadata.json").write_bytes(b)
    for x in sel:
        u=x.get("downloadUrl") or x.get("download_url")
        if not u or not u.startswith("https://"):raise ValueError("missing public file URL")
        data=get("file_"+str(x["id"]),u,10*1024**2)
        if not data:o["status"]="FILE_ACCESS_STOP";return
        md5=hashlib.md5(data).hexdigest();assert len(data)==int(x["size"])
        pin=x.get("computed_md5") or x.get("supplied_md5")
        assert pin and md5==pin.lower(),"official MD5 mismatch"
        name=Path(x["name"]).name;assert not (OUT/name).exists()
        (OUT/name).write_bytes(data)
        o["selected"].append({"name":name,"id":x["id"],"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest(),"md5":md5,"schema":schema(data,name)})
    o["status"]="COMPLETE_PUBLIC_SOURCE_INTAKE_NO_FIT"
try:main()
except Exception as e:o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:180]
finally:
    (OUT/"receipt.json").write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("ROAD_HEIGHT_SOURCE",json.dumps(o,allow_nan=False),flush=True)
