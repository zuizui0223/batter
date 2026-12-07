from pathlib import Path
import urllib.request, urllib.error, hashlib, json, csv, io, zipfile, re
out=Path("direct_behavior_intake"); out.mkdir(exist_ok=True)
receipt={}
def get(url, limit=10_000_000):
    req=urllib.request.Request(url,headers={"User-Agent":"Research data source audit (public dataset)","Accept":"*/*"})
    with urllib.request.urlopen(req,timeout=25) as f:
        data=f.read(limit+1)
        if len(data)>limit: raise ValueError("size limit")
        return data, f.status
def task(name, fn):
    try: receipt[name]=fn()
    except Exception as e: receipt[name]={"status":"ACCESS_OR_SCHEMA_STOP","error":str(e)[:800]}
def solar():
    b,status=get("https://zenodo.org/records/10149959/files/data_bats_barre%20et%20al%202023.csv?download=1",5_000_000)
    md5=hashlib.md5(b).hexdigest()
    assert md5=="60ce63b79fd8a5b9bc4771997de97839", ("checksum mismatch",md5,len(b))
    (out/"barre_source.csv").write_bytes(b)
    s=b.decode("utf-8-sig",errors="strict")
    rows=csv.reader(io.StringIO(s),delimiter=csv.Sniffer().sniff(s[:20000],delimiters=";,\t").delimiter)
    head=next(rows); n=0; bad=0
    for row in rows:
        n+=1;bad+=int(len(row)!=len(head))
    return {"status":"RECOVERED","bytes":len(b),"md5":md5,"sha256":hashlib.sha256(b).hexdigest(),"columns":head,"rows":n,"nonmatching_width_rows":bad}
def dataverse():
    b,status=get("https://dataverse.nl/api/datasets/:persistentId/?persistentId=doi:10.34894/CHW0HB",2_000_000)
    d=json.loads(b)
    v=d["data"]["latestVersion"]
    fs=[{"name":f.get("label"),"restricted":f.get("restricted"),"id":f.get("dataFile",{}).get("id"),"bytes":f.get("dataFile",{}).get("filesize"),"type":f.get("dataFile",{}).get("contentType")} for f in v.get("files",[])]
    (out/"hermans_catalogue.json").write_text(json.dumps(fs,indent=2))
    return {"status":"METADATA_ONLY","files":fs}
def turbine():
    b,status=get("https://api.figshare.com/v2/articles/31112509",2_000_000)
    d=json.loads(b)
    fs=[]
    for f in d.get("files",[]):
        a={k:f.get(k) for k in ["name","id","size","computed_md5","supplied_md5"]}
        if f.get("size",0)<=2_000_000 and re.search(r"\.(csv|tsv|xlsx|xls|zip|txt)$",f["name"],re.I):
            try:
                raw,_=get(f["downloadUrl"],2_000_000)
                h=hashlib.md5(raw).hexdigest()
                assert h==(f.get("computed_md5") or f.get("supplied_md5"))
                (out/("turbine_"+str(f["id"])+"_"+Path(f["name"]).name)).write_bytes(raw)
                a["sha256"]=hashlib.sha256(raw).hexdigest();a["status"]="RECOVERED"
            except Exception as e:a["status"]="ACCESS_OR_CHECKSUM_STOP";a["error"]=str(e)[:300]
        fs.append(a)
    return {"status":"METADATA_RECOVERED","files":fs}
task("solar",solar);task("hermans",dataverse);task("turbine",turbine)
(out/"receipt.json").write_text(json.dumps(receipt,indent=2,ensure_ascii=False))
print(json.dumps(receipt,ensure_ascii=False))
