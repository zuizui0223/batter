"""MD4B bounded public original observation experiment recovery."""
import sys, json, hashlib, zipfile, io
from pathlib import Path
import requests,openpyxl
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
R={"status":"START","sources":{},"detection_calibrated":False}
def get(url,params=None):
    with requests.get(url,params=params,stream=True,timeout=(12,30)) as q:
        q.raise_for_status()
        b=bytearray()
        for x in q.iter_content(65536):
            b.extend(x)
            if len(b)>5_000_000:raise ValueError("file cap")
        return bytes(b)
def inspect(name,b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    sheets=[]
    for s in w:
        rows=[]
        for row in s.iter_rows(min_row=1,max_row=min(s.max_row,4),values_only=True):
            rows.append([str(x)[:180] if x is not None else None for x in row[:100]])
        sheets.append({"sheet":s.title,"rows":s.max_row,"columns":s.max_column,"preview":rows})
    w.close()
    (out/name).write_bytes(b)
    return {"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"sheets":sheets}
def save():
    (out/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False)+"\n")
    print("MD4B",json.dumps(R,ensure_ascii=False),flush=True)
g=R["sources"]["gilmour"]={"doi":"10.17632/gb45nfkkk5.1","status":"SOURCE_STOP","files":[]}
try:
    u="https://data.mendeley.com/public-api/datasets/gb45nfkkk5/files"
    raw=get(u,{"folder_id":"root","version":"1"})
    m=json.loads(raw)
    g["response_type"]=type(m).__name__
    g["response_keys"]=list(m)[:20] if isinstance(m,dict) else []
    if isinstance(m,dict):m=m.get("files",m.get("results",m.get("data",[])))
    if isinstance(m,dict):m=m.get("files",m.get("results",[]))
    assert isinstance(m,list),"unrecognized list schema"
    expected={"Acoustic_dataset.xlsx","Call_measurement_dataset.xlsx","Trajectory_measurements_dataset.xlsx"}
    g["inventory"]=[{"name":v.get("filename"),"size":v.get("size"),"id":v.get("id")} for v in m]
    assert expected<={v.get("filename") for v in m},"missing literal file entries"
    for v in m:
        name=v.get("filename")
        if name not in expected:continue
        try:
            d=v.get("content_details",{})
            url=d.get("download_url")
            assert url,"no published download URL"
            b=get(url)
            n=d.get("size",v.get("size"))
            if n is not None:assert len(b)==int(n),"size mismatch"
            h=d.get("sha256_hash")
            if h:assert hashlib.sha256(b).hexdigest()==h,"registry hash mismatch"
            entry=inspect(name,b);entry["registry_sha256"]=h;g["files"].append(entry)
        except Exception as e:g["files"].append({"name":name,"stop":str(e)[:400]})
    k=sum("sheets" in f for f in g["files"])
    g["status"]="INSPECTED" if k==3 else "PARTIAL" if k else "SOURCE_STOP"
except Exception as e:g["stop"]=str(e)[:500]
save()
e=R["sources"]["entling"]={"doi":"10.1111/aab.70042","status":"SOURCE_STOP","files":[]}
for name in ["aab70042-sup-0003-TableS1.xlsx","aab70042-sup-0004-TableS2.xlsx"]:
    url="https://onlinelibrary.wiley.com/doi/suppl/10.1111/aab.70042/supinfo/"+name
    try:
        b=get(url);e["files"].append(inspect(name,b))
    except Exception as ex:e["files"].append({"name":name,"stop":str(ex)[:500]})
k=sum("sheets" in f for f in e["files"]);e["status"]="INSPECTED" if k==2 else "PARTIAL" if k else "SOURCE_STOP"
R["status"]="INTAKE_COMPLETE";save()
