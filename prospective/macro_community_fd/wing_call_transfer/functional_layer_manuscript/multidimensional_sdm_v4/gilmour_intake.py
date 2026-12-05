"""Gilmour original public Mendeley files; schema-level independent source audit."""
import sys, json, hashlib, zipfile, io
from pathlib import Path
import requests,openpyxl
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
R={"doi":"10.17632/gb45nfkkk5.1","status":"SOURCE_STOP","files":[]}
def get(url):
    with requests.get(url,stream=True,timeout=(12,25)) as q:
        q.raise_for_status()
        b=bytearray()
        for chunk in q.iter_content(65536):
            b.extend(chunk)
            if len(b)>4_000_000:raise ValueError("size cap")
        return bytes(b)
try:
    url="https://data.mendeley.com/public-api/datasets/gb45nfkkk5/files?version=1"
    b=get(url);m=json.loads(b)
    if isinstance(m,dict):m=m.get("files",m.get("results",[]))
    expected={"Acoustic_dataset.xlsx","Call_measurement_dataset.xlsx","Trajectory_measurements_dataset.xlsx"}
    need={v.get("filename") for v in m};assert expected<=need,sorted(str(x) for x in need)
    R["inventory"]=[{"name":v.get("filename"),"size":v.get("size"),"checksum":v.get("content_details",{}).get("sha256_hash")} for v in m]
    for v in m:
        name=v.get("filename")
        if name not in expected:continue
        item={"name":name};R["files"].append(item)
        try:
            detail=v.get("content_details",{})
            url=detail.get("download_url")
            if not url:raise ValueError("no published download URL")
            b=get(url);digest=hashlib.sha256(b).hexdigest()
            n=detail.get("size",v.get("size"))
            if n is not None:assert len(b)==int(n),"size mismatch"
            if detail.get("sha256_hash"):assert digest==detail["sha256_hash"],"sha mismatch"
            with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None
            w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
            sheets=[]
            for s in w:
                rows=[]
                for row in s.iter_rows(min_row=1,max_row=min(s.max_row,3),values_only=True):
                    rows.append([str(x)[:180] if x is not None else None for x in row[:100]])
                sheets.append({"sheet":s.title,"rows":s.max_row,"cols":s.max_column,"preview":rows})
            w.close()
            (out/name).write_bytes(b)
            item.update(bytes=len(b),sha256=digest,registry_sha256=detail.get("sha256_hash"),sheets=sheets)
        except Exception as e:item["stop"]=str(e)[:400]
    if sum("sheets" in x for x in R["files"])==3:R["status"]="INSPECTED"
    elif any("sheets" in x for x in R["files"]):R["status"]="PARTIAL"
except Exception as e:R["stop"]=str(e)[:500]
(out/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False)+"\n")
print("GILMOUR",json.dumps(R,ensure_ascii=False))
