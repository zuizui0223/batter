import requests,hashlib,json,io,zipfile
from pathlib import Path
import openpyxl
out=Path("output");out.mkdir(exist_ok=True)
j=requests.get("https://zenodo.org/api/records/4937405",timeout=(8,25));j.raise_for_status();j=j.json()
f=[x for x in j["files"] if x["checksum"]=="md5:561bedd6f1e3cac9aa0a31f4acb00efa"];assert len(f)==1;f=f[0]
r=requests.get(f["links"]["self"],timeout=(8,25));r.raise_for_status();b=r.content
assert len(b)==f["size"] and len(b)<1000000 and hashlib.md5(b).hexdigest()==f["checksum"].split(":")[1]
with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None
(out/"moth.xlsx").write_bytes(b)
w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
rec={"doi":j.get("doi"),"name":f["key"],"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest(),"sheets":[]}
for s in w:
    rows=list(s.values);rows=[r for r in rows if any(x is not None for x in r)]
    rec["sheets"].append({"name":s.title,"rows":len(rows),"cols":s.max_column,"preview":[list(r) for r in rows[:4]],"nonmissing":[sum(r[i] is not None for r in rows[1:]) for i in range(s.max_column)]})
(out/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
print("G35D_INTAKE="+json.dumps(rec,separators=(",",":"),default=str))
