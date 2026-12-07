import json, hashlib, zipfile, io, urllib.request
from pathlib import Path
out=Path("elife_publisher_supplement");out.mkdir(exist_ok=True)
url="https://cdn.elifesciences.org/articles/84190/elife-84190-supp1-v1.xlsx"
r={"url":url}
try:
    req=urllib.request.Request(url,headers={"User-Agent":"Scientific reproducibility audit"})
    with urllib.request.urlopen(req,timeout=35) as response:
        b=response.read(5000001);r["http"]=response.status
    assert len(b)<=5000000 and b[:4]==b"PK\x03\x04"
    with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None and "xl/workbook.xml" in z.namelist()
    (out/"elife-84190-supp1-v1.xlsx").write_bytes(b)
    r.update(status="WORKBOOK_RECOVERED",bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
    import openpyxl
    w=openpyxl.load_workbook(io.BytesIO(b),data_only=True,read_only=True)
    r["sheets"]=[]
    for s in w:
        rows=list(s.values)
        r["sheets"].append({"name":s.title,"nrows":s.max_row,"ncols":s.max_column,"first_rows":[[str(c)[:160] if c is not None else None for c in row[:30]] for row in rows[:12]]})
except Exception as e:r.update(status="SOURCE_OR_SCHEMA_STOP",error=repr(e))
(out/"receipt.json").write_text(json.dumps(r,indent=2))
print(json.dumps(r))
