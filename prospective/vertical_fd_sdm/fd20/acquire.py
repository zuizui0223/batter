"""Public supplementary-table intake; no access-control bypass."""
import requests,hashlib,json,pathlib,zipfile,io
p=pathlib.Path("fd20_intake");p.mkdir(exist_ok=True)
out={"files":[],"errors":[]}
for name in ["aab70042-sup-0003-TableS1.xlsx","aab70042-sup-0004-TableS2.xlsx"]:
    u="https://onlinelibrary.wiley.com/doi/suppl/10.1111/aab.70042/supinfo/"+name
    try:
        r=requests.get(u,timeout=(8,20));r.raise_for_status();b=r.content
        assert len(b)<2*1024*1024
        z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None and "xl/workbook.xml" in z.namelist()
        (p/name).write_bytes(b)
        out["files"].append({"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()})
    except Exception as e:out["errors"].append({"name":name,"error":str(e).split("?")[0][:300]})
(p/"receipt.json").write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
