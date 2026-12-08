import requests, hashlib, json, zipfile, io
from pathlib import Path
from urllib.parse import quote,urljoin
import openpyxl
out=Path("ndt5_intake");out.mkdir(exist_ok=True)
base="https://datadryad.org"
doi="10.5061/dryad.8sk41pc"
s=requests.Session()
s.headers["User-Agent"]="Research data verification"
def get(path):
    r=s.get(urljoin(base,path),timeout=25);r.raise_for_status();return r.json()
d=get("/api/v2/datasets/"+quote(doi,safe=""))
(out/"dataset.json").write_text(json.dumps(d,indent=2))
vlink=d["_links"]["stash:versions"]["href"]
v=get(vlink)
(out/"versions.json").write_text(json.dumps(v,indent=2))
versions=v["_embedded"]["stash:versions"]
assert len(versions)==1, "version ambiguity"
version=versions[0]
file_link=version["_links"]["stash:files"]["href"]
f=get(file_link)
(out/"manifest.json").write_text(json.dumps(f,indent=2))
files=f["_embedded"]["stash:files"]
assert len(files)==1 and files[0]["path"].lower().endswith(".xlsx")
item=files[0]
print("MANIFEST",json.dumps(item),flush=True)
digest=item.get("digest")
if isinstance(digest,dict): algo=digest.get("type",digest.get("algorithm","")); expected=digest.get("value",digest.get("digest",""))
else: algo=item.get("digestType","");expected=digest
assert expected and algo.lower().replace("-","") in ("sha256","md5","sha1"),"no published digest"
fid=item["_links"]["self"]["href"].rstrip("/").split("/")[-1]
urls=[item.get("_links",{}).get("stash:download",{}).get("href",""),"/stash/downloads/file_stream/"+fid]
receipt=[]
for u in urls:
    if not u: continue
    try:
        r=s.get(urljoin(base,u),timeout=30)
        b=r.content
        ok=r.status_code==200 and hashlib.new(algo.lower().replace("-",""),b).hexdigest().lower()==expected.lower()
        receipt.append({"path":u,"status":r.status_code,"bytes":len(b),"digest_match":ok})
        if ok:
            with zipfile.ZipFile(io.BytesIO(b)) as z: assert z.testzip() is None
            (out/"Ghana.xlsx").write_bytes(b)
            w=openpyxl.load_workbook(io.BytesIO(b),data_only=True)
            schema=[{"name":ws.title,"rows":ws.max_row,"cols":ws.max_column,"first_rows":[[str(c) if c is not None else None for c in row] for row in ws.iter_rows(min_row=1,max_row=min(8,ws.max_row),values_only=True)]} for ws in w]
            (out/"schema.json").write_text(json.dumps(schema,indent=2))
            print("SCHEMA",json.dumps(schema),flush=True)
            break
    except Exception as e: receipt.append({"path":u,"error":str(e)})
(out/"receipt.json").write_text(json.dumps(receipt,indent=2))
print("RECEIPT",json.dumps(receipt),flush=True)
assert (out/"Ghana.xlsx").exists(),"verified workbook not recovered"
