"""G31 source admission; no ecological outcome score."""
import requests,hashlib,json,io
from pathlib import Path
import pandas as pd
import numpy as np
out=Path("output");out.mkdir(exist_ok=True)
u="https://zenodo.org/api/records/10149959"
r=requests.get(u,timeout=(10,30));r.raise_for_status();j=r.json()
f=[x for x in j["files"] if x["key"].endswith(".csv")];assert len(f)==1
f=f[0];assert f["checksum"]=="md5:60ce63b79fd8a5b9bc4771997de97839"
r=requests.get(f["links"]["self"],timeout=(10,60));r.raise_for_status();raw=r.content
assert len(raw)==f["size"] and len(raw)<5_000_000 and hashlib.md5(raw).hexdigest()==f["checksum"].split(":")[1]
(out/"barre.csv").write_bytes(raw)
d=pd.read_csv(io.BytesIO(raw),sep=None,engine="python",dtype=str)
def field(c):
    x=d[c];num=pd.to_numeric(x.str.replace(",",".",regex=False),errors="coerce")
    return {"n":int(x.notna().sum()),"distinct":int(x.nunique()),"examples":x.dropna().unique()[:8].tolist(),"numeric":int(num.notna().sum()),"range":[float(num.min()),float(num.max())] if num.notna().any() else None}
rec={"source":{"doi":j["doi"],"key":f["key"],"bytes":len(raw),"sha256":hashlib.sha256(raw).hexdigest(),"md5":hashlib.md5(raw).hexdigest(),"license":j.get("metadata",{}).get("license")},
"rows":len(d),"columns":d.columns.tolist(),"schema":{c:field(c) for c in d},"preview":d.head(3).fillna("").to_dict("records")}
(out/"intake.json").write_text(json.dumps(rec,indent=2,allow_nan=False)+"\n")
print("G31_INTAKE="+json.dumps(rec,separators=(",",":"),allow_nan=False))
