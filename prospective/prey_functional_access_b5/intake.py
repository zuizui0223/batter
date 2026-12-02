"""Bounded public source intake, no ecological fit."""
import sys, io, json, hashlib, zipfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"prey_functional_access"))
from intake import get, checksum, schema

OUT=Path("prey-b5-intake")
URL="https://zenodo.org/records/7821119/files/TuneuCorral%20etal%202023_BatPest_1.0.1.csv?download=1"
MD5="d0369dc7d2362febb1a75f340e348218"
ALBERDI="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-020-14961-2/MediaObjects/41467_2020_14961_MOESM4_ESM.zip"
def pest():
    b,url,_=get(URL)
    assert hashlib.md5(b).hexdigest()==MD5
    for enc in ["utf-8-sig","cp1252"]:
        try:
            t=b.decode(enc,errors="strict")
            break
        except UnicodeDecodeError:continue
    else:raise ValueError("unsupported source encoding")
    d=pd.read_csv(io.StringIO(t),sep=None,engine="python",dtype=str)
    if len(d.columns)<4:raise ValueError("unexpected delimiter")
    cols=[]
    for k in d.columns:
        v=d[k].dropna()
        cols.append({"name":str(k),"nonmissing":len(v),"unique":int(v.nunique()),
             "examples":list(v.drop_duplicates().head(5))})
    return {"status":"SOURCE_SCHEMA_VERIFIED","url":url,**checksum(b),"encoding":enc,"rows":len(d),"columns":cols}
def alberdi():
    b,url,_=get(ALBERDI)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert sum(x.file_size for x in z.infolist())<=24*1024*1024
        members=[]
        for x in z.infolist():
            r={"name":x.filename,"size":x.file_size}
            if x.filename.lower().endswith((".csv",".xlsx",".tsv",".tab",".txt")) and x.file_size<12*1024*1024:
                v=z.read(x);r.update(checksum(v))
                try:r["schema"]=schema(v,x.filename)
                except Exception as e:r["error"]=str(e)[:500]
            members.append(r)
    return {"status":"SOURCE_INVENTORY","url":url,**checksum(b),"members":members}
S={"pest":pest,"alberdi":alberdi}
def run(k):
    try:return k,S[k]()
    except Exception as e:return k,{"status":"STOP_SOURCE","error":str(e)[:1000]}
if __name__=="__main__":
    OUT.mkdir(exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:result=dict(pool.map(run,S))
    (OUT/"receipt.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,default=str))
    for k,v in result.items():print(k,json.dumps(v,ensure_ascii=False,default=str)[:24000],flush=True)
