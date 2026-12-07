import requests,json,hashlib,concurrent.futures
from pathlib import Path
out=Path("capture_success_intake");out.mkdir(exist_ok=True)
datasets={"myotis":("smx7n93syw",1),"greater_noctule":("9gnxdgxm95",4),"urban_noctule":("67njb78d59",1)}
def get(u,cap=3000000):
    with requests.get(u,timeout=(10,20),stream=True,headers={"User-Agent":"Public scientific data reproducibility audit","Accept":"application/json, */*"}) as r:
        r.raise_for_status()
        b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>cap:raise ValueError("size budget")
        return bytes(b)
def work(k,v):
    ds,ver=v
    o={"doi":f"10.17632/{ds}.{ver}","files":[]}
    try:
        u=f"https://data.mendeley.com/public-api/datasets/{ds}/files?version={ver}"
        raw=get(u);(out/(k+"_catalogue.json")).write_bytes(raw)
        d=json.loads(raw)
        if isinstance(d,dict):
            d=d.get("files",d.get("data"))
        if not isinstance(d,list):raise ValueError("unexpected catalogue schema")
        # The public catalogue may contain folders rather than a flat list. Retain them without invented file paths.
        for f in d:
            a={x:f.get(x) for x in ("id","filename","name","size","type","content_details","folder_id")}
            cd=f.get("content_details") or {}
            n=str(f.get("filename") or f.get("name") or "")
            a["status"]="METADATA"
            link=cd.get("download_url") or f.get("download_url")
            sz=cd.get("size") or f.get("size")
            if link and isinstance(sz,(int,float)) and 0<sz<=8000000 and n.lower().endswith((".xlsx",".csv",".txt",".r",".m",".mat")):
                try:
                    b=get(link,8000000)
                    assert len(b)==sz
                    md5=hashlib.md5(b).hexdigest();h=hashlib.sha256(b).hexdigest()
                    expected=cd.get("sha256_hash")
                    if expected:assert h==expected
                    p=out/(k+"_"+str(f.get("id",""))+"_"+Path(n).name);p.write_bytes(b)
                    a.update(status="RECOVERED",local_name=p.name,bytes=len(b),md5=md5,sha256=h)
                except Exception as e:a.update(status="STOP",error=repr(e)[:300])
            o["files"].append(a)
        o["status"]="CATALOGUE_RECOVERED"
    except Exception as e:o.update(status="ACCESS_OR_SCHEMA_STOP",error=repr(e)[:400])
    return o
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e:
    futures={k:e.submit(work,k,v) for k,v in datasets.items()}
    receipt={k:f.result() for k,f in futures.items()}
(out/"receipt.json").write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt))
