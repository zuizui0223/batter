import requests,json,hashlib,re,concurrent.futures
from pathlib import Path
from urllib.parse import urlparse
O=Path("function_space_intake_iii");O.mkdir(exist_ok=True)
def get(url,cap=3000000,params=None,accept="*/*"):
    try:
        with requests.get(url,params=params,headers={"User-Agent":"Research reproducibility public source audit","Accept":accept},timeout=(8,20),stream=True) as r:
            d={"url":r.url,"http":r.status_code,"content_type":r.headers.get("content-type","")}
            if r.status_code!=200:return None,d
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>cap:raise ValueError("size budget")
            d.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
            return bytes(b),d
    except Exception as e:return None,{"url":url,"error":repr(e)[:300]}
def store(b,n): (O/n).write_bytes(b)
def mend(ds,v):
    result={"id":ds,"version":v,"requests":[],"recovered":[]}
    landing=f"https://data.mendeley.com/datasets/{ds}/{v}"
    b,d=get(landing);result["requests"].append(d)
    if b is not None:store(b,ds+"_landing.html")
    meta,d=get(f"https://api.datacite.org/dois/10.17632/{ds}.{v}");result["requests"].append(d)
    if meta:store(meta,ds+"_datacite.json")
    calls=[(f"https://data.mendeley.com/public-api/datasets/{ds}/files",{"folder_id":"root","version":v}), (f"https://api.data.mendeley.com/datasets/publics/{ds}/files",{"version":v})]
    for j,(url,params) in enumerate(calls):
        raw,d=get(url,params=params,accept="application/json");result["requests"].append(d)
        if not raw:continue
        try:
            entries=json.loads(raw);store(raw,f"{ds}_catalogue{j}.json")
            if isinstance(entries,dict):entries=entries.get("files",entries.get("data",[]))
            if not isinstance(entries,list):continue
            for f in entries:
                cd=f.get("content_details") or {}
                link=cd.get("download_url") or f.get("download_url")
                name=f.get("filename") or f.get("name") or ""
                sz=cd.get("size") or f.get("size")
                if not(link and isinstance(sz,int) and 0<sz<=8000000 and str(name).lower().endswith((".csv",".xlsx",".mat",".txt",".m",".r"))):continue
                x,a=get(link,8000000);result["requests"].append(a)
                if x is None:continue
                h=hashlib.sha256(x).hexdigest()
                if len(x)!=sz or (cd.get("sha256_hash") and h!=cd["sha256_hash"]):a["validation"]="MISMATCH";continue
                n=ds+"_"+str(f.get("id"))+"_"+Path(name).name;store(x,n);result["recovered"].append({"file":n,**a})
            break
        except Exception as e:result["requests"].append({"parse_error":repr(e)[:300]})
    return result
def bridge():
    b,a=get("https://zenodo.org/api/records/3929723")
    result={"requests":[a],"files":[]}
    if not b:return result
    store(b,"bridge_metadata.json")
    for f in json.loads(b).get("files",[]):
        d={k:f.get(k) for k in ("key","size","checksum")};result["files"].append(d)
        if not 0<f["size"]<=30000000 or not f["key"].lower().endswith((".csv",".r",".xlsx",".zip",".txt",".md",".rds")):continue
        x,a=get(f["links"]["self"],30000000);d["download"]=a
        if x is None:continue
        if len(x)!=f["size"] or "md5:"+hashlib.md5(x).hexdigest()!=f["checksum"]:d["status"]="MISMATCH";continue
        n="bridge_"+Path(f["key"]).name;store(x,n);d.update(status="RECOVERED",local_name=n,sha256=hashlib.sha256(x).hexdigest())
    return result
tasks={"myotis":lambda:mend("smx7n93syw",1),"greater_noctule":lambda:mend("9gnxdgxm95",4),"social":lambda:mend("h7krh54zxc",1),"bridge":bridge}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
    fs={k:ex.submit(v) for k,v in tasks.items()};receipt={}
    for k,f in fs.items():
        try:receipt[k]=f.result()
        except Exception as e:receipt[k]={"error":repr(e)}
(O/"receipt.json").write_text(json.dumps(receipt,indent=2))
print(json.dumps({k:{"status":v.get("error","complete"),"recovered":v.get("recovered",v.get("files",[]))} for k,v in receipt.items()})[:12000])
