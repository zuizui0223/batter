import hashlib,io,json,zipfile,csv,concurrent.futures
from pathlib import Path
import requests
out=Path("plant_inventory_intake");out.mkdir(exist_ok=True)
def fetch(u,cap=120_000_000,params=None):
    h={"User-Agent":"Public scientific data reproducibility audit","Accept":"*/*"}
    with requests.get(u,params=params,timeout=(12,50),stream=True,headers=h) as r:
        info={"url":r.url,"http":r.status_code,"content_type":r.headers.get("content-type",""),"content_length":r.headers.get("content-length")}
        if r.status_code!=200:return None,info
        b=bytearray()
        for c in r.iter_content(262144):
            b.extend(c)
            if len(b)>cap: raise ValueError("source exceeds fixed size budget")
        info.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
        return bytes(b),info
def inspect_zip(b):
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        fs=[]
        for i in z.infolist():
            if i.is_dir():continue
            d={"name":i.filename,"bytes":i.file_size,"crc":hex(i.CRC)}
            if i.filename.lower().endswith((".csv",".txt",".tsv")):
                with z.open(i) as f:d["header"]=f.readline(20000).decode("utf-8-sig",errors="replace")[:6000]
            fs.append(d)
        return fs
def splot():
    b,a=fetch("https://idata.idiv.de/ddm/Data/DownloadZip/3474?version=5779")
    if b is None:return a
    if not zipfile.is_zipfile(io.BytesIO(b)):return {**a,"status":"NON_ZIP","prefix":b[:300].decode(errors="replace")}
    a["members"]=inspect_zip(b);(out/"splotopen.zip").write_bytes(b)
    return {**a,"status":"RECOVERED","file":"splotopen.zip"}
def ntt():
    b,a=fetch("https://data.mendeley.com/public-api/datasets/jmv8bn8fwc/files",3_000_000,{"folder_id":"root","version":2})
    if b is None:return a
    (out/"ntt_catalogue.json").write_bytes(b)
    d=json.loads(b)
    if isinstance(d,dict):d=d.get("files",d.get("data",[]))
    rows=[]
    for f in d:
        cd=f.get("content_details") or {}; name=f.get("filename") or f.get("name") or ""; url=cd.get("download_url") or f.get("download_url")
        size=cd.get("size") or f.get("size")
        q={"name":name,"id":f.get("id"),"size":size}; rows.append(q)
        if not (url and isinstance(size,int) and 0<size<=120_000_000 and name.lower().endswith((".csv",".zip",".txt",".xlsx"))):continue
        try:
            x,info=fetch(url);q["response"]=info
            if x is None:continue
            assert len(x)==size
            if cd.get("sha256_hash"):assert info["sha256"]==cd["sha256_hash"]
            n="ntt_"+Path(name).name;(out/n).write_bytes(x)
            q.update(status="RECOVERED",local_name=n)
            if zipfile.is_zipfile(io.BytesIO(x)):q["members"]=inspect_zip(x)
            elif name.lower().endswith((".csv",".txt")):q["header"]=x.splitlines()[0].decode("utf-8-sig",errors="replace")[:6000]
        except Exception as e:q["error"]=repr(e)
    return {**a,"status":"CATALOGUE","files":rows}
def safe(f):
    try:return f()
    except Exception as e:return {"status":"SOURCE_STOP","error":repr(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
    fs={k:ex.submit(safe,v) for k,v in [("splot",splot),("ntt",ntt)]}
    result={k:v.result() for k,v in fs.items()}
(out/"receipt.json").write_text(json.dumps(result,indent=2,ensure_ascii=False))
print(json.dumps(result,ensure_ascii=False)[:16000])
