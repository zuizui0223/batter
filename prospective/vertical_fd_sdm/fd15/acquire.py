"""Bounded acquisition of public diet / environmental insect tables."""
import requests,hashlib,json,pathlib,urllib.parse
p=pathlib.Path("fd15_intake");p.mkdir(exist_ok=True)
s=requests.Session();s.headers.update({"Accept-Encoding":"identity","User-Agent":"vertical-FD-source-audit/1.0 academic research"})
R={"stage":"FD15","records":[],"errors":[],"metadata":{}}
def save(): (p/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False))
def get(url,cap=8*1024*1024):
    if urllib.parse.urlparse(url).scheme!="https":raise ValueError("HTTPS required")
    with s.get(url,timeout=(8,20),stream=True) as r:
        r.raise_for_status();b=bytearray()
        for c in r.iter_content(65536):
            b.extend(c)
            if len(b)>cap:raise ValueError("size cap")
        return bytes(b)
def record(name,b,f):
    if not b.startswith(b"PK"):raise ValueError("not XLSX")
    d=f.get("content_details",{});h=d.get("sha256_hash") or f.get("sha256_hash")
    n=d.get("size") or f.get("size")
    if n is not None and isinstance(n,(int,float)) and int(n)!=len(b):raise ValueError("size mismatch")
    v=hashlib.sha256(b).hexdigest()
    if h and v.lower()!=h.lower():raise ValueError("SHA256 mismatch")
    (p/name).write_bytes(b);R["records"].append({"name":name,"bytes":len(b),"sha256":v,"catalog_sha256":h,"file_id":f.get("id")});save()
try:
    u="https://data.mendeley.com/public-api/datasets/cygrwppdj7/files?folder_id=root&version=1"
    data=json.loads(get(u,2*1024*1024))
    fs=data if isinstance(data,list) else data.get("files",data.get("results",[]))
    R["metadata"]["mendeley"]=[{"filename":f.get("filename") or f.get("name"),"id":f.get("id"),"content_details":{k:v for k,v in f.get("content_details",{}).items() if k in ("size","sha256_hash","content_type")}} for f in fs];save()
    for name in ["Bat_Diet_Data.xlsx","Environmental_Insect.xlsx"]:
        try:
            f=next(x for x in fs if (x.get("filename") or x.get("name"))==name)
            u=f.get("content_details",{}).get("download_url") or f.get("download_url")
            if not u:raise ValueError("no public catalog download link")
            record(name,get(u),f)
        except Exception as e:R["errors"].append({"source":name,"error":str(e).split("?")[0][:300]});save()
except Exception as e:R["errors"].append({"source":"mendeley_metadata","error":str(e).split("?")[0][:300]});save()
try:
    z=json.loads(get("https://zenodo.org/api/records/13481980",2*1024*1024))
    R["metadata"]["vesterinen"]={"title":z.get("metadata",{}).get("title"),"doi":z.get("doi"),"files":[{"name":f.get("key"),"size":f.get("size"),"checksum":f.get("checksum")} for f in z.get("files",[])]}
except Exception as e:R["errors"].append({"source":"vesterinen_metadata","error":str(e)[:300]})
R["status"]="SOURCE_BYTES_SCHEMA_REVIEW" if R["records"] else "SOURCE_ACCESS_STOP"
save();print(json.dumps(R,indent=2))
