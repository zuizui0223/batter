"""FD11 public source acquisition; receipts only until schema and effort audit."""
import hashlib,json,pathlib,re,zipfile,io
from urllib.parse import urlparse
import requests
root=pathlib.Path("fd11_intake");root.mkdir(exist_ok=True);raw=root/"raw";raw.mkdir(exist_ok=True)
S=requests.Session();S.headers.update({"User-Agent":"vertical-FD-source-audit/1.0 academic reproducibility","Accept-Encoding":"identity"})
R={"stage":"FD11","records":[],"errors":[],"metadata":{}}
def save(): (root/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False))
def get(url,limit=12*1024*1024):
    assert urlparse(url).scheme=="https"
    with S.get(url,timeout=(10,25),stream=True) as r:
        r.raise_for_status();buf=bytearray()
        for c in r.iter_content(65536):
            buf.extend(c)
            if len(buf)>limit:raise ValueError("download size cap")
        return bytes(buf),r.url,r.headers.get("Content-Type","")
def record(source,name,b,url,ct,expected=None):
    if not b or b"<html" in b[:1024].lower() or b"<!doctype html" in b[:1024].lower():raise ValueError("empty or HTML response")
    if name.endswith(".pdf") and not b.startswith(b"%PDF-"):raise ValueError("invalid PDF magic")
    if expected:
        algo,hexv=expected.split(":",1)
        if hashlib.new(algo,b).hexdigest()!=hexv:raise ValueError("published digest mismatch")
    safe=re.sub(r"[^a-zA-Z0-9_.-]","_",pathlib.PurePosixPath(name).name)
    p=raw/(source+"__"+safe)
    if p.exists():raise ValueError("duplicate name")
    p.write_bytes(b)
    R["records"].append({"source":source,"name":name,"file":p.name,"url":url,"content_type":ct,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"md5":hashlib.md5(b).hexdigest(),"expected_digest":expected});save()
def attempt(source,name,url,expected=None):
    try:
        b,u,c=get(url);record(source,name,b,u,c,expected)
    except Exception as e:
        R["errors"].append({"source":source,"name":name,"error":str(e)[:600]});save()
base="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41598-022-05677-y/MediaObjects/"
for name in ["41598_2022_5677_MOESM2_ESM.pdf","41598_2022_5677_MOESM3_ESM.pdf"]:
    attempt("amorim",name,base+name)
try:
    b,u,c=get("https://zenodo.org/api/records/4971653",2*1024*1024)
    z=json.loads(b);R["metadata"]["basset"]={"id":z.get("id"),"title":z.get("metadata",{}).get("title"),"doi":z.get("doi"),"files":z.get("files",[])};save()
    if "arthropod distribution in a tropical rainforest" not in (z.get("metadata",{}).get("title") or "").lower():raise ValueError("record title mismatch")
    for f in z.get("files",[]):
        name=f.get("key","")
        if name not in ["Dryad2015.txt","README_for_Dryad2015.txt"]:continue
        attempt("basset",name,f["links"]["self"],f.get("checksum"))
except Exception as e:
    R["errors"].append({"source":"basset_metadata","error":str(e)[:600]});save()
for name,id,md5 in [("08_diet.csv",38642876,"92663ea6f9ea432e6c446f06676e1728"),("Trait_description.csv",38642897,"7069b8c6dfa842f6a7e8db9f600cb09d")]:
    attempt("eurobatrait",name,"https://api.figshare.com/v2/file/download/"+str(id),"md5:"+md5)
R["status"]="INTAKE_ONLY_SCHEMA_REVIEW_REQUIRED" if R["records"] else "ACCESS_STOP";save()
print(json.dumps({"status":R["status"],"records":R["records"],"errors":R["errors"]},indent=2))
