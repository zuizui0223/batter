"""MD4G optical wing geometry original data intake, no fit."""
import requests,sys,json,hashlib
from pathlib import Path
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
r={"node":"qma57","status":"SOURCE_STOP","listing":[],"files":[],"stops":[],"comparative_calibration":False}
seen=set();budget=50_000_000;used=0;ns=set()
extensions={".csv",".tsv",".txt",".xlsx",".xls",".mat",".m",".r",".py",".zip",".json",".npz",".npy"}
def get(u,limit):
    with requests.get(u,stream=True,timeout=(8,18)) as q:
        q.raise_for_status();b=bytearray()
        for x in q.iter_content(65536):
            b.extend(x)
            if len(b)>limit:raise ValueError("byte cap")
        return bytes(b)
def listing(u):
    for _ in range(30):
        if not u:return
        j=json.loads(get(u,2_000_000));yield from j.get("data",[])
        u=j.get("links",{}).get("next")
    raise ValueError("page cap")
def walk(u,prefix="",depth=0):
    global used
    if not u or u in seen or depth>6 or len(seen)>=80:return
    seen.add(u)
    try:
        for v in listing(u):
            a=v.get("attributes",{});name=a.get("name","");kind=a.get("kind")
            path=prefix+name
            r["listing"].append({"path":path,"kind":kind,"size":a.get("size"),"id":v.get("id")})
            if kind=="folder":
                walk(v.get("relationships",{}).get("files",{}).get("links",{}).get("related",{}).get("href"),path+"/",depth+1)
            elif Path(name).suffix.lower() in extensions:
                try:
                    n=a.get("size");assert isinstance(n,int) and 0<n<=15_000_000 and used+n<=budget,"size or budget stop"
                    b=get(v["links"]["download"],min(15_000_000,budget-used))
                    assert len(b)==n,"size mismatch"
                    hashes=a.get("extra",{}).get("hashes",{}) or {}
                    for alg in ["md5","sha256"]:
                        if hashes.get(alg):assert hashlib.new(alg,b).hexdigest()==hashes[alg],"registry mismatch"
                    parts=Path(path).parts;assert all(x not in ("..","/") for x in parts)
                    dest=out/"source"/path;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(b)
                    used+=len(b)
                    r["files"].append({"path":path,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"registry_hashes":hashes})
                except Exception as e:r["stops"].append({"path":path,"error":str(e)[:300]})
    except Exception as e:r["stops"].append({"listing":u,"error":str(e)[:300]})
queue=["qma57"]
while queue and len(ns)<8:
    node=queue.pop(0)
    if node in ns:continue
    ns.add(node)
    walk("https://api.osf.io/v2/nodes/"+node+"/files/osfstorage/",node+"/")
    try:
        for v in listing("https://api.osf.io/v2/nodes/"+node+"/children/"):
            if v.get("id"):queue.append(v["id"])
    except Exception as e:r["stops"].append({"children":node,"error":str(e)[:300]})
r["status"]="SOURCE_FILES_OBTAINED_SCHEMA_PENDING" if r["files"] else "SOURCE_STOP"
r["total_bytes"]=used
(out/"receipt.json").write_text(json.dumps(r,indent=2,ensure_ascii=False)+"\n")
print(json.dumps(r,ensure_ascii=False),flush=True)
