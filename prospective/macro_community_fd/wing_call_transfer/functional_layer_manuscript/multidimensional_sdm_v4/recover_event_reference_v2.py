"""Inspect the v2 public OSF archive; recover exact observation-table names only."""
import requests,sys,json,hashlib,re
from pathlib import Path
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
r={"node":"zhp3w","files":[],"listing":[],"stops":[],"status":"SOURCE_STOP"}
targets={"plotscsv","surveyscsv","biosoundstagscsv","thermaldetectionscsv","analysistechnicalr"}
seen=set()
def get(u,limit=3_000_000):
    with requests.get(u,stream=True,timeout=(8,15)) as q:
        q.raise_for_status();b=bytearray()
        for x in q.iter_content(65536):
            b.extend(x)
            if len(b)>limit:raise ValueError("size cap")
        return bytes(b)
def listing(u):
    for i in range(15):
        if not u:return
        j=json.loads(get(u))
        yield from j.get("data",[])
        u=j.get("links",{}).get("next")
    raise ValueError("page cap")
def walk(u,depth=0):
    if not u or u in seen or depth>5 or len(seen)>35:return
    seen.add(u)
    try:
        for v in listing(u):
            a=v.get("attributes",{});name=a.get("name","")
            r["listing"].append({"name":name,"kind":a.get("kind"),"size":a.get("size")})
            if a.get("kind")=="folder":
                walk(v.get("relationships",{}).get("files",{}).get("links",{}).get("related",{}).get("href"),depth+1)
            elif re.sub(r"[^a-z0-9]","",name.lower()) in targets:
                try:
                    b=get(v["links"]["download"])
                    if a.get("size") is not None:assert len(b)==a["size"]
                    hashes=a.get("extra",{}).get("hashes",{}) or {}
                    for alg in ["md5","sha256"]:
                        if hashes.get(alg):assert hashlib.new(alg,b).hexdigest()==hashes[alg]
                    (out/name).write_bytes(b);r["files"].append({"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"registry_hashes":hashes})
                except Exception as ex:r["stops"].append({"file":name,"error":str(ex)[:300]})
    except Exception as ex:r["stops"].append({"url":u,"error":str(ex)[:300]})
walk("https://api.osf.io/v2/nodes/zhp3w/files/osfstorage/")
r["status"]="INSPECTED" if r["files"] else "SOURCE_STOP"
(out/"receipt.json").write_text(json.dumps(r,indent=2,ensure_ascii=False)+"\n")
print(json.dumps(r,ensure_ascii=False))
