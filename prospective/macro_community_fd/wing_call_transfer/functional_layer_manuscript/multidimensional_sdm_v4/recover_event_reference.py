"""MD4C public OSF and article-supplement recovery. Source audit only."""
import sys,json,hashlib,zipfile,io,re,csv
from pathlib import Path
import requests
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
R={"status":"START","sources":{},"detection_calibrated":False}
def get(url,limit=25_000_000):
    with requests.get(url,stream=True,timeout=(12,25)) as q:
        q.raise_for_status();b=bytearray()
        for chunk in q.iter_content(65536):
            b.extend(chunk)
            if len(b)>limit:raise ValueError("size cap")
        return bytes(b)
def listing(url):
    seen=set()
    for i in range(25):
        if not url:return
        if url in seen:raise ValueError("listing loop")
        seen.add(url);j=json.loads(get(url,2_000_000))
        for v in j.get("data",[]):yield v
        url=j.get("links",{}).get("next")
    raise ValueError("page limit")
def norm(name):
    return re.sub(r"[^a-z0-9]","",name.lower())
def examine(name,b,folder):
    dest=out/folder;dest.mkdir(exist_ok=True)
    (dest/name).write_bytes(b)
    d={"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
    if name.lower().endswith(".csv"):
        text=b.decode("utf-8-sig",errors="replace")
        dialect=csv.Sniffer().sniff(text[:5000],delimiters=",;\t")
        rows=list(csv.reader(io.StringIO(text),dialect))
        d.update(header=rows[0],rows=len(rows)-1)
    return d
def save():
    (out/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False)+"\n")
    print("MD4C",json.dumps(R,ensure_ascii=False),flush=True)
s=R["sources"]["OSF"]={"node":"znvry","status":"SOURCE_STOP","files":[],"listing":[],"stops":[]}
targets={"plotscsv","surveyscsv","biosoundstagscsv","analysistechnicalr"}
visited=set()
def walk(url,depth=0):
    if depth>5 or url in visited or len(visited)>=60:return
    visited.add(url)
    for v in listing(url):
        a=v.get("attributes",{});name=a.get("name","")
        s["listing"].append({"name":name,"kind":a.get("kind"),"bytes":a.get("size"),"id":v.get("id")})
        if a.get("kind")=="folder":
            u=v.get("relationships",{}).get("files",{}).get("links",{}).get("related",{}).get("href")
            if u:
                try:walk(u,depth+1)
                except Exception as e:s["stops"].append({"folder":name,"error":str(e)[:300]})
        elif norm(name) in targets:
            try:
                b=get(v["links"]["download"],5_000_000)
                if a.get("size") is not None:assert len(b)==a["size"],"size mismatch"
                hashes=a.get("extra",{}).get("hashes",{}) or {}
                for alg in ["md5","sha256"]:
                    if hashes.get(alg):assert hashlib.new(alg,b).hexdigest()==hashes[alg],"registry digest mismatch"
                e=examine(name,b,"osf");e["registry_hashes"]=hashes;s["files"].append(e)
            except Exception as e:s["stops"].append({"file":name,"error":str(e)[:300]})
try:
    queue=["znvry"];nodes=set()
    while queue and len(nodes)<10:
        node=queue.pop(0)
        if node in nodes:continue
        nodes.add(node)
        try:walk("https://api.osf.io/v2/nodes/"+node+"/files/osfstorage/")
        except Exception as e:s["stops"].append({"node":node,"error":str(e)[:300]})
        if targets<={norm(f["name"]) for f in s["files"]}:break
        try:
            for ch in listing("https://api.osf.io/v2/nodes/"+node+"/children/"):
                if ch.get("id"):queue.append(ch["id"])
        except Exception as e:s["stops"].append({"children":node,"error":str(e)[:300]})
    if s["files"]:s["status"]="INSPECTED" if targets<={norm(f["name"]) for f in s["files"]} else "PARTIAL"
except Exception as e:s["stops"].append(str(e)[:300])
save()
e=R["sources"]["PMC"]={"pmc":"PMC8668732","status":"SOURCE_STOP","files":[]}
try:
    b=get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8668732/supplementaryFiles",25_000_000)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert z.testzip() is None
        e["archive_sha256"]=hashlib.sha256(b).hexdigest()
        e["inventory"]=[{"name":i.filename,"bytes":i.file_size} for i in z.infolist()]
        for i in z.infolist():
            name=Path(i.filename).name
            if re.search(r"ece3.?8356.*(?:\.csv|\.r)$",name,re.I) and i.file_size<=2_000_000:
                e["files"].append(examine(name,z.read(i),"pmc"))
    if e["files"]:e["status"]="INSPECTED"
except Exception as ex:e["stop"]=str(ex)[:500]
R["status"]="INTAKE_COMPLETE";save()
