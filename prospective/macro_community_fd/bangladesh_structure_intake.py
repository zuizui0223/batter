"""Official Dryad source admission; no ecological fit."""
from pathlib import Path
import urllib.request,urllib.parse,urllib.error,hashlib,io,json,zipfile,csv,re
from collections import Counter
BASE="https://datadryad.org"
DOI="10.5061/dryad.gf1vhhn42"
OUT=Path("bangladesh_structure_intake")
OUT.mkdir(exist_ok=True)
o={"status":"START","doi":DOI,"requests":{}}
def sha(x):return hashlib.sha256(x).hexdigest()
def get(k,u,cap):
    x={"url":u};o["requests"][k]=x
    try:
        with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"Academic public-data verification","Accept":"*/*"}),timeout=60) as r:
            b=r.read(cap+1);assert len(b)<=cap
            x.update(http=r.status,bytes=len(b),sha256=sha(b));return b
    except urllib.error.HTTPError as e:
        x["http"]=e.code;return b""
def obj(k,u):
    b=get(k,u,3*1024**2)
    return json.loads(b) if b else {}
def href(j,k):
    u=j.get("_links",{}).get(k,{}).get("href","")
    return urllib.parse.urljoin(BASE,u) if u else ""
def main():
    m=obj("metadata",BASE+"/api/v2/datasets/doi%3A"+urllib.parse.quote(DOI,safe=""))
    if not m:o["status"]="METADATA_ACCESS_STOP";return
    o["metadata"]={k:m.get(k) for k in ["title","identifier","publicationDate","license","versionNumber"]}
    u=href(m,"stash:versions");assert u.startswith(BASE+"/api/")
    v=obj("versions",u).get("_embedded",{}).get("stash:versions",[])
    v=[x for x in v if x.get("versionNumber") is not None and x.get("publicationDate")]
    assert v
    p=max(v,key=lambda x:int(x["versionNumber"]));vid=p.get("id")
    if not vid:vid=int(re.search(r"/versions/(\d+)",href(p,"self")).group(1))
    o["version"]={"id":vid,"number":p["versionNumber"],"date":p["publicationDate"]}
    u=href(p,"stash:files") or BASE+f"/api/v2/versions/{vid}/files"
    assert u.startswith(BASE+"/api/")
    j=obj("manifest",u);ff=j.get("_embedded",{}).get("stash:files",[])
    if not ff:o["status"]="MANIFEST_ACCESS_STOP";return
    assert len(ff)==int(j.get("total",len(ff))) and len({x["path"] for x in ff})==len(ff)
    o["manifest"]=[{k:x.get(k) for k in ["path","size","digest","digestType"]} for x in ff]
    assert sum(int(x["size"]) for x in ff)<=100*1024**2
    u=href(p,"stash:download") or BASE+f"/api/v2/versions/{vid}/download"
    assert u.startswith(BASE+"/api/")
    b=get("archive",u,80*1024**2)
    if not zipfile.is_zipfile(io.BytesIO(b)):o["status"]="ARCHIVE_ACCESS_STOP";return
    desired={"Vegetation_structures.csv","bat_morphometrics.csv","harp_trap_bat_counts.csv","mist_nets_bat_counts.csv","README.md"}
    o["members"]={};o["tables"]={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        zz=[x for x in z.infolist() if not x.is_dir()]
        assert len(zz)==len(ff) and sum(x.file_size for x in zz)<=100*1024**2 and z.testzip() is None
        manifest={Path(x["path"]).name:x for x in ff};assert len(manifest)==len(ff)
        assert {Path(x.filename).name for x in zz}==set(manifest)
        assert desired<=set(manifest)
        for x in zz:
            k=Path(x.filename).name;s=manifest[k];data=z.read(x)
            alg=str(s["digestType"]).lower().replace("-","")
            assert len(data)==int(s["size"]) and alg in ("md5","sha256") and hashlib.new(alg,data).hexdigest()==str(s["digest"]).lower()
            o["members"][k]={"bytes":len(data),"sha256":sha(data),"official_digest_verified":True}
            if k not in desired:continue
            assert len(data)<1024**2
            (OUT/k).write_bytes(data)
            if not k.endswith(".csv"):continue
            it=csv.DictReader(io.StringIO(data.decode("utf-8-sig")));rows=list(it)
            assert not any(None in r for r in rows)
            o["tables"][k]={"columns":it.fieldnames,"rows":len(rows),"missing_or_NA":{c:sum(str(r[c]).strip().lower() in ("","na","null","none") for r in rows) for c in it.fieldnames}}
            if k=="Vegetation_structures.csv":
                for c in ["Habitat","Site","Trap_type"]:
                    if c in it.fieldnames:o["tables"][k][c]=dict(Counter(r[c] for r in rows))
    o["status"]="COMPLETE_SOURCE_INTAKE_NO_HEIGHT_FIT"
try:main()
except Exception as e:o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240]
finally:
    (OUT/"receipt.json").write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("BANGLADESH_SOURCE",json.dumps(o,allow_nan=False),flush=True)
