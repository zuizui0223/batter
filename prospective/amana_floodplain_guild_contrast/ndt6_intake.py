import requests, hashlib, json, io, zipfile, pathlib, concurrent.futures, urllib.parse
import openpyxl
R=pathlib.Path("ndt6");R.mkdir(exist_ok=True)
CAP=30*1024*1024
def get(u):
    with requests.get(u,timeout=35,stream=True,headers={"User-Agent":"Academic public data audit","Accept":"*/*"}) as r:
        r.raise_for_status()
        data=bytearray()
        for c in r.iter_content(65536):
            data.extend(c)
            if len(data)>CAP:raise ValueError("size cap")
        return bytes(data)
def obj(u):return json.loads(get(u))
def save(p,b):
    (R/p).write_bytes(b)
    d={"name":p,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
    if p.lower().endswith(".xlsx"):
        with zipfile.ZipFile(io.BytesIO(b)) as z:assert z.testzip() is None
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        d["sheets"]=[{"name":s.title,"rows":s.max_row,"cols":s.max_column,"first_rows":[[str(x)[:200] if x is not None else None for x in row[:65]] for row in s.iter_rows(min_row=1,max_row=min(5,s.max_row),values_only=True)]} for s in w]
    elif p.lower().endswith((".csv",".txt",".tsv")):d["first_rows"]=b.decode("utf8",errors="replace").splitlines()[:5]
    return d
def dryad():
    base="https://datadryad.org"
    d=obj(base+"/api/v2/datasets/doi%3A10.5061%2Fdryad.9rb48c5")
    v=obj(base+d["_links"]["stash:versions"]["href"])["_embedded"]["stash:versions"]
    assert len(v)==1
    f=obj(base+v[0]["_links"]["stash:files"]["href"])["_embedded"]["stash:files"]
    assert len(f)==1 and f[0]["path"]=="Bats_Ducke_data_metadata.xlsx"
    item=f[0];url=base+v[0]["_links"]["stash:download"]["href"]
    raw=get(url)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        assert z.testzip() is None
        n=[n for n in z.namelist() if pathlib.Path(n).name==item["path"]];assert len(n)==1
        b=z.read(n[0])
    assert len(b)==item["size"] and hashlib.new(item["digestType"].lower().replace("-",""),b).hexdigest()==item["digest"].lower()
    return {"source":"Ducke","manifest":item,"version":v[0].get("id"),"file":save("Ducke.xlsx",b)}
def figshare():
    a=obj("https://api.figshare.com/v2/articles/11316560")
    files=[]
    for i,f in enumerate(a["files"]):
        b=get(f["downloadUrl"] if "downloadUrl" in f else f["download_url"])
        assert len(b)==f["size"]
        assert hashlib.md5(b).hexdigest()==f["computed_md5"]
        files.append(save("Egypt_"+pathlib.Path(f["name"]).name,b))
    return {"source":"Figshare","manifest":a["files"],"files":files}
def mendeley():
    # Public dataset listing. No account/authentication or alternate guessed file identifiers.
    u="https://data.mendeley.com/public-api/datasets/brrpng6gzy/files?folder_id=root&version=1"
    a=obj(u)
    (R/"mendeley_manifest.json").write_text(json.dumps(a,indent=2))
    files=[]
    for f in a if isinstance(a,list) else a.get("files",[]):
        n=f.get("filename",f.get("name",""));c=f.get("content_details",{})
        url=c.get("download_url")
        if not url or not n or not n.lower().endswith((".xlsx",".csv",".txt",".tsv")):continue
        b=get(url)
        if c.get("size") is not None:assert len(b)==int(c["size"])
        d=save("Israel_"+pathlib.Path(n).name,b)
        d["source_digest"]=c.get("sha256_hash")
        if d["source_digest"]:assert d["sha256"]==d["source_digest"]
        files.append(d)
    return {"source":"Mendeley","manifest":a,"files":files}
def run(f):
    try:return f()
    except Exception as e:return {"source":f.__name__,"error":str(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as e:r=list(e.map(run,[dryad,figshare,mendeley]))
(R/"intake.json").write_text(json.dumps(r,indent=2,ensure_ascii=False))
print("NDT6_INTAKE="+json.dumps(r,ensure_ascii=False)[:60000],flush=True)
