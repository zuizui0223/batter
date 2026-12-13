import requests,json,re,hashlib,io,zipfile
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urljoin
import pandas as pd,openpyxl
out=Path("output");out.mkdir(exist_ok=True)
rec={"attempts":[],"datasets":{},"files":[],"zenodo":[]}
def get(url,cap=9_000_000,params=None):
    try:
        with requests.get(url,params=params,timeout=(8,20),stream=True) as r:
            a={"url":r.url,"status":r.status_code};rec["attempts"].append(a)
            if r.status_code!=200:return None
            b=bytearray()
            for c in r.iter_content(65536):
                b.extend(c)
                if len(b)>cap:a["stop"]="size cap";return None
            a["bytes"]=len(b);return bytes(b)
    except requests.RequestException as e:
        rec["attempts"].append({"url":url,"error":str(e)[:150]});return None
def js(url,params=None):
    b=get(url,3_000_000,params)
    if b is None:return None
    try:return json.loads(b)
    except Exception:rec["attempts"][-1]["stop"]="non-JSON";return None
def walk(x):
    if isinstance(x,dict):
        yield x
        for z in x.values():yield from walk(z)
    elif isinstance(x,list):
        for z in x:yield from walk(z)
class P(HTMLParser):
    def __init__(self):
        super().__init__();self.src=[];self.scripts=[];self.current=None
    def handle_starttag(self,tag,attrs):
        if tag=="script":
            a=dict(attrs)
            if a.get("src"):self.src.append(a["src"])
            else:self.current=[]
    def handle_endtag(self,tag):
        if tag=="script" and self.current is not None:
            self.scripts.append("".join(self.current));self.current=None
    def handle_data(self,data):
        if self.current is not None:self.current.append(data)
def extract_json(txt):
    a=[]
    try:a.append(json.loads(txt))
    except Exception:pass
    for m in re.finditer(r'(?:window\.)?(?:__INITIAL_STATE__|__PRELOADED_STATE__|__NEXT_DATA__|__APOLLO_STATE__|initialState)\s*=\s*',txt):
        try:x,_=json.JSONDecoder().raw_decode(txt[m.end():].lstrip());a.append(x)
        except Exception:pass
    return a
def process(id,version):
    base="https://data.mendeley.com/public-api/datasets/"+id;page="https://data.mendeley.com/datasets/"+id+"/"+str(version)
    ds={"id":id,"version":version,"metadata":{},"folders":[],"manifest":[]}
    rec["datasets"][id]=ds
    h=get(page,3_000_000);objects=[]
    if h:
        p=P();p.feed(h.decode("utf8",errors="replace"))
        ds["html_sha256"]=hashlib.sha256(h).hexdigest();ds["scripts"]=p.src
        for sc in p.scripts:objects+=extract_json(sc)
        ds["embedded_count"]=len(objects)
        # Read actual page-linked scripts only for endpoint literals. No third-party code execution.
        links=[urljoin(page,s) for s in p.src if re.search(r'(?i)\.(js)(\?|$)',s) and re.search(r'(?i)dataset|main|bundle|app|index',s)]
        for url in links[:4]:
            b=get(url,5_000_000)
            if b:
                t=b.decode("utf8",errors="replace")
                snippets=[]
                for m in re.finditer(r'folder_id|parent_id|/folders|/public-api/datasets|/snapshot',t):
                    snippet=t[max(0,m.start()-90):m.end()+120]
                    if snippet not in snippets:snippets.append(snippet)
                    if len(snippets)>=24:break
                ds.setdefault("endpoint_snippets",[]).append({"url":url,"snippets":snippets})
    for endpoint,params in [(base,{"version":version}),(base+"/snapshot",{"version":version}),(base+"/files",{"version":version})]:
        x=js(endpoint,params)
        ds["metadata"][endpoint]={"type":type(x).__name__,"keys":list(x)[:30] if isinstance(x,dict) else None,"length":len(x) if isinstance(x,(dict,list)) else None}
        if x is not None:objects.append(x)
    # Only IDs from visible public metadata, no speculative folder names.
    seen=set();folders={};manifest={}
    def scan(x):
        for z in walk(x):
            if "id" in z and "filename" in z and isinstance(z.get("content_details"),dict):
                manifest[z["id"]]=z
            if "id" in z and "name" in z and ("parent_id" in z or "parentId" in z) and "content_details" not in z:
                folders[z["id"]]=z
    for x in objects:scan(x)
    for i in range(2):
        for fid,z in list(folders.items()):
            if fid in seen:continue
            seen.add(fid);name=str(z.get("name",""))
            if re.search(r'(?i)diet|feces|wav|audio|birdcall|dna',name):continue
            x=js(base+"/files",{"folder_id":fid,"version":version})
            if x is not None:scan(x)
    ds["folders"]=[{"id":f,"name":z.get("name"),"parent":z.get("parent_id",z.get("parentId"))} for f,z in folders.items()]
    total=0
    for fid,z in manifest.items():
        n=z["filename"];c=z["content_details"];size=c.get("size",z.get("size"));h=c.get("sha256_hash");u=c.get("download_url")
        ds["manifest"].append({"name":n,"id":fid,"folder_id":z.get("folder_id"),"size":size,"sha256":h})
        if not isinstance(size,(int,float)) or not 0<size<=8_000_000 or total+size>30_000_000 or not u:continue
        if not re.search(r'(?i)\.(xlsx|xlsm|csv|tsv|mat|txt|md|m|r|zip)$',n) or re.search(r'(?i)diet|feces|wings_repository|dna|audio|wav',n):continue
        raw=get(u)
        if raw is None:continue
        sha=hashlib.sha256(raw).hexdigest()
        q={"dataset":id,"version":version,"name":n,"size":len(raw),"sha256":sha,"expected":h};rec["files"].append(q)
        if len(raw)!=size or (h and sha!=h):q["stop"]="checksum or size mismatch";continue
        p=out/id/fid/Path(n).name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(raw);total+=len(raw)
        try:
            if n.lower().endswith((".xlsx",".xlsm")):
                w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
                q["sheets"]=[{"name":s.title,"rows":s.max_row,"cols":s.max_column,"header":[str(x)[:100] if x is not None else None for x in next(s.values)]} for s in w]
            elif n.lower().endswith(".csv"):
                d=pd.read_csv(io.BytesIO(raw),sep=None,engine="python");q.update(rows=len(d),columns=d.columns.tolist(),nonmissing=d.notna().sum().to_dict())
            elif n.lower().endswith(".mat"):
                from scipy.io import whosmat
                q["variables"]=whosmat(io.BytesIO(raw))
            elif n.lower().endswith(".zip"):
                with zipfile.ZipFile(io.BytesIO(raw)) as zz:
                    assert zz.testzip() is None;q["members"]=[{"name":x.filename,"size":x.file_size} for x in zz.infolist()][:100]
            else:
                l=raw.decode("utf8",errors="replace").splitlines()
                q["relevant_lines"]=[x[:250] for x in l if re.search(r'(?i)success|attack|duration|altitude|readtable|read.csv|read_excel|forag|bout',x)][:50]
        except Exception as e:q["error"]=str(e)[:200]
for id,version in [("smx7n93syw",1),("9gnxdgxm95",4)]:process(id,version)
for n in [13442477,13442476]:
    j=js("https://zenodo.org/api/records/"+str(n))
    if isinstance(j,dict):rec["zenodo"].append({"id":n,"doi":j.get("doi"),"title":j.get("metadata",{}).get("title"),"type":j.get("metadata",{}).get("resource_type"),"files":[{"key":f["key"],"size":f.get("size")} for f in j.get("files",[])]})
(out/"receipt.json").write_text(json.dumps(rec,indent=2,default=str)+"\n")
for k,v in rec["datasets"].items():print("G33B_DATASET="+json.dumps(v,separators=(",",":"),default=str),flush=True)
for f in rec["files"]:print("G33B_FILE="+json.dumps(f,separators=(",",":"),default=str),flush=True)
print("G33B_ATTEMPTS="+json.dumps({"attempts":rec["attempts"],"zenodo":rec["zenodo"]},separators=(",",":"),default=str),flush=True)
