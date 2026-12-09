import requests, hashlib, json, io, zipfile, pathlib, urllib.parse, gzip, base64
import openpyxl
O=pathlib.Path("resource_access_intake");O.mkdir(exist_ok=True)
base="https://datadryad.org"
def get(u):
 r=requests.get(urllib.parse.urljoin(base,u),timeout=25,headers={"User-Agent":"Academic public data verification","Accept":"*/*"});r.raise_for_status()
 if len(r.content)>30*1024*1024:raise ValueError("size cap")
 return r.content
def obj(u):return json.loads(get(u))
d=obj("/api/v2/datasets/"+urllib.parse.quote("10.5061/dryad.xksn02vr1",safe=""))
v=obj(d["_links"]["stash:versions"]["href"])["_embedded"]["stash:versions"];v=sorted(v,key=lambda x:x.get("versionNumber",0))[-1]
fs=obj(v["_links"]["stash:files"]["href"])["_embedded"]["stash:files"]
print("MANIFEST="+json.dumps(fs),flush=True)
raw=get(v["_links"]["stash:download"]["href"])
receipt=[]
with zipfile.ZipFile(io.BytesIO(raw)) as z:
 assert z.testzip() is None
 for f in fs:
  n=[n for n in z.namelist() if pathlib.Path(n).name==pathlib.Path(f["path"]).name];assert len(n)==1
  b=z.read(n[0]);assert len(b)==f["size"];assert hashlib.new(f["digestType"].lower().replace("-",""),b).hexdigest()==f["digest"].lower()
  name=pathlib.Path(f["path"]).name;(O/name).write_bytes(b)
  a={"name":name,"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b)}
  if name.lower().endswith(".xlsx"):
   w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True);a["sheets"]=[]
   for s in w:
    rows=list(s.values);a["sheets"].append({"sheet":s.title,"rows":len(rows),"cols":s.max_column,"head":rows[:2]})
    # Keep the data as original rows including blanks, no transformations.
    p=json.dumps({"sheet":s.title,"rows":rows},default=str,ensure_ascii=True)
    (O/(s.title.replace("/","_")+".json")).write_text(p)
    if len(p)<500000:print("SHEET_B64="+base64.b64encode(gzip.compress(p.encode(),mtime=0)).decode(),flush=True)
  elif name.lower().endswith((".txt",".md")):a["text"]=b.decode("utf8",errors="replace")[:15000]
  receipt.append(a)
(O/"receipt.json").write_text(json.dumps(receipt,default=str,indent=2))
print("RECEIPT="+json.dumps(receipt,default=str),flush=True)
