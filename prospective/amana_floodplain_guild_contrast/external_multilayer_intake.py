import requests, hashlib, json, io, zipfile, pathlib, csv, concurrent.futures, urllib.parse, base64, gzip
from xml.etree import ElementTree as ET
OUT=pathlib.Path("external_multilayer");OUT.mkdir(exist_ok=True)
def get(u):
 r=requests.get(u,timeout=20,headers={"User-Agent":"Academic public data verification","Accept":"*/*"});r.raise_for_status()
 if len(r.content)>25*1024*1024:raise ValueError("size cap")
 return r.content
def manifest(u):return json.loads(get(u))
def emit(name,b):
 (OUT/name).write_bytes(b)
 return {"name":name,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest()}
def show(tag,text):
 b=gzip.compress(text.encode("utf8"),mtime=0)
 print(tag+"="+base64.b64encode(b).decode(),flush=True)
def dryad():
 base="https://datadryad.org";d=manifest(base+"/api/v2/datasets/"+urllib.parse.quote("10.5061/dryad.cjsxksn6m",safe=""))
 v=manifest(urllib.parse.urljoin(base,d["_links"]["stash:versions"]["href"]))["_embedded"]["stash:versions"]
 latest=max(v,key=lambda x:x.get("versionNumber",x.get("id",0)))
 f=manifest(urllib.parse.urljoin(base,latest["_links"]["stash:files"]["href"]))["_embedded"]["stash:files"]
 print("BELARUS_MANIFEST="+json.dumps({"version":latest.get("id"),"files":f}),flush=True)
 raw=get(urllib.parse.urljoin(base,latest["_links"]["stash:download"]["href"]))
 with zipfile.ZipFile(io.BytesIO(raw)) as z:
  assert z.testzip() is None
  results=[]
  for item in f:
   n=[k for k in z.namelist() if pathlib.Path(k).name==pathlib.Path(item["path"]).name]
   assert len(n)==1,(item["path"],n)
   b=z.read(n[0]);assert len(b)==item["size"]
   assert hashlib.new(item["digestType"].lower().replace("-",""),b).hexdigest()==item["digest"].lower()
   name="belarus_"+pathlib.Path(item["path"]).name;results.append(emit(name,b))
   if name.lower().endswith((".csv",".tsv",".txt",".r",".md")):
    s=b.decode("utf-8-sig")
    print("BELARUS_SCHEMA="+json.dumps({"name":name,"lines":len(s.splitlines()),"head":s.splitlines()[:3]}),flush=True)
    if len(s)<400000:show("BELARUS_FILE_"+name,s)
  return results
def amana():
 a=manifest("https://api.figshare.com/v2/articles/1466945/versions/1")
 f=next(x for x in a["files"] if x["id"]==2153892)
 b=get(f["downloadUrl"] if "downloadUrl" in f else f["download_url"]);assert hashlib.sha256(b).hexdigest()=="a5ada47665050bf01eb8a915f23169c93d9d90a8ebf584d02140d8427f8c0a4a"
 import openpyxl
 w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
 out=[emit("amana.xlsx",b)]
 for s in w:
  f=io.StringIO();wr=csv.writer(f);wr.writerows(s.values);t=f.getvalue();out.append(emit("amana_"+s.title+".csv",t.encode()));show("AMANA_FILE_"+s.title,t)
 return out
def run(f):
 try:return {"source":f.__name__,"result":f()}
 except Exception as e:return {"source":f.__name__,"error":repr(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as e:r=list(e.map(run,[dryad,amana]))
(OUT/"receipt.json").write_text(json.dumps(r,indent=2))
print("EXTERNAL_INTAKE="+json.dumps(r),flush=True)
