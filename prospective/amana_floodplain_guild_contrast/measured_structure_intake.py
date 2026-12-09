import requests, hashlib, json, io, zipfile, pathlib, concurrent.futures, urllib.parse, csv, re, gzip, base64, xml.etree.ElementTree as ET
import pandas as pd
import openpyxl
O=pathlib.Path("measured_structure_intake");O.mkdir(exist_ok=True)
CAP=80*1024*1024
def get(u,timeout=35,cap=CAP):
 with requests.get(u,timeout=timeout,stream=True,headers={"User-Agent":"Academic public data verification","Accept":"*/*"}) as r:
  r.raise_for_status();b=bytearray()
  for c in r.iter_content(65536):
   b.extend(c)
   if len(b)>cap:raise ValueError("size cap")
  return bytes(b)
def obj(u):return json.loads(get(u))
def emit(n,b):
 p=O/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
 return {"name":n,"size":len(b),"sha256":hashlib.sha256(b).hexdigest()}
def summarize_df(d):
 out={"rows":len(d),"columns":list(map(str,d.columns)),"keys":{}}
 for k in d.columns:
  s=d[k];v={"nunique":int(s.nunique()),"nonmissing":int(s.notna().sum()),"dtype":str(s.dtype)}
  # Exclude coordinates, dates and local raw identifiers from log unless public study codes, and never output full locations.
  if re.search(r"transect|foresttype|strat|height|layer|habitat|plot|site|camp|station|distance|effort|veget|clutter|lidar|pavd|lad|lai|gap|year",str(k),re.I):
   if pd.api.types.is_numeric_dtype(s) and len(s.dropna()):v["min"]=float(s.min());v["max"]=float(s.max())
   elif s.nunique()<=30:v["values"]=[str(x)[:100] for x in s.dropna().unique()]
  out["keys"][str(k)]=v
 return out
def inspect(name,b):
 d=emit(name,b);low=name.lower()
 try:
  if low.endswith((".csv",".tsv",".txt")):
   if low.endswith(".txt") and ("readme" in low or "read_me" in low):d["text"]=b.decode("utf8",errors="replace")[:10000]
   elif low.endswith(".csv") or low.endswith(".tsv"):
    frame=pd.read_csv(io.BytesIO(b),sep="\t" if low.endswith(".tsv") else ",",low_memory=False)
    d["schema"]=summarize_df(frame)
  elif low.endswith((".xlsx",".xlsm")):
   w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
   d["sheets"]=[{"sheet":s.title,"rows":s.max_row,"cols":s.max_column,"header":[str(x)[:100] for x in next(s.values)]} for s in w]
  elif low.endswith(".docx"):
   with zipfile.ZipFile(io.BytesIO(b)) as z:
    assert z.testzip() is None
    root=ET.fromstring(z.read("word/document.xml"));ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    d["paragraphs"]=["".join(t.text or "" for t in p.findall(".//w:t",ns)) for p in root.findall(".//w:body/w:p",ns)][:80]
    d["tables"]=[[["".join(t.text or "" for t in c.findall(".//w:t",ns)) for c in row.findall("w:tc",ns)] for row in tbl.findall("w:tr",ns)[:7]] for tbl in root.findall(".//w:tbl",ns)]
  elif low.endswith(".zip"):
   with zipfile.ZipFile(io.BytesIO(b)) as z:
    assert z.testzip() is None;d["members"]=[{"name":f.filename,"size":f.file_size} for f in z.infolist()]
    d["tables"]=[]
    for f in z.infolist():
     if f.file_size<15*1024*1024 and f.filename.lower().endswith((".csv",".tsv",".xlsx",".docx",".txt")):
      d["tables"].append(inspect("unpacked/"+pathlib.Path(f.filename).name,z.read(f)))
 except Exception as e:d["inspect_error"]=repr(e)
 return d
def dryad():
 base="https://datadryad.org";d=obj(base+"/api/v2/datasets/"+urllib.parse.quote("10.5061/dryad.0vt4b8h2d",safe=""))
 v=obj(urllib.parse.urljoin(base,d["_links"]["stash:versions"]["href"]))["_embedded"]["stash:versions"];v=sorted(v,key=lambda x:x.get("versionNumber",0))[-1]
 files=obj(urllib.parse.urljoin(base,v["_links"]["stash:files"]["href"]))["_embedded"]["stash:files"]
 print("YOH_MANIFEST="+json.dumps(files),flush=True)
 raw=get(urllib.parse.urljoin(base,v["_links"]["stash:download"]["href"]))
 with zipfile.ZipFile(io.BytesIO(raw)) as z:
  assert z.testzip() is None;results=[]
  for f in files:
   names=[k for k in z.namelist() if pathlib.Path(k).name==pathlib.Path(f["path"]).name];assert len(names)==1
   b=z.read(names[0]);assert len(b)==f["size"];assert hashlib.new(f["digestType"].lower().replace("-",""),b).hexdigest()==f["digest"].lower()
   results.append(inspect("yoh/"+pathlib.Path(f["path"]).name,b))
 return results
def zenodo():
 a=obj("https://zenodo.org/api/records/3241782")
 fs=a["files"];print("ALMEIDA_MANIFEST="+json.dumps(fs),flush=True);out=[]
 for f in fs:
  if f["size"]>CAP:out.append({"name":f["key"],"status":"size cap","size":f["size"]});continue
  b=get(f["links"]["self"]);assert len(b)==f["size"];alg,v=f["checksum"].split(":",1);assert hashlib.new(alg,b).hexdigest()==v
  out.append(inspect("almeida/"+pathlib.Path(f["key"]).name,b))
 return out
def belarus():
 raw=get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8668798/supplementaryFiles",cap=35*1024*1024)
 with zipfile.ZipFile(io.BytesIO(raw)) as z:
  assert z.testzip() is None;out=[{"members":z.namelist()}]
  for f in z.infolist():
   if f.filename.lower().endswith((".docx",".xlsx",".txt",".csv")) and f.file_size<10*1024*1024:out.append(inspect("belarus/"+pathlib.Path(f.filename).name,z.read(f)))
 return out
def hermans():
 a=obj("https://dataverse.nl/api/datasets/:persistentId/?persistentId=doi:10.34894/CHW0HB")
 v=a["data"]["latestVersion"];return {"title":[f for f in v["metadataBlocks"]["citation"]["fields"] if f["typeName"]=="title"],"files":[{"name":f["dataFile"]["filename"],"size":f["dataFile"]["filesize"],"restricted":f.get("restricted"),"id":f["dataFile"]["id"]} for f in v["files"]]}
def run(fn):
 try:return {"source":fn.__name__,"result":fn()}
 except Exception as e:return {"source":fn.__name__,"error":repr(e)}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:out=list(ex.map(run,[dryad,zenodo,belarus,hermans]))
(O/"receipt.json").write_text(json.dumps(out,indent=2,ensure_ascii=False))
# Print source schemas and compact text; no raw geolocations.
print("MEASURED_STRUCTURE_RECEIPT="+json.dumps(out,ensure_ascii=False),flush=True)
