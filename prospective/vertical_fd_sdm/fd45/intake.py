"""FD45A bounded public source intake and provenance census, no biological model."""
import pathlib,io,json,hashlib,re,urllib.parse,zipfile,concurrent.futures
import requests,pandas as pd,numpy as np
from bs4 import BeautifulSoup
O=pathlib.Path("fd45a_out");O.mkdir(exist_ok=True)
R={"status":"START","http":[],"candidates":[],"files":[],"schemas":[],"discovery":[]}
HEAD={"User-Agent":"FD45 ecological reproducibility public-data audit","Accept":"*/*"}
def save():
 (O/"receipt.json").write_text(json.dumps(R,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
def get(url,tag,cap=20_000_000,params=None):
 d={"tag":tag,"url":url}
 try:
  if not url.startswith("https://"):d["stop"]="non-HTTPS";return None,d
  with requests.get(url,params=params,headers=HEAD,timeout=(12,30),stream=True) as r:
   d.update(http=r.status_code,host=urllib.parse.urlparse(r.url).hostname,content_type=r.headers.get("Content-Type"),content_length=r.headers.get("Content-Length"))
   if r.status_code in (401,403,429):d["stop"]="access/rate restriction";return None,d
   if not r.ok:return None,d
   n=0;b=[];h=hashlib.sha256()
   for c in r.iter_content(65536):
    n+=len(c)
    if n>cap:d["stop"]="bounded size cap";return None,d
    b.append(c);h.update(c)
   data=b"".join(b);d.update(bytes=n,sha256=h.hexdigest())
   return data,d
 except Exception as e:d["error"]=type(e).__name__;return None,d
 finally:R["http"].append(d);save()
def jget(url,tag,params=None):
 b,_=get(url,tag,cap=5_000_000,params=params)
 try:return json.loads(b) if b else {}
 except (ValueError,UnicodeError):return {}
def href(x):
 if isinstance(x,dict):return x.get("href")
 return x if isinstance(x,str) else None
def absurl(base,p):
 return urllib.parse.urljoin(base,p) if isinstance(p,str) else None
def examine(data,name,src):
 d={"source":src,"name":name,"bytes":len(data),"sha256":hashlib.sha256(data).hexdigest()}
 if name.lower().endswith(".xlsx"):
  if not data.startswith(b"PK"):d["stop"]="not XLSX";R["files"].append(d);return
  try:
   with zipfile.ZipFile(io.BytesIO(data)) as z:assert z.testzip() is None
   x=pd.ExcelFile(io.BytesIO(data))
   for sheet in x.sheet_names:
    df=pd.read_excel(x,sheet_name=sheet)
    rows={"source":src,"file":name,"sheet":sheet,"rows":len(df),"columns":[str(c) for c in df],"nonmissing":{str(c):int(df[c].notna().sum()) for c in df},"distinct":{str(c):int(df[c].nunique()) for c in df}}
    cat={};num={}
    for c in df:
     cc=str(c).lower()
     if re.search(r"strat|height|guild|forager|layer|forest.?type|season|period|habitat",cc) and not re.search(r"site|station|coord|person|location|plot.?id|observer",cc) and df[c].nunique()<=30:
      cat[str(c)]={str(k):int(v) for k,v in df[c].value_counts(dropna=False).items()}
     if re.search(r"height|cover|activity|minute|duration|effort|count|vegetation|distance|hetero|rotor|clutter|hour|number",cc) and not re.search(r"site|station|coord|id|person|location|lat|lon",cc):
      v=pd.to_numeric(df[c],errors="coerce");v=v[np.isfinite(v)]
      if len(v):num[str(c)]={"n":len(v),"zero":int((v==0).sum()),"min":float(v.min()),"max":float(v.max()),"median":float(v.median()),"sum":float(v.sum())}
    rows["categories"]=cat;rows["numeric"]=num;R["schemas"].append(rows)
  except Exception as e:d["stop"]="XLSX parse "+type(e).__name__;R["files"].append(d);return
 elif name.lower().endswith((".txt",".md",".rmd")):
  try:
   txt=data.decode("utf-8",errors="replace")
   if "<html" in txt[:500].lower():d["stop"]="HTML not source text";R["files"].append(d);return
   d["lines"]=len(txt.splitlines())
   if name.lower().startswith("readme"):
    # Source method/dictionary, bounded; no verbatim reproduction in final.
    d["method_excerpt"]=txt[:6500]
   else:
    d["schema_hints"]=[l[:250] for l in txt.splitlines() if re.search(r"read_excel|read.csv|stratum|strata|height|activity|heterogeneity|sampling.point|forest",l,re.I)][:40]
  except Exception as e:d["stop"]="text parse "+type(e).__name__;R["files"].append(d);return
 else:d["stop"]="not an admitted tabular/document type";R["files"].append(d);return
 folder=O/src;folder.mkdir(exist_ok=True);p=folder/pathlib.Path(name).name;p.write_bytes(data);d["stored"]=str(p.relative_to(O));R["files"].append(d);save()
# Official Dryad file links. Use documented public API; if API returns 401/403, no alternate bypass.
base="https://datadryad.org"
doi="10.5061/dryad.m0cfxpp66";api=base+"/api/v2/datasets/"+urllib.parse.quote("doi:"+doi,safe="")
ds=jget(api,"ellerbrok_dataset")
R["ellerbrok_metadata"]={k:ds.get(k) for k in ["identifier","title","id","publicationDate","lastModificationDate","license","versionNumber","_links"]}
vs=href(ds.get("_links",{}).get("stash:versions"))
if not vs and ds:vs=api+"/versions"
versions=jget(absurl(base,vs),"ellerbrok_versions") if vs else {}
vv=versions.get("_embedded",{}).get("stash:versions",[])
if isinstance(vv,list) and vv:
 v=max(vv,key=lambda x:x.get("versionNumber",0))
 R["ellerbrok_version"]={k:v.get(k) for k in ["versionNumber","id","publicationDate","_links"]}
 fl=href(v.get("_links",{}).get("stash:files"))
 if not fl and v.get("id") is not None:fl="/api/v2/versions/"+str(v["id"])+"/files"
 ff=jget(absurl(base,fl),"ellerbrok_files") if fl else {}
 items=ff.get("_embedded",{}).get("stash:files",[])
 R["ellerbrok_files"]=[{k:f.get(k) for k in ["id","path","size","mimeType","digest","digestType","_links"]} for f in items]
 # A publicly linked browser file URL may be used if explicitly supplied in landing page before access denial.
 landing,_=get(base+"/dataset/doi%3A10.5061%2Fdryad.m0cfxpp66","ellerbrok_public_landing",cap=2_000_000)
 links={}
 if landing:
  soup=BeautifulSoup(landing,"html.parser")
  for a in soup.find_all("a",href=True):
   h=absurl(base,a["href"]);text=a.get_text(" ",strip=True)
   if "/download" in h.lower() or "file_stream" in h.lower():
    for f in items:
     nm=str(f.get("path",""))
     if nm and nm.lower() in text.lower():links[nm]=h
 R["ellerbrok_public_named_links"]=links
 wanted={"Bat_Activity_Analysis.Rmd","edge_space_foragers.xlsx","narrow_space_foragers.xlsx","open_space_foragers.xlsx","README.txt"}
 R["ellerbrok_expected_match"]=sorted(set(str(f.get("path")) for f in items)&wanted)
 for f in items:
  nm=str(f.get("path",""))
  if nm not in wanted:continue
  u=links.get(nm) or absurl(base,href(f.get("_links",{}).get("stash:download")))
  if not u:
   R["files"].append({"source":"ellerbrok","name":nm,"stop":"no advertised download link"});continue
  data,rec=get(u,"ellerbrok_"+nm)
  if data is None:
   R["files"].append({"source":"ellerbrok","name":nm,"stop":rec.get("stop",rec.get("error","HTTP failure")),"http":rec.get("http")})
   if rec.get("http") in [401,403,429]:
    R["ellerbrok_stop"]="official file access restriction; no retry/alternate route"
    break
   continue
  if f.get("size") is not None and len(data)!=int(f["size"]):
   R["files"].append({"source":"ellerbrok","name":nm,"stop":"catalog byte count mismatch"});continue
  dg=f.get("digest")
  if isinstance(dg,str) and len(dg) in [32,40,64]:
   algo={32:"md5",40:"sha1",64:"sha256"}[len(dg)]
   if hashlib.new(algo,data).hexdigest()!=dg.lower():
    R["files"].append({"source":"ellerbrok","name":nm,"stop":"catalog digest mismatch"});continue
  examine(data,nm,"ellerbrok")
else:R["ellerbrok_stop"]="no exact version metadata"
save()
# Independent Kenya full text supplement inventory through official Europe PMC endpoint.
# XML only; do not download unknown PDF/figure bytes or bypass restricted articles.
from xml.etree import ElementTree as ET
b,rec=get("https://www.ebi.ac.uk/europepmc/webservices/rest/MED/","kenya_placeholder_disabled",cap=1) if False else (None,{})
b,rec=get("https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10452385/fullTextXML","kenya_xml",cap=4_000_000)
if b:
 try:
  xml=ET.fromstring(b)
  def tx(e):return " ".join("".join(e.itertext()).split())
  supp=[]
  for el in xml.iter():
   if el.tag.split("}")[-1] in ["supplementary-material","media"]:
    link=el.get("{http://www.w3.org/1999/xlink}href")
    text0=tx(el)[:500]
    if link or text0:supp.append({"id":el.get("id"),"link":link,"caption":text0})
  R["kenya_supplements"]=supp[:80]
  R["kenya_tables"]=[{"id":t.get("id"),"caption":tx(t.find("caption"))[:400] if t.find("caption") is not None else None} for t in xml.findall(".//table-wrap")]
  R["kenya_data_notes"]=[tx(s)[:1000] for s in xml.findall(".//sec") if "data availability" in tx(s.find("title")).lower() if s.find("title") is not None][:5]
 except Exception as ex:R["kenya_parse_error"]=type(ex).__name__
# Australian full archive is conditional: metadata only; no unauthorized download.
aus=jget("https://api.datacite.org/dois/10.25903/egg3-gm34","inkster_metadata")
a=aus.get("data",{}).get("attributes",{})
R["inkster_metadata"]={k:a.get(k) for k in ["doi","titles","url","publicationYear","rightsList","relatedIdentifiers","descriptions"]}
R["inkster_decision"]="Full archive conditional per ARDC; public TERN subset requires separate metadata admission, elevation is not detector height."
# Catalogue discovery, no outcome-based source selection or guessing file links.
queries=["bat canopy understory","bat vertical stratification","bat acoustic detector height","bat canopy mist net"]
seen=set()
for query in queries:
 # DataCite's query is metadata relevance; retain at most 25 results/query.
 a=jget("https://api.datacite.org/dois","datacite_search",{"query":query,"page[size]":25,"sort":"-publicationYear"})
 for hit in a.get("data",[]):
  v=hit.get("attributes",{});doi=str(v.get("doi","")).lower();title="; ".join(str(t.get("title","")) for t in v.get("titles",[]))
  des=" ".join(str(t.get("description","")) for t in v.get("descriptions",[]))
  if not doi or doi in seen or not re.search(r"\bbats?\b|chiroptera|echolocation",title+" "+des,re.I):continue
  seen.add(doi)
  R["discovery"].append({"provider":"DataCite","query":query,"doi":doi,"title":title[:260],"year":v.get("publicationYear"),"url":v.get("url"),"resource_type":v.get("types",{}).get("resourceTypeGeneral"),"height_context":bool(re.search(r"canopy|stratification|detector height|above ground|understorey|understory",des+" "+title,re.I)),"description_excerpt":des[:500]})
 # Zenodo search (public API, published datasets). Query terms not exact match.
 a=jget("https://zenodo.org/api/records","zenodo_search",{"q":query,"size":20,"type":"dataset"})
 for hit in a.get("hits",{}).get("hits",[]):
  v=hit.get("metadata",{});doi=str(v.get("doi","")).lower();title=str(v.get("title",""));des=BeautifulSoup(str(v.get("description","")),"html.parser").get_text(" ",strip=True)
  if not doi or doi in seen or not re.search(r"\bbats?\b|chiroptera|echolocation",title+" "+des,re.I):continue
  seen.add(doi)
  R["discovery"].append({"provider":"Zenodo","query":query,"doi":doi,"title":title[:260],"year":v.get("publication_date"),"url":hit.get("links",{}).get("html"),"resource_type":v.get("resource_type"),"height_context":bool(re.search(r"canopy|stratification|detector height|above ground|understorey|understory",des+" "+title,re.I)),"description_excerpt":des[:500],"file_names":[f.get("key") for f in hit.get("files",[])][:20]})
 save()
# Explicitly distinguish metadata hits and downloaded records.
R["status"]="SOURCE_INTAKE_COMPLETE_NO_FIT"
R["downloaded_guild_workbooks"]=sum(x.get("stored","").endswith(".xlsx") for x in R["files"])
R["species_height_calibration_admitted"]=False
R["limits"]="No new species height fit; guild data not species data. Candidate archive independence not fully certified. Metadata discovery not an exhaustive systematic review."
save()
# Keep full catalog in artifact; concise log receipt.
print("FD45A_RESULT "+json.dumps({k:v for k,v in R.items() if k not in ["discovery"]}|{"discovery_count":len(R["discovery"]),"discovery_candidates":[{k:v for k,v in a.items() if k!="description_excerpt"} for a in R["discovery"] if a.get("height_context")][:35]},ensure_ascii=False,allow_nan=False),flush=True)
