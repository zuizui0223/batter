"""FD38A official public survey data intake. No biological model."""
import json,hashlib,pathlib,io,re,sys,urllib.parse,xml.etree.ElementTree as ET
import requests,pandas as pd,numpy as np
from bs4 import BeautifulSoup
from pypdf import PdfReader
O=pathlib.Path("fd38a_out");O.mkdir(exist_ok=True);R={"status":"INTAKE","http":[],"resources":[],"files":[],"schemas":[]}
S=requests.Session();S.headers["User-Agent"]="FD38 public ecological data reproducibility audit"
GUID="6a90bace-9fab-459e-9493-4d0117b82c76"
TITLE="National Woodland Bat Survey - Verified Bat Activity"
ATTR="© Forestry Commission & Bat Conservation Trust copyright and/or database right 2026. All rights reserved."
R["attribution"]=ATTR
def save():
 (O/"receipt.json").write_text(json.dumps(R,ensure_ascii=False,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
def get(url,tag,cap=12_000_000):
 d={"tag":tag,"url":url}
 try:
  if not url.startswith("https://"):d["stop"]="not HTTPS";return None
  with S.get(url,stream=True,timeout=(12,22)) as r:
   d.update(http=r.status_code,final_host=urllib.parse.urlparse(r.url).hostname,content_type=r.headers.get("Content-Type"))
   if not r.ok:return None
   n=0;buf=[]
   for x in r.iter_content(65536):
    n+=len(x)
    if n>cap:d["stop"]="size limit";return None
    buf.append(x)
   b=b"".join(buf);d.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
   return b
 except Exception as e:d["error"]=type(e).__name__;return None
 finally:R["http"].append(d);save()
def parse(b):
 try:return json.loads(b) if b else None
 except (ValueError,UnicodeError):return None
def classify(name,url):
 s=urllib.parse.unquote(name+" "+url).lower()
 if "national woodland bat survey data 2021-24.csv" in s or ("woodland bat" in s and "2021" in s and ".csv" in s):return "csv"
 if "evidence pack" in s and ("bat" in s or ".pdf" in s):return "evidence"
 if "limitations" in s and ("ncea" in s or ".pdf" in s):return "limitations"
 if "nfi methods" in s:return "methods"
 return None
links={}
def add(name,url,via):
 if not isinstance(url,str) or not url.startswith("https://"):return
 k=classify(str(name),url)
 R["resources"].append(dict(name=str(name)[:240],url=url,via=via,kind=k))
 if k and k not in links:links[k]=url
def inspect_page(url,tag):
 b=get(url,tag)
 if not b:return
 try:
  soup=BeautifulSoup(b,"html.parser")
  for a in soup.find_all("a",href=True):
   h=urllib.parse.urljoin(url,a["href"]);label=a.get_text(" ",strip=True)
   add(label,h,tag)
  # Extract official embedded public JSON/XML distribution URLs, never fabricate endpoints.
  t=b.decode("utf-8",errors="replace").replace("&amp;","&").replace("\\/","/")
  for h in re.findall(r'https://[^<>"\s]+',t):
   h=h.rstrip("),;")
   if classify("",h):add("",h,tag+"_embedded")
 except Exception as e:R.setdefault("warnings",[]).append(tag+" "+type(e).__name__)
for root in ["https://ckan.publishing.service.gov.uk/api/3/action/package_show?id=","https://www.data.gov.uk/api/3/action/package_show?id="]:
 b=get(root+"national-woodland-bat-survey-verified-bat-activity","ckan_package")
 obj=parse(b)
 if obj and obj.get("success"):
  p=obj.get("result",{});title=str(p.get("title",""))
  if "national woodland bat survey" not in title.lower() or "verified" not in title.lower():continue
  R["catalog"]={"title":title,"id":p.get("id"),"license":p.get("license_title"),"metadata_modified":p.get("metadata_modified")}
  for r in p.get("resources",[]):add(r.get("name",""),r.get("url",""),"CKAN")
  if "csv" in links and "evidence" in links:break
if not {"csv","evidence"}<=set(links):
 inspect_page("https://ckan.publishing.service.gov.uk/dataset/national-woodland-bat-survey-verified-bat-activity","official_ckan_page")
if not {"csv","evidence"}<=set(links):
 inspect_page("https://www.data.gov.uk/dataset/5aab3da3-6074-48cc-9828-fa51d9972ee7/national-woodland-bat-survey-verified-bat-activity","official_catalog")
if not {"csv","evidence"}<=set(links):
 inspect_page("https://environment.data.gov.uk/dataset/"+GUID,"official_defra_page")
if not {"csv","evidence"}<=set(links):
 # ArcGIS is an official linked distribution platform, search exact title only.
 u="https://www.arcgis.com/sharing/rest/search?"+urllib.parse.urlencode({"q":'title:"National Woodland Bat Survey" AND access:public',"f":"json","num":50})
 a=parse(get(u,"arcgis_catalog"))
 R["arcgis_candidates"]=[{k:v.get(k) for k in ["id","title","owner","type","url","access","description"] if k!="description"} for v in (a or {}).get("results",[])]
# Do not use portal page or JSON as if CSV/PDF.
R["selected_links"]=links
for kind,cap in [("csv",40_000_000),("evidence",30_000_000),("limitations",30_000_000)]:
 if kind not in links:continue
 b=get(links[kind],kind,cap)
 if not b:continue
 name="NWBS_data.csv" if kind=="csv" else kind+".pdf"
 d={"kind":kind,"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"url":links[kind]}
 if kind=="csv":
  if b.lstrip().startswith((b"<",b"{",b"[")):d["stop"]="not CSV bytes";R["files"].append(d);continue
  try:
   df=pd.read_csv(io.BytesIO(b),low_memory=False);assert len(df)>0 and len(df.columns)>1
   R["schemas"].append({"kind":"csv","rows":len(df),"columns":list(df.columns),"nonmissing":{str(c):int(df[c].notna().sum()) for c in df},"distinct":{str(c):int(df[c].nunique()) for c in df}})
   # Only aggregate label and year counts; no coordinate/plot/person value output.
   cat={}
   numeric={}
   for c in df:
    s=str(c);lower=s.lower()
    if re.search(r"species|taxon|year|survey.method|validation|verified|status|unit|recorder",lower) and not re.search(r"site|id|name of|person|volunteer|observer|email|url|serial|location|coord",lower) and df[c].nunique()<=100:
     cat[s]={str(k):int(v) for k,v in df[c].value_counts(dropna=False).items()}
    if re.search(r"activity|effort|hours|nights|duration|richness|count|area|grid.size|width|height|cover|structure",lower) and not re.search(r"coord|latitude|longitude|east|north|site.?id",lower):
     v=pd.to_numeric(df[c],errors="coerce");v=v[np.isfinite(v)]
     if len(v):numeric[s]={"n":len(v),"zeros":int((v==0).sum()),"min":float(v.min()),"max":float(v.max()),"median":float(v.median())}
   R["csv_categories"]=cat;R["csv_numeric"]=numeric
  except Exception as e:d["stop"]="CSV parse "+type(e).__name__;R["files"].append(d);continue
 else:
  if not b.startswith(b"%PDF"):d["stop"]="not PDF";R["files"].append(d);continue
  try:
   reader=PdfReader(io.BytesIO(b));d["pages"]=len(reader.pages)
   # extract only small keyword windows for admission; retain full public pack in artifact.
   notes=[]
   for i,page in enumerate(reader.pages):
    tx=page.extract_text() or "";ln=[s.strip() for s in tx.splitlines() if s.strip()]
    for j,s in enumerate(ln):
     if re.search(r"deloca[lt]|de.local|data dictionary|grid square|survey effort|not recommended|species diversity|species richness|non.detect|absence|activity index|data limitations|bounding|sensitive species",s,re.I):
      notes.append({"page":i+1,"text":" ".join(ln[max(0,j-1):j+3])[:380]})
   R[kind+"_notes"]=notes[:100]
  except Exception as e:d["stop"]="PDF parse "+type(e).__name__;R["files"].append(d);continue
 (O/name).write_bytes(b);d["stored"]=name;R["files"].append(d);save()
# A second nationwide candidate only metadata, no data download or scores.
u="https://publish.data.ca.gov/api/3/action/package_show?id=acoustic-bat-survey-terrestrial-species-stressor-monitoring-ds28251"
x=parse(get(u,"cdfw_secondary_catalog"))
if x and x.get("success"):
 a=x.get("result",{});R["secondary_cdfw"]={"title":a.get("title"),"id":a.get("id"),"resources":[{"name":r.get("name"),"format":r.get("format"),"url":r.get("url")} for r in a.get("resources",[])]}
R["status"]="SOURCE_SCHEMA_READY_NO_FIT" if any(a.get("stored")=="NWBS_data.csv" for a in R["files"]) else "SOURCE_ACCESS_STOP"
save()
# compact logs; full PDF excerpt/metadata receipts retained in artifact.
print("FD38A_RESULT "+json.dumps({k:v for k,v in R.items() if not k.endswith("_notes") and k!="resources"}|{"resources_count":len(R["resources"]),"notes_count":{k:len(v) for k,v in R.items() if k.endswith("_notes")}},ensure_ascii=False,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
