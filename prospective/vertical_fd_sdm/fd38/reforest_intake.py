"""FD38C source discovery for official numerical woodland structure raster."""
import io,re,json,hashlib,urllib.parse,pathlib
import requests
from bs4 import BeautifulSoup
O=pathlib.Path("fd38c_out");O.mkdir(exist_ok=True);R={"status":"START","http":[],"catalogs":[],"links":[],"arcgis_items":[]}
S=requests.Session();S.headers["User-Agent"]="FD38C public woodland data reproducibility"
GUID="ad7deaab-c5e9-4f6b-ba48-a59236988fea"
ID="7ac16040-f61f-4ace-9c07-22945e6d0292"
def save():
 (O/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False)+"\n")
def get(url,tag,params=None,cap=7_000_000):
 d={"tag":tag,"url":url,"params":params}
 try:
  with S.get(url,params=params,timeout=(10,22),stream=True) as r:
   d.update(http=r.status_code,content_type=r.headers.get("Content-Type"),final_url=r.url)
   if not r.ok:return None
   chunks=[];n=0
   for c in r.iter_content(65536):
    n+=len(c)
    if n>cap:d["stop"]="metadata size cap";return None
    chunks.append(c)
   b=b"".join(chunks);d.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest());return b
 except Exception as e:d["error"]=type(e).__name__;return None
 finally:R["http"].append(d);save()
def js(url,tag,params=None):
 b=get(url,tag,params)
 try:return json.loads(b) if b else {}
 except Exception:return {}
def add(n,u,src):
 if isinstance(u,str) and u.startswith("https://"):
  a={"name":str(n)[:240],"url":u,"source":src}
  if a not in R["links"]:R["links"].append(a)
for base in ["https://ckan.publishing.service.gov.uk/api/3/action/package_show","https://www.data.gov.uk/api/3/action/package_show"]:
 a=js(base,"ckan",{"id":"woodland-structure-in-england"})
 if a.get("success"):
  p=a["result"]
  if "woodland structure" not in str(p.get("title","")).lower():continue
  R["catalogs"].append({k:p.get(k) for k in ["id","title","license_title","metadata_modified","notes"]})
  for r in p.get("resources",[]):add(r.get("name"),r.get("url"),"CKAN")
  break
# Official Defra portal and any explicit raster download links in public HTML/embedded JSON.
b=get("https://environment.data.gov.uk/dataset/"+GUID,"defra")
if b:
 soup=BeautifulSoup(b,"html.parser")
 for a in soup.find_all("a",href=True):add(a.get_text(" ",strip=True),urllib.parse.urljoin("https://environment.data.gov.uk",a["href"]),"defra")
 for u in re.findall(r'https://[^<>"\s]+',b.decode("utf-8",errors="replace").replace("&amp;","&").replace("\\/","/")):
  s=urllib.parse.unquote(u).lower()
  if any(k in s for k in [".tif",".zip","imageserver","refor","woodland_structure","foliage_height","canopy_gap"]):add("",u.rstrip("),;"),"defra embedded")
queries=['title:"Woodland Structure In England" AND access:public','title:"Foliage Height Diversity" AND access:public','title:"Canopy Gap Fraction" AND access:public','title:"Canopy Height 90th" AND access:public','title:ReForeSt AND access:public']
seen=set()
for q in queries:
 a=js("https://www.arcgis.com/sharing/rest/search","arcgis_search",{"q":q,"f":"json","num":40})
 for i in a.get("results",[]):
  title=str(i.get("title",""));desc=str(i.get("description",""))+" "+str(i.get("snippet",""));owner=str(i.get("owner",""))
  # Explicit official provenance; archive other candidate titles without using them.
  ok=bool(re.search(r"forestry|forestresearch|forestrycommission",owner,re.I) or (re.search(r"Forestry Commission|Forest Research|ReForeSt",desc,re.I) and re.search(r"England|NFI|National LiDAR",desc,re.I)))
  key=i.get("id")
  if key in seen:continue
  seen.add(key)
  row={k:i.get(k) for k in ["id","title","owner","type","url","size","access","licenseInfo"]};row["official_candidate"]=ok
  if ok:
   meta=js("https://www.arcgis.com/sharing/rest/content/items/"+key,"arcgis_item",{"f":"json"})
   row["description"]=str(meta.get("description",""))[:5000];row["metadata"]={k:meta.get(k) for k in ["typeKeywords","accessInformation","licenseInfo","extent","url","size"]}
   u=meta.get("url") or i.get("url")
   if isinstance(u,str) and u.startswith("https://"):
    add(title,u,"arcgis_item")
    if re.search(r"ImageServer|MapServer|FeatureServer",u,re.I):
     serv=js(u,"service_metadata",{"f":"pjson"})
     row["service"]={k:serv.get(k) for k in ["name","description","serviceDescription","capabilities","pixelSizeX","pixelSizeY","pixelType","bandCount","noDataValue","extent","spatialReference","rasterFunctionInfos","allowRasterFunction","maxImageHeight","maxImageWidth","layers","tables","supportedImageFormatTypes"]}
    else:
     # Official item data may contain direct distribution links or layer references.
     dat=js("https://www.arcgis.com/sharing/rest/content/items/"+key+"/data","arcgis_item_data",{"f":"json"})
     def visit(x):
      if isinstance(x,dict):
       for k,v in x.items():
        if isinstance(v,str) and v.startswith("https://") and re.search(r"\.tif|\.zip|ImageServer|MapServer|FeatureServer|download",v,re.I):add(k,v,"arcgis_item_data")
        elif isinstance(v,(dict,list)):visit(v)
      elif isinstance(x,list):
       for v in x:visit(v)
     visit(dat)
  R["arcgis_items"].append(row)
# Head metadata of actual explicitly discovered source raster URLs only.
for x in R["links"]:
 u=x["url"]
 if not re.search(r"\.tiff?(?:$|\?)|\.zip(?:$|\?)",urllib.parse.unquote(u),re.I):continue
 if not re.search(r"canopy|foliage|woodland|refor|lidar",urllib.parse.unquote(u+" "+x["name"]),re.I):continue
 try:
  r=S.head(u,allow_redirects=True,timeout=15);x["head"]={k:r.headers.get(k) for k in ["Content-Length","Content-Type","Accept-Ranges","ETag"]}|{"http":r.status_code}
 except Exception as e:x["head"]={"error":type(e).__name__}
R["status"]="SOURCE_DISCOVERY_COMPLETE_NO_NUMERIC_FIT";save()
# compact exact public routes, official items only.
print("FD38C_RESULT "+json.dumps(R,ensure_ascii=False),flush=True)
