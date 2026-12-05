"""FD38D follow official item and bounded numerical raster source intake."""
import pathlib,io,json,re,hashlib,requests,urllib.parse,zipfile
from bs4 import BeautifulSoup
O=pathlib.Path("fd38d_out");O.mkdir(exist_ok=True)
R={"status":"START","requests":[],"links":[]}
S=requests.Session();S.headers["User-Agent"]="FD38D public woodland data reproducibility"
ID="d6f291297c8e47ea8420d0dc54aa7911"
item="https://www.arcgis.com/sharing/rest/content/items/"+ID
hub="https://data-forestry.opendata.arcgis.com/documents/"+ID+"/about"
def save(): (O/"receipt.json").write_text(json.dumps(R,indent=2,ensure_ascii=False)+"\n")
def get(url,tag,cap=8_000_000,params=None):
 d={"tag":tag,"url":url}
 try:
  with S.get(url,params=params,timeout=(10,25),stream=True) as r:
   d.update(http=r.status_code,final_url=r.url,content_type=r.headers.get("Content-Type"),length=r.headers.get("Content-Length"))
   if not r.ok:return None
   n=0;chunks=[]
   for c in r.iter_content(65536):
    n+=len(c)
    if n>cap:d["stop"]="size cap";return None
    chunks.append(c)
   b=b"".join(chunks);d.update(bytes=len(b),sha256=hashlib.sha256(b).hexdigest());return b
 except Exception as e:d["error"]=type(e).__name__;return None
 finally:R["requests"].append(d);save()
def link(s,via):
 if not isinstance(s,str):return
 s=urllib.parse.urljoin(hub,s);t=urllib.parse.unquote(s).lower()
 if not s.startswith("https://"):return
 if any(k in t for k in [".zip",".tif","/download","imageserver","/data","blob.core.windows.net","s3.amazonaws.com","s3-eu","forestry.gov.uk"]):
  a={"url":s,"via":via}
  if a not in R["links"]:R["links"].append(a)
def html(b,via):
 if not b:return
 s=b.decode("utf8",errors="replace").replace("&amp;","&").replace("\\/","/")
 soup=BeautifulSoup(s,"html.parser")
 for a in soup.find_all(href=True):link(a["href"],via)
 for x in re.findall(r'https://[^<>"\s]+',s):link(x.rstrip("),;"),via)
def visit(x,via):
 if isinstance(x,dict):
  for k,v in x.items():
   if isinstance(v,str):
    if v.startswith("https://"):link(v,via+":"+str(k))
    if "<a " in v:html(v.encode(),via+":"+str(k))
   else:visit(v,via)
 elif isinstance(x,list):
  for y in x:visit(y,via)
b=get(item,"official_item",params={"f":"json"});m={}
if b:
 try:m=json.loads(b)
 except ValueError:pass
R["item"]={k:m.get(k) for k in ["id","title","type","owner","access","url","size","typeKeywords","name","description","licenseInfo","accessInformation","extent"]}
if m.get("id")==ID and m.get("access")=="public":
 visit(m,"item")
 # ArcGIS documents/files use the documented item's /data endpoint.
 # Retrieve only small metadata/text; stop large transfer at cap, then inspect header.
 b=get(item+"/data","official_item_data",cap=4_000_000)
 if b:
  try:visit(json.loads(b),"item_data")
  except ValueError:
   if b.startswith(b"PK\x03\x04"):
    with zipfile.ZipFile(io.BytesIO(b)) as z:R["small_zip_inventory"]=[{"name":i.filename,"size":i.file_size} for i in z.infolist()]
   elif b.lstrip().startswith(b"<"):html(b,"item_data_html")
   else:R["data_prefix"]=b[:80].hex()
 link(item+"/data","official_public_item_data")
else:R["item_stop"]="exact public item not confirmed"
html(get(hub,"official_hub_page"),"hub")
# Also inspect official public resource list, which may contain data links.
b=get(item+"/resources","official_item_resources",params={"f":"json"})
if b:
 try:
  q=json.loads(b);R["resources"]=q
  # Resources API returns names: use only documented official resource endpoints for named files.
  for r in q.get("resources",[]):
   n=r.get("resource")
   if isinstance(n,str) and re.search(r"\.zip$|\.tif$|\.json$|\.html$",n,re.I):
    u=item+"/resources/"+urllib.parse.quote(n,safe="/");link(u,"item_resources")
 except ValueError:pass
# Only check bounded number of plausible actual distribution URLs; do not expose signed tokens.
for a in R["links"][:25]:
 u=a["url"]
 if not re.search(r"\.zip(?:$|\?)|\.tiff?(?:$|\?)|/data(?:$|\?)|download",urllib.parse.unquote(u),re.I):continue
 try:
  r=S.head(u,allow_redirects=True,timeout=15);a["head"]={"http":r.status_code,"length":r.headers.get("Content-Length"),"content_type":r.headers.get("Content-Type"),"accept_ranges":r.headers.get("Accept-Ranges"),"etag":r.headers.get("ETag"),"content_disposition":r.headers.get("Content-Disposition")}
 except Exception as e:a["head"]={"error":type(e).__name__}
R["status"]="EXACT_OFFICIAL_ROUTE_AUDITED";save()
print("FD38D_RESULT "+json.dumps(R,ensure_ascii=False),flush=True)
