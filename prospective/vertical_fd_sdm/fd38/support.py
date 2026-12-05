"""FD38B: public footprint and verified-label support; no biological score."""
import pathlib,io,hashlib,zipfile,json,re,sys,urllib.parse
import numpy as np,pandas as pd,requests
from pypdf import PdfReader
from bs4 import BeautifulSoup
from shapely.geometry import Polygon,box
from pyproj import Transformer
O=pathlib.Path("fd38b_out");O.mkdir(exist_ok=True)
R={"status":"START","checks":0,"limits":"Public bounding polygons only; no reverse location inference, no FD/activity model."}
I=pathlib.Path(sys.argv[1])
def req(a,m):
 if not np.all(a):raise AssertionError(m)
 R["checks"]+=int(np.asarray(a).size)
def sha(b):return hashlib.sha256(b).hexdigest()
def archive(n,h,member,memberhash=None):
 p=I/n;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==h,"zip "+n)
 with zipfile.ZipFile(p) as z:
  req(z.testzip() is None,"CRC");a=[s for s in z.namelist() if s==member or s.endswith("/"+member)];req(len(a)==1,"member "+member);b=z.read(a[0]);req(memberhash is None or sha(b)==memberhash,"member SHA "+member);return b
def arr(b,keys):
 with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k] for k in keys}
def finish():
 (O/"receipt.json").write_text(json.dumps(R,ensure_ascii=False,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
 print("FD38B_RESULT "+json.dumps(R,ensure_ascii=False,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)),flush=True)
a="ef0b4c80d54e013a3055d3ef220a145738283b45101eeaa5ce455f30bbd3b7a2"
csv=archive("nwbs.zip",a,"NWBS_data.csv","8556647d60d288a3e98a872afd9a5623f5c6a0d09fae84388e81b2fb47b61bd7")
pdf=archive("nwbs.zip",a,"evidence.pdf","7d24f15b1e4cbae840e393c28fdfeaa784f765074942f7490cd7db528f824c8c")
p=PdfReader(io.BytesIO(pdf));req(len(p.pages)==31,"PDF pages")
# Local extraction of exact sections for analyst review. No entire PDF reproduced in logs.
pages=[pg.extract_text() or "" for pg in p.pages]
for i,t in enumerate(pages):
 if re.search(r"delocation|delocalisation|data dictionary|limitations of acoustic|use of survey data|survey effort",t,re.I):
  print("FD38B_PDF_PAGE",i+1,flush=True)
R["evidence_page_topics"]=[{"page":i+1,"hits":[s for s in ["delocation","delocalisation","data dictionary","limitations of acoustic","use of survey data","survey effort"] if s in t.lower()]} for i,t in enumerate(pages) if any(s in t.lower() for s in ["delocation","delocalisation","data dictionary","limitations of acoustic","use of survey data","survey effort"])]
# Extract a compact page-specific review transcript, not raw personal/site rows.
for i,t in enumerate(pages):
 if i>=2 and re.search(r"delocation|delocalisation|data dictionary|limitations of acoustic|survey effort|use of survey data|species evenness|species diversity",t,re.I):
  s=re.sub(r"\s+"," ",t).strip();print("FD38B_METHODS_PAGE",i+1,s[:5000],flush=True)
# The public limitations link is a landing page, discover actual PDF resource from the official HTML.
url="https://environment.data.gov.uk/natural-capital-ecosystem-assessment/search/5d4b2584-53b2-49f7-b96a-a7d9252e439a"
S=requests.Session();S.headers["User-Agent"]="FD38 public data admission audit"
lim=[]
def add(x):
 if not isinstance(x,str):return
 x=urllib.parse.urljoin(url,x);s=urllib.parse.unquote(x).lower()
 if x.startswith("https://environment.data.gov.uk/") and ("limitations" in s or "ard%20" in x.lower()) and ".pdf" in s:lim.append(x)
try:
 rr=S.get(url,timeout=20);R["limitations_landing_http"]=rr.status_code
 if rr.ok:
  soup=BeautifulSoup(rr.content,"html.parser")
  for x in soup.find_all(href=True):add(x["href"])
  for x in soup.find_all("button"):
   for k,v in x.attrs.items():
    if isinstance(v,str):add(v)
  t=rr.text.replace("&amp;","&").replace("\\/","/")
  for x in re.findall(r'https?://[^<>"\s]+',t):add(x.rstrip("),;"))
  # Inspect embedded Next JSON public distribution fields, no guessed data IDs.
  R["limitations_public_candidates"]=list(dict.fromkeys(lim))[:10]
  for u in list(dict.fromkeys(lim))[:3]:
   q=S.get(u,timeout=22)
   if q.ok and q.content.startswith(b"%PDF") and len(q.content)<30_000_000:
    b=q.content;d=PdfReader(io.BytesIO(b));R["limitations_document"]={"url":u,"sha256":sha(b),"bytes":len(b),"pages":len(d.pages)}
    (O/"limitations.pdf").write_bytes(b)
    for j,pg in enumerate(d.pages):
     print("FD38B_LIMITATIONS_PAGE",j+1,re.sub(r"\s+"," ",pg.extract_text() or "")[:3000],flush=True)
    break
except Exception as e:R["limitations_access_error"]=type(e).__name__
d=pd.read_csv(io.BytesIO(csv),low_memory=False);req(len(d)==1813 and d.occurrenceID.is_unique,"raw census")
R["labels"]={str(k):int(v) for k,v in d.scientificName.value_counts().items()}
R["SRS"]=d.SRS.unique().tolist();R["quantity_type"]=d.organismQuantityType.unique().tolist();R["protocol_labels"]=d.samplingProtocol.unique().tolist()
R["date_raw_examples"]=sorted(d.startDate.astype(str).unique())[:4]+sorted(d.endDate.astype(str).unique())[-4:]
# Parse both date conventions explicitly; choose only unique format matching valid 2021-24 years.
dt={}
for col0 in ["startDate","endDate"]:
 s=d[col0].astype(str);t=pd.to_datetime(s,format="mixed",dayfirst=True,errors="coerce")
 req(t.notna().all() and t.dt.year.between(2021,2024).all(),"date support "+col0);dt[col0]=t
req((dt["endDate"]>=dt["startDate"]).all(),"date order")
d["year"]=dt["startDate"].dt.year;d["duration_days"]=(dt["endDate"]-dt["startDate"]).dt.days+1
bx=["boundingBox_SW_x_coordinate","boundingBox_SW_y_coordinate","boundingBox_NE_x_coordinate","boundingBox_NE_y_coordinate"]
unit=["siteNumber","locationID","startDate","endDate"]
d["activity"]=pd.to_numeric(d.organismQuantity,errors="coerce");d["effort"]=pd.to_numeric(d.monitoringPointNights,errors="coerce")
R["activity"]={"finite":int(np.isfinite(d.activity).sum()),"positive":int((d.activity>0).sum()),"zero":int((d.activity==0).sum()),"negative":int((d.activity<0).sum())}
R["keys"]={"siteNumber":int(d.siteNumber.nunique()),"locationID":int(d.locationID.nunique()),"site_location_date_units":len(d[unit].drop_duplicates()),"site_to_location_max":int(d.groupby("siteNumber").locationID.nunique().max()),"location_to_sites_max":int(d.groupby("locationID").siteNumber.nunique().max()),"duplicate_unit_taxon":int(d.duplicated(unit+["scientificName"]).sum()),"taxonID_to_name_max":int(d.groupby("taxonID").scientificName.nunique().max()),"name_to_taxonID_max":int(d.groupby("scientificName").taxonID.nunique().max())}
cons=bx+["effort","higherGeography","year","duration_days","SRS"]
bad=d.groupby(unit)[cons].nunique().gt(1)
R["inconsistent_units"]={str(k):int(v) for k,v in bad.sum().items()}
req(not bad.any().any(),"unit covariates inconsistent")
z=d[unit+cons].drop_duplicates().reset_index(drop=True);req(not z.duplicated(unit).any(),"unit join")
z["uid"]=np.arange(len(z));d=d.merge(z[unit+["uid"]],on=unit,validate="many_to_one")
R["unit_effort"]={"min":float(z.effort.min()),"max":float(z.effort.max()),"median":float(z.effort.median())}
R["unit_year_counts"]={str(k):int(v) for k,v in z.year.value_counts().items()}
R["unit_region_counts"]={str(k):int(v) for k,v in z.higherGeography.value_counts().items()}
for v in bx:z[v]=pd.to_numeric(z[v],errors="raise")
ww=z[bx[2]]-z[bx[0]];hh=z[bx[3]]-z[bx[1]];req(np.all(ww>0)&np.all(hh>0),"bounds")
R["public_footprint_sizes"]=[dict(width=float(w),height=float(h),units=int(n)) for (w,h),n in pd.DataFrame({"width":ww,"height":hh}).value_counts().items()]
R["distinct_footprints"]=len(z[bx].drop_duplicates())
# Traits exact names; groups never reclassified as species.
norm=lambda s:s.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
f=pd.read_csv(io.BytesIO(archive("wing.zip","fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b")))
a=pd.read_csv(io.BytesIO(archive("acoustic.zip","81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4","candidate_table.csv","69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74")))
t=arr(archive("phylo.zip","a5d1f6621547da3ed843b1b01dab0493c3da717913f39e06867a26688cafea6b","phylogeny.npz","cb237a6d4d097b4b47c4ec376feb342ee519228f3b3821311952899f010a1753"),["names"])
wn=set(norm(f["scientificName.iucn"]));an=set(norm(a.Species));pn=set(t["names"].astype(str))
d["name"]=norm(d.scientificName);labels=sorted(d.name.unique());common=set(labels)&wn&an&pn
R["trait_match"]=[dict(label=s,wing=s in wn,acoustic=s in an,phylo=s in pn,matched=s in common) for s in labels]
obs=d[d.name.isin(common)&(d.activity>0)];counts=obs.groupby("uid").name.nunique();z["matched_positive"]=z.uid.map(counts).fillna(0).astype(int)
R["trait_units"]={"common_taxa":len(common),"matched_positive_rows":len(obs),"units_ge2":int((z.matched_positive>=2).sum()),"units_ge3":int((z.matched_positive>=3).sum())}
# Only public released rectangle geometry, with densified boundary. No local site inference.
E=arr(archive("v95b.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"),["row","col","region","regions","transform","epsg","complete"])
req(int(E["epsg"])==6933 and len(E["row"])==167361,"GEDI grid")
T=E["transform"];req(T[0]==12000 and T[4]==-12000,"12km affine")
look={(int(r),int(c)):i for i,(r,c) in enumerate(zip(E["row"],E["col"])) if E["complete"][i]}
# Confirm declared coordinate system, avoid guess.
req(all("27700" in str(v) for v in z.SRS.unique()),"published EPSG code")
proj=Transformer.from_crs(27700,6933,always_xy=True)
def polygon(b):
 x0,y0,x1,y1=map(float,b);n=int(np.ceil(max(x1-x0,y1-y0)/1000))+1
 u=np.linspace(0,1,n)
 xx=np.r_[x0+(x1-x0)*u,np.repeat(x1,n),x1-(x1-x0)*u,np.repeat(x0,n)]
 yy=np.r_[np.repeat(y0,n),y0+(y1-y0)*u,np.repeat(y1,n),y1-(y1-y0)*u]
 X,Y=proj.transform(xx,yy);g=Polygon(np.c_[X,Y]);req(g.is_valid and g.area>0,"polygon transform")
 return g
geometry={}
for val in z[bx].drop_duplicates().itertuples(index=False,name=None):
 g=polygon(val);a,b,c,d0=g.bounds;r0=int(np.floor((d0-T[5])/T[4]));r1=int(np.floor((b-T[5])/T[4]));c0=int(np.floor((a-T[2])/T[0]));c1=int(np.floor((c-T[2])/T[0]));weights=[];nall=0
 for r in range(r0,r1+1):
  for c2 in range(c0,c1+1):
   x=T[2]+c2*T[0];y=T[5]+r*T[4];cell=box(x,y+T[4],x+T[0],y)
   area=g.intersection(cell).area
   if area<=0:continue
   nall+=1
   if (r,c2) in look:weights.append(area)
 w=np.array(weights);cv=float(w.sum()/g.area);req(cv<=1+1e-8,"area support")
 # public whole-footprint block only, use EPSG:27700 published bound for 50 km grouping (not exact site).
 x0,y0,x1,y1=val;block=(int(x0//50000),int(y0//50000)) if int(x0//50000)==int((x1-1e-7)//50000) and int(y0//50000)==int((y1-1e-7)//50000) else None
 geometry[val]=(min(cv,1.),len(w),nall,float(w.sum()**2/(w@w)) if len(w) else 0.,block)
vals=[geometry[t] for t in z[bx].itertuples(index=False,name=None)]
z["area_support"]=[v[0] for v in vals];z["valid_cells"]=[v[1] for v in vals];z["all_cells"]=[v[2] for v in vals];z["eff_pixels"]=[v[3] for v in vals];z["block"]=[str(v[4]) if v[4] is not None else "" for v in vals]
R["geometry_summary"]={"min_area":float(z.area_support.min()),"median_area":float(z.area_support.median()),"max_area":float(z.area_support.max()),"units_any_profile":int((z.valid_cells>0).sum()),"units_whole_block":int(z.block.ne("").sum()),"max_profile_cells":int(z.valid_cells.max())}
sup=[]
for cut in [.5,.8]:
 for n in [2,3]:
  a=z[(z.area_support>=cut)&(z.matched_positive>=n)&z.block.ne("")]
  ids=set(a.uid);ns=set(obs.loc[obs.uid.isin(ids),"name"])
  sup.append(dict(area_threshold=cut,min_taxa=n,units=len(a),site_numbers=int(a.siteNumber.nunique()),public_footprints=len(a[bx].drop_duplicates()),blocks=int(a.block.nunique()),taxa=len(ns),regions=int(a.higherGeography.nunique()),years={str(k):int(v) for k,v in a.year.value_counts().items()}))
R["support"]=sup
R["status"]="GEOMETRY_CENSUS_COMPLETE_NO_FIT"
finish()
