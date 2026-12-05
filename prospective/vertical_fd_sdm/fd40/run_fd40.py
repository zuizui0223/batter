"""FD39: public landscape canopy-surface structure and conditional recorded portfolios."""
import io,json,hashlib,pathlib,zipfile,sys,math,re
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd,requests,rasterio
from rasterio.windows import Window
from pyproj import Transformer
from scipy.special import logsumexp,xlogy
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
O=pathlib.Path("fd40_out");O.mkdir(exist_ok=True);I=pathlib.Path(sys.argv[1]);R={"status":"START","checks":0,"source":[]}
def req(a,m):
 if not np.all(a):raise AssertionError(m)
 R["checks"]+=int(np.asarray(a).size)
def sha(b):return hashlib.sha256(b).hexdigest()
def save():
 (O/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
def finish():
 save();print("FD40_RESULT "+json.dumps(R,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
def pin(n,h,mem,mh):
 p=I/n;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==h,"ZIP "+n)
 with zipfile.ZipFile(p) as z:
  req(z.testzip() is None,"CRC");a=[k for k in z.namelist() if k==mem or k.endswith("/"+mem)];req(len(a)==1,"member "+mem);b=z.read(a[0]);req(sha(b)==mh,"SHA "+mem);return b
csv=pin("nwbs.zip","ef0b4c80d54e013a3055d3ef220a145738283b45101eeaa5ce455f30bbd3b7a2","NWBS_data.csv","8556647d60d288a3e98a872afd9a5623f5c6a0d09fae84388e81b2fb47b61bd7")
d=pd.read_csv(io.BytesIO(csv));req(len(d)==1813 and d.occurrenceID.is_unique and d.siteNumber.nunique()==310 and d.locationID.nunique()==289,"NWBS")
d["taxon"]=d.scientificName.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
req(pd.to_numeric(d.organismQuantity).gt(0).all() and not d.duplicated(["siteNumber","taxon"]).any(),"positive lists")
ns=sorted(set(d.taxon)-{"myotis","plecotus_austriacus","pipistrellus_pygmaeus"})
req(len(ns)==8,"strict labels")
ub=ns.index("pipistrellus_pipistrellus");others=[j for j in range(8) if j!=ub]
bx=["boundingBox_SW_x_coordinate","boundingBox_SW_y_coordinate","boundingBox_NE_x_coordinate","boundingBox_NE_y_coordinate"]
cc=["locationID","higherGeography","startDate","endDate","monitoringPointNights","SRS"]+bx
req(not d.groupby("siteNumber")[cc].nunique().gt(1).any().any(),"site consistency")
z=d[["siteNumber"]+cc].drop_duplicates().reset_index(drop=True);req(len(z)==310 and z.SRS.eq("EPSG:27700").all(),"sites")
labels=pd.crosstab(d.siteNumber,d.taxon).reindex(index=z.siteNumber,columns=ns,fill_value=0).to_numpy(bool)
req(labels[:,ub].all(),"ubiquitous")
k=labels[:,others].sum(1);req(np.all(k>=1),"record sizes")
z["tile"]=[sha(("FD39|"+str(t)).encode())[:20] for t in z[bx].itertuples(index=False,name=None)]
req(z.tile.nunique()==289 and z.groupby("locationID").tile.nunique().max()==1,"public polygons")
t0=pd.to_datetime(z.startDate,format="%Y-%m-%d");t1=pd.to_datetime(z.endDate,format="%Y-%m-%d")
z["year"]=t0.dt.year;z["log_span"]=np.log1p((t1-t0).dt.days);z["log_effort"]=np.log(z.monitoringPointNights)
z["log_area"]=np.log((z[bx[2]]-z[bx[0]])*(z[bx[3]]-z[bx[1]])/1e6)
z["x"]=(z[bx[0]]+z[bx[2]])/2;z["y"]=(z[bx[1]]+z[bx[3]])/2
for g in [50,100]:
 w=g*1000;whole=(z[bx[0]]//w==(z[bx[2]]-1)//w)&(z[bx[1]]//w==(z[bx[3]]-1)//w)
 z["b"+str(g)]=np.where(whole,(z[bx[0]]//w).astype(str)+":"+(z[bx[1]]//w).astype(str),"")
R["source_census"]={"sites":len(z),"tiles":z.tile.nunique(),"strict_taxa":ns,"recorded_label_counts":dict(zip(ns,labels.sum(0).tolist())),"size_counts":{str(j):int((k==j).sum()) for j in sorted(set(k))},"whole50":int(z.b50.ne("").sum())}
norm=lambda s:s.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
f=pd.read_csv(io.BytesIO(pin("wing.zip","fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b")));f["name"]=norm(f["scientificName.iucn"]);f=f.set_index("name")
a=pd.read_csv(io.BytesIO(pin("acoustic.zip","81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4","candidate_table.csv","69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74")));a["name"]=norm(a.Species);a=a.set_index("name")
req(len(f)==280 and len(a)==329 and f.index.is_unique and a.index.is_unique,"traits")
def scale(v):
 x=np.log(v);req(np.isfinite(x).all().all(),"traits finite");x=(x-x.mean())/x.std(ddof=0);x=x.loc[ns].to_numpy();x-=x.mean(0);return x/np.sqrt(np.mean(np.sum(x*x,axis=1)))
F=scale(f[["AR","WL_N_m2","mass_g_physical"]]);A=scale(a[["PF","Band","Call  Dur"]])
with np.load(io.BytesIO(pin("phylo.zip","a5d1f6621547da3ed843b1b01dab0493c3da717913f39e06867a26688cafea6b","phylogeny.npz","cb237a6d4d097b4b47c4ec376feb342ee519228f3b3821311952899f010a1753")),allow_pickle=False) as t:
 ti=t["names"].astype(str).tolist();ii=[ti.index(s) for s in ns];K=t["cov"][np.ix_(ii,ii)]
K/=np.diag(K).mean();L=np.linalg.cholesky(K);req(np.max(abs(L@L.T-K))<1e-10,"phylo")
# FD40 first-stage: re-use exact NWBS units and traits; measured 1km source.
import earthaccess
import os
R["fd40_status"]="SOURCE_INTAKE"
cid="C2889522012-ORNL_CLOUD"
sensor_pins={
"gedi_rh98_1000m.tif":("G3256040399-ORNL_CLOUD","d9e465438bac406febe2867702d1f1fb9e833d9fda1f037a230f07148107740d",261049510),
"gedi_rh50_1000m.tif":("G3256040393-ORNL_CLOUD","d6b6b587f7e67389e19a95fcb3aae1c0aeeb042a567f2da48901583e49c13de6",282810304),
"icesat2_rh98_1000m.tif":("G3256040418-ORNL_CLOUD","368e6f06282783676301617cb133158a59384d7174735ffe89b520d5ae5e1888",88586035),
"icesat2_rh50_1000m.tif":("G3256040426-ORNL_CLOUD","d16af0ccc200406629b60343b047f83d79087e5a3855eb9adf85770532edbb34",93724340)}
rr=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":cid,"page_size":2000},timeout=(15,60));rr.raise_for_status()
urls={}
for g in rr.json()["feed"]["entry"]:
 for a0 in g.get("links",[]):
  u=a0.get("href","");name=u.split("?")[0].rsplit("/",1)[-1]
  if name in sensor_pins and u.startswith("https://") and not a0.get("inherited") and "/data#" in a0.get("rel",""):
   req(g["id"]==sensor_pins[name][0],"granule");urls.setdefault(name,set()).add(u)
req(set(urls)==set(sensor_pins) and all(len(v)==1 for v in urls.values()),"CMR inventory")
auth=earthaccess.login(strategy="environment",persist=False)
req(auth.authenticated,"authorized Earthdata authentication required")
session=earthaccess.get_requests_https_session()
R["measured_sources"]=[]
for name,(gid,h,n0) in sensor_pins.items():
 p=I/name;hh=hashlib.sha256();n=0
 with session.get(next(iter(urls[name])),stream=True,timeout=(25,90)) as r:
  req(r.status_code==200,"sensor HTTP "+str(r.status_code))
  with p.open("wb") as f0:
   for b0 in r.iter_content(1024*1024):
    n+=len(b0);req(n<=n0,"sensor source size");f0.write(b0);hh.update(b0)
 req(n==n0 and hh.hexdigest()==h,"pinned exact measured source")
 R["measured_sources"].append(dict(name=name,granule=gid,bytes=n,sha256=h));save();print("FD40_SOURCE",name,n,flush=True)
sr={k:rasterio.open(I/k) for k in sensor_pins}
ds0=next(iter(sr.values()))
req(all(s.shape==(20038,40076) and s.crs.to_epsg()==4326 and s.nodata==-9999 and s.transform==ds0.transform and s.count==1 and s.scales[0]==1 and s.offsets[0]==0 for s in sr.values()),"source grid")
proj0=Transformer.from_crs(27700,4326,always_xy=True)
def samples(ds,lon,lat):
 cc,rr=(~ds.transform)*(lon,lat);cc=np.floor(cc).astype(int);rr=np.floor(rr).astype(int)
 req((cc>=0)&(cc<ds.width)&(rr>=0)&(rr<ds.height),"sensor raster bounds")
 x0,x1=cc.min(),cc.max();y0,y1=rr.min(),rr.max()
 a0=ds.read(1,window=Window(x0,y0,x1-x0+1,y1-y0+1),masked=True)
 return a0[rr-y0,cc-x0].astype(float).filled(np.nan),rr,cc
cache0={};rows0=[];counts0={}
for row0 in z.itertuples(index=False):
 key=row0.tile
 if key not in cache0:
  x0,y0,x1,y1=[int(getattr(row0,b0)) for b0 in bx]
  xx,yy=np.meshgrid(np.arange(x0+25,x1,50,dtype=float),np.arange(y0+25,y1,50,dtype=float))
  req(xx.size*2500==(x1-x0)*(y1-y0),"full public footprint")
  lx,ly=proj0.transform(xx.ravel(),yy.ravel())
  quadrant=(xx.ravel()>=((x0+x1)/2)).astype(int)+2*(yy.ravel()>=((y0+y1)/2)).astype(int)
  arr0={}
  for p0 in ["gedi","icesat2"]:
   h,rr0,cc0=samples(sr[p0+"_rh98_1000m.tif"],lx,ly);m,r1,c1=samples(sr[p0+"_rh50_1000m.tif"],lx,ly)
   req(np.array_equal(rr0,r1) and np.array_equal(cc0,c1),"paired source indices")
   good=np.isfinite(h)&np.isfinite(m)&(h>=5)&(h<=80)&(m>=0)&(m<=h)
   arr0[p0]=(h,m,good)
  pid=rr0.astype(np.int64)*ds0.width+cc0
  # Source choice at actual native raster cell center, not inferred site.
  center=ds0.transform.f+(rr0+.5)*ds0.transform.e
  north=center>=51
  g0=arr0["gedi"];i0=arr0["icesat2"]
  h=np.where(north,i0[0],g0[0]);m=np.where(north,i0[1],g0[1]);good=np.where(north,i0[2],g0[2])
  arr0["stitched"]=(h,m,good)
  out={}
  for name,(h,m,g0) in arr0.items():
   n=int(g0.sum());ids=np.unique(pid[g0]);cov=float(g0.mean());quad=len(set(quadrant[g0]))
   out[name+"_coverage"]=cov;out[name+"_pixels"]=len(ids);out[name+"_quadrants"]=quad
   if name=="stitched":
    out["rh_cov"]=cov;out["rh_pixels"]=len(ids);out["rh_quadrants"]=quad;out["rh_ice"]=float(north[g0].mean()) if n else np.nan
    out["rh_height"]=float(h[g0].mean()) if n else np.nan
    q0=m[g0]/h[g0]
    out["rh_ratio"]=float(q0.mean()) if n else np.nan;out["rh_sd"]=float(q0.std()) if n else np.nan
    req(not n or np.all((q0>=0)&(q0<=1)),"ratio")
  cache0[key]=out
 rows0.append(cache0[key])
for s in sr.values():s.close()
z=pd.concat([z,pd.DataFrame(rows0)],axis=1)
R["sensor_support"]=[]
for name in ["stitched","gedi","icesat2"]:
 for cut,n0,q0 in [(.10,5,3),(.20,10,4),(.50,5,3)]:
  live=(z[name+"_coverage"]>=cut)&(z[name+"_pixels"]>=n0)&(z[name+"_quadrants"]>=q0)&z.b50.ne("")
  R["sensor_support"].append(dict(source=name,coverage=cut,min_pixels=n0,min_quadrants=q0,sites=int(live.sum()),tiles=int(z.loc[live,"tile"].nunique()),blocks=int(z.loc[live,"b50"].nunique()),taxa=int(labels[live].any(0).sum()),region_counts={str(k):int(v) for k,v in z.loc[live,"higherGeography"].value_counts().items()}))
R["sensor_summary"]={name:dict(any=int((z[name+"_pixels"]>0).sum()),median_coverage=float(z[name+"_coverage"].median()),median_pixels=float(z[name+"_pixels"].median()),max_coverage=float(z[name+"_coverage"].max())) for name in ["stitched","gedi","icesat2"]}
R["sensor_summary"]["mixed_sites"]=int(((z.rh_ice>0)&(z.rh_ice<1)).sum())
p0=R["sensor_support"][0];R["fd40_status"]="SUPPORT_COMPLETE";save();print("FD40_SUPPORT",json.dumps(R["sensor_support"]),flush=True)
# Stop before animal fitting if insufficient primary measurements.
if p0["sites"]<100 or p0["blocks"]<10 or p0["taxa"]<8:
 R["status"]="MEASURED_PROFILE_SUPPORT_STOP";R["gate"]=False;finish();sys.exit(0)


# The primary sampled support may qualify. Save exact aggregate support and no fitted model.
# Source-derived environmental rows are hashed by public rectangle only, no raw coordinates, site IDs or labels.
# Persist no animal/footprint table in a public artifact. FD40B will reconstruct source metrics on same pins.
R["status"]="MEASURED_PROFILE_SUPPORT_READY_NO_FIT";R["gate"]=None;finish()
