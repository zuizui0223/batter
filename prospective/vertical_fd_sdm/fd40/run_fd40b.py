"""FD39: public landscape canopy-surface structure and conditional recorded portfolios."""
import io,json,hashlib,pathlib,zipfile,sys,math,re
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd,requests,rasterio
from rasterio.windows import Window
from pyproj import Transformer
from scipy.special import logsumexp,xlogy
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
O=pathlib.Path("fd40b_out");O.mkdir(exist_ok=True);I=pathlib.Path(sys.argv[1]);R={"status":"START","checks":0,"source":[]}
def req(a,m):
 if not np.all(a):raise AssertionError(m)
 R["checks"]+=int(np.asarray(a).size)
def sha(b):return hashlib.sha256(b).hexdigest()
def save():
 (O/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
def finish():
 save();print("FD40B_RESULT "+json.dumps(R,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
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


# Verify exact FD40A and FD39 pinned outputs, including all prior model scores.
def receipt(n,hash0):
 p=I/n;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==hash0,"receipt archive "+n)
 with zipfile.ZipFile(p) as f:
  req(f.testzip() is None,"receipt CRC");a=[k for k in f.namelist() if k.endswith("receipt.json")];req(len(a)==1,"unique receipt");return json.loads(f.read(a[0]))
old40=receipt("fd40a.zip","6a5a95f92f96a1e223a6d7e75b63820b063401080b1a06697023cb2b2bc2c840")
old39=receipt("fd39.zip","5161e5b74b8fe0c9f78a74a6257c566a47aaedbc1c9f7e444c0b7a3b221d53ef")
req(old40["sensor_support"]==R["sensor_support"] and old40["source_census"]==R["source_census"] and old40["sensor_summary"]==R["sensor_summary"],"FD40A support replay")
fd39pins={v["name"]:v["sha256"] for v in old39["source"]}

root="https://gladxfer.umd.edu/users/Potapov/GLCLUC2020/Forest_height_2020/"
files=[f"2020_{n}N_{e}.tif" for n in [50,60] for e in ["000E","010W"]]
pdir=requests.get(root,timeout=30);pdir.raise_for_status();req(all(x in pdir.text for x in files),"official directory")
def fetch(name,url,cap,expected=None):
 p=I/name;h=hashlib.sha256();n=0
 with requests.get(url,stream=True,timeout=(20,70)) as r:
  r.raise_for_status()
  with p.open("wb") as f0:
   for b0 in r.iter_content(1024*1024):
    n+=len(b0)
    if n>cap:raise ValueError("download cap "+name)
    f0.write(b0);h.update(b0)
  h0=h.hexdigest()
  if expected and h0!=expected:raise ValueError("source hash "+name)
  return dict(name=name,url=url,bytes=n,sha256=h0,etag=r.headers.get("ETag"),modified=r.headers.get("Last-Modified"))
tasks=[(x,root+x,600_000_000,fd39pins[x]) for x in files]+[("climate.zip","https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip",65_000_000,"00513224583665ec0f2f955a4ec252730c4deb2004cce9e793492a3f26df4dcf")]
with ThreadPoolExecutor(max_workers=5) as pool:
 futures=[pool.submit(fetch,*x) for x in tasks]
 for fut in futures:
  R["source"].append(fut.result());save();print("FD39_SOURCE",R["source"][-1],flush=True)
R["status"]="SOURCE_READY";save()
bios=[1,4,5,6,12,15];clim=[]
with zipfile.ZipFile(I/"climate.zip") as w:
 req(w.testzip() is None,"climate CRC")
 for j in bios:
  nm=f"wc2.1_10m_bio_{j}.tif";b0=w.read(nm);(I/nm).write_bytes(b0);clim.append(rasterio.open(I/nm))
ras=[rasterio.open(I/n) for n in files]
R["raster_metadata"]=[dict(name=n,shape=list(s.shape),crs=str(s.crs),transform=list(s.transform),nodata=s.nodata,bounds=list(s.bounds),dtype=s.dtypes[0]) for n,s in zip(files,ras)]
req(all(s.crs.to_epsg()==4326 and s.count==1 and s.nodata!=0 and s.transform.b==s.transform.d==0 for s in ras),"height source geometry/zero nodata")
req(all(s.crs.to_epsg()==4326 for s in clim),"climate source CRS")
proj=Transformer.from_crs(27700,4326,always_xy=True)
# Window read exact native pixel index for each public-footprint grid sample.
def sample(ds,lon,lat):
 inv=~ds.transform;cc,rr=inv*(lon,lat);cc=np.floor(cc).astype(int);rr=np.floor(rr).astype(int)
 hit=(cc>=0)&(rr>=0)&(cc<ds.width)&(rr<ds.height)
 out=np.full(len(lon),np.nan)
 if hit.any():
  c0=cc[hit].min();r0=rr[hit].min();c1=cc[hit].max();r1=rr[hit].max()
  a=ds.read(1,window=Window(c0,r0,c1-c0+1,r1-r0+1),masked=True)
  v=a[rr[hit]-r0,cc[hit]-c0];out[hit]=v.astype(float).filled(np.nan)
 return out,hit
from collections import Counter
codes=Counter();cache={};rows=[]
for idx,row0 in z.iterrows():
 key=row0.tile
 if key not in cache:
  x0,y0,x1,y1=[int(row0[c]) for c in bx]
  xx,yy=np.meshgrid(np.arange(x0+25,x1,50,dtype=float),np.arange(y0+25,y1,50,dtype=float))
  req(xx.size*2500==(x1-x0)*(y1-y0),"full public rectangle")
  lon,lat=proj.transform(xx.ravel(),yy.ravel());n=len(lon);he=np.full(n,np.nan);hitn=np.zeros(n,int)
  for ds in ras:
   v,h=sample(ds,lon,lat);he[h]=v[h];hitn+=h
  req(np.all(hitn==1),"exact tile coverage")
  for v,c in zip(*np.unique(he[np.isfinite(he)],return_counts=True)):codes[str(v)]+=int(c)
  climate=np.column_stack([sample(ds,lon,lat)[0] for ds in clim])
  good=np.isfinite(he)&(he>=0)&(he<=100)&np.isfinite(climate).all(1)
  tree=good&(he>=5)
  v=he[tree];cov=float(good.mean())
  result=dict(area_support=cov,tree_points=int(tree.sum()),samples=n,tree_fraction=float(tree.sum()/good.sum()) if good.any() else None,height_mean=None,height_sd=None,entropy=None)
  if len(v)>0:
   h=np.histogram(v,bins=[5,10,15,20,25,30,np.inf])[0]/len(v)
   result.update(height_mean=float(v.mean()),height_sd=float(v.std()),entropy=float(-xlogy(h,h).sum()/np.log(6)))
  for j,bb in enumerate(bios):result[f"bio{bb}"]=float(climate[good,j].mean()) if good.any() else None
  cache[key]=result
 rows.append(cache[key])
for ds in ras+clim:ds.close()
z=pd.concat([z,pd.DataFrame(rows)],axis=1)
R["height_codes"]=dict(codes);R["geometry"]={"tiles":len(cache),"samples_unique":sum(v["samples"] for v in cache.values()),"median_area_support":float(z.area_support.median()),"units_with_tree200":int((z.tree_points>=200).sum()),"median_height_sd":float(z.height_sd.median()),"median_entropy":float(z.entropy.median())}
R["status"]="JOIN_COMPLETE";save();print("FD39_JOIN",R["geometry"],flush=True)
# Enumerate exact subsets conditional on reported richness + universal label.
S=((np.arange(128)[:,None]>>np.arange(7))&1).astype(float);Kset=S.sum(1)
sets=np.zeros((128,8));sets[:,ub]=1;sets[:,others]=S
Y=labels[:,others].astype(float);yi=(Y*(2**np.arange(7))).sum(1).astype(int);req(np.array_equal(sets[yi].astype(bool),labels),"set index")
trait_metrics={}
for name,tt in [("F",F),("A",A)]:
 D=cdist(tt,tt);D/=D[np.triu_indices(8,1)].mean()
 count=sets.sum(1);cwm=sets@tt/count[:,None]
 mpd=np.einsum("bi,ij,bj->b",sets,D,sets)/(count*(count-1)+1e-300)
 trait_metrics[name]=(cwm,mpd)
geo=["x","y","log_area","log_effort","log_span","year","bio1","bio4","bio5","bio6","bio12","bio15"]
conv=["tree_fraction","height_mean"];het=["height_sd","entropy"];features=geo+conv+het
scales=np.array([100000,100000,1,1,1,1,5,100,5,5,500,20,.1,10,5,.25])
models=["Q","N","G","B","L","F","A","WA","U"]
basis={"B":np.eye(7),"L":L[others],"F":F[others],"A":A[others],"U":np.eye(7)}
def weights(zz,ix,bl):
 a=zz.iloc[ix];nb=a[bl].nunique();nt=a.groupby(bl).tile.transform("nunique");ns=a.groupby([bl,"tile"]).tile.transform("size");w=1/(nb*nt.to_numpy()*ns.to_numpy());req(abs(w.sum()-1)<1e-10,"weights");return w
def plans(zz,design):
 bl="b100" if design=="space100" else "b50";g=zz[bl].to_numpy()
 if design.startswith("space"):
  unique=sorted(set(g),key=lambda x:sha(("FD39|"+x).encode()));fm={x:i%5 for i,x in enumerate(unique)};fold=np.array([fm[x] for x in g])
  p=[(str(j),np.flatnonzero(fold!=j),np.flatnonzero(fold==j)) for j in range(5)]
 else:
  rg=zz.higherGeography.to_numpy();p=[]
  for u in sorted(set(rg)):
   te=np.flatnonzero(rg==u);tr=np.flatnonzero((rg!=u)&~np.isin(g,g[te]));p.append((u,tr,te))
 return bl,p
def makeX(X,mo):
 n=len(X);parts=[np.broadcast_to(np.eye(7)[None,:,:],(n,7,7))]
 if mo=="N":return np.concatenate(parts,2)
 j=12 if mo=="G" else 14
 parts.append((X[:,:j,None,None]*np.eye(7)[None,None,:,:]).transpose(0,2,1,3).reshape(n,7,-1))
 if mo in ["L","F","A","WA","U"]:
  b0=basis["U"] if mo=="U" else basis["L"]
  if mo in ["F","WA"]:b0=np.c_[b0,basis["F"]]
  if mo in ["A","WA"]:b0=np.c_[b0,basis["A"]]
  parts.append((X[:,14:,None,None]*b0[None,None,:,:]).transpose(0,2,1,3).reshape(n,7,-1))
 return np.concatenate(parts,2)
def fit_predict(X,Y0,k0,yi0,tr,te,w,mo,lam):
 # Stable exact likelihood and analytic gradient.
 if mo=="Q":
  h=np.zeros((len(te),128));h[Kset[None,:]!=k0[te,None]]=-np.inf
  pr=np.exp(h-logsumexp(h,axis=1,keepdims=True));return pr,0.
 T=makeX(X[tr],mo);V=makeX(X[te],mo)
 allowed=Kset[None,:]==k0[tr,None];pen=np.full(T.shape[2],lam);pen[:7]=.01
 def objective(b):
  u=T@b;h=u@S.T;h[~allowed]=-np.inf
  lz=logsumexp(h,axis=1);pr=np.exp(h-lz[:,None])
  loss=float(w@(lz-np.sum(u*Y0[tr],axis=1))+np.sum(pen*b*b))
  err=(pr@S-Y0[tr])*w[:,None];g=np.einsum("nij,ni->j",T,err)+2*pen*b
  return loss,g
 sol=minimize(objective,np.zeros(T.shape[2]),jac=True,method="L-BFGS-B",options={"maxiter":500,"ftol":1e-12,"gtol":1e-8})
 grad=float(np.max(abs(objective(sol.x)[1])));req(grad<2e-5 and np.isfinite(sol.x).all(),"optimizer "+mo)
 h=(V@sol.x)@S.T;h[Kset[None,:]!=k0[te,None]]=-np.inf
 pr=np.exp(h-logsumexp(h,axis=1,keepdims=True))
 req(np.allclose(pr.sum(1),1,atol=1e-10) and np.allclose(pr@Kset,k0[te],atol=1e-9),"conditional set support")
 return pr,grad
summ=[];support=[];maxgrad=0.
for cut in [.5,.8]:
 ok=(z.area_support>=cut)&(z.tree_points>=200)&z.b50.ne("")&(k>=1)&(k<=6)&np.isfinite(z[features]).all(1)
 ix=np.flatnonzero(ok);zz=z.iloc[ix].reset_index(drop=True);yy=Y[ix];kk=k[ix];iii=yi[ix];ll=labels[ix]
 info={"threshold":cut,"sites":len(zz),"tiles":zz.tile.nunique(),"blocks50":zz.b50.nunique(),"blocks100":zz.b100.nunique(),"taxa":int(ll.any(0).sum()),"regions":zz.higherGeography.nunique()}
 R.setdefault("support",[]).append(info);save()
 if len(zz)<100 or info["blocks50"]<10 or info["taxa"]<8:continue
 for design in ["space50","space100","region"]:
  bl,p=plans(zz,design);fs=[];sk=[]
  for tag,tr,te in p:
   gate=len(tr)>=50 and len(te)>=10 and zz.b50.iloc[tr].nunique()>=10 and zz[bl].iloc[te].nunique()>=2 and ll[tr].any(0).all()
   a0=dict(fold=tag,train=len(tr),test=len(te),train_blocks=int(zz.b50.iloc[tr].nunique()),test_blocks=int(zz[bl].iloc[te].nunique()))
   if not gate:sk.append(a0);continue
   req(not set(zz[bl].iloc[tr])&set(zz[bl].iloc[te]) and not set(zz.tile.iloc[tr])&set(zz.tile.iloc[te]),"split leakage")
   fs.append((tag,tr,te))
  valid=np.zeros(len(zz),bool);foldidx=np.full(len(zz),-1,int)
  for j,(_,tr,te) in enumerate(fs):req(not valid[te].any(),"overlapping tests");valid[te]=True;foldidx[te]=j
  s0=info|dict(design=design,scored=int(valid.sum()),fraction=float(valid.mean()),folds=len(fs),skipped=sk,scored_blocks=int(zz.b50.iloc[np.flatnonzero(valid)].nunique()))
  support.append(s0)
  if not valid.any():continue
  for lam in [.1,.03,.3]:
   ms=models if lam==.1 else ["Q","N","B","L","WA","U"];P={m:np.full((len(zz),128),np.nan) for m in ms}
   for tag,tr,te in fs:
    w=weights(zz,tr,bl);x=zz[features].to_numpy(float);x=(x-w@x[tr])/scales
    for m in ms:
     pr,g=fit_predict(x,yy,kk,iii,tr,te,w,m,lam);P[m][te]=pr;maxgrad=max(maxgrad,g)
   idx=np.flatnonzero(valid);ww=weights(zz,idx,bl);loss={};metric={}
   for m in ms:
    pr=P[m][idx];obs=pr[np.arange(len(idx)),iii[idx]];req(np.all(obs>0) and np.isfinite(pr).all(),"score finite")
    loss[m]=np.log(obs)
    metric[m]={}
    for dom,(cw,mp) in trait_metrics.items():
     metric[m][dom]={"cwm_mse":float(ww@np.sum((pr@cw-cw[iii[idx]])**2,axis=1)),"mpd_mse":float(ww@((pr@mp-mp[iii[idx]])**2))}
   sc={m:float(ww@loss[m]) for m in ms};contrasts={}
   for a0,b0 in [("U","B"),("WA","L"),("WA","B"),("WA","N"),("WA","Q"),("F","L"),("A","L"),("L","B"),("B","G")]:
    if a0 not in ms or b0 not in ms:continue
    v=loss[a0]-loss[b0];bb=zz[bl].to_numpy()[idx];g=np.array([np.average(v[bb==u],weights=ww[bb==u]) for u in sorted(set(bb))]);loo=(g.sum()-g)/(len(g)-1) if len(g)>1 else [np.nan]
    ff=[float(np.average(v[foldidx[idx]==j],weights=ww[foldidx[idx]==j])) for j in range(len(fs))]
    req(abs(float(ww@v)-g.mean())<1e-10,"block mean")
    contrasts[a0+"_"+b0]={"gain":float(ww@v),"positive_blocks":int((g>1e-12).sum()),"blocks":len(g),"positive_folds":sum(x>1e-12 for x in ff),"folds":len(ff),"omit_min":float(min(loo)) if len(g)>1 else None}
   summ.append(dict(threshold=cut,design=design,lam=lam,sites=int(valid.sum()),scores=sc,contrasts=contrasts,metrics=metric))
  R.update(validation_support=support,summary=summ,max_gradient=maxgrad);save();print("FD39_SCORED",cut,design,int(valid.sum()),flush=True)
R["status"]="COMPLETE_CONDITIONAL_RECORDED_SET" if summ else "SUPPORT_STOP"
R["validation_support"]=support;R["summary"]=summ;R["max_gradient"]=maxgrad
R["gate"]=bool(len(summ)==18 and all(s["fraction"]>=.8 and s["scored_blocks"]>=10 for s in support) and all(all(s["contrasts"][c]["gain"]>0 for c in ["U_B","WA_L","WA_B","WA_N","WA_Q"]) for s in summ) and all(all(s["contrasts"][c]["positive_blocks"]/s["contrasts"][c]["blocks"]>=.6 and s["contrasts"][c]["positive_folds"]>=math.ceil(.8*s["contrasts"][c]["folds"]) and s["contrasts"][c]["omit_min"]>0 for c in ["U_B","WA_L"]) for s in summ if s["lam"]==.1))
R["limits"]="Public footprint canopy-surface prediction, no FHD or PAVD; conditional reported list not occupancy, abundance or actual vertical use. NWBS interim national survey, not representative causal inference. No raw location or species-site table output."
# FD39 original full-support replay (same data and unchanged model, before new scores).
replay_error=0.;replay_values=0
def compare(a,b,path=""):
 global replay_error,replay_values
 if isinstance(a,dict):
  req(isinstance(b,dict) and set(a)==set(b),"replay keys "+path)
  for k in a:compare(a[k],b[k],path+"/"+k)
 elif isinstance(a,list):
  req(isinstance(b,list) and len(a)==len(b),"replay length "+path)
  for i,(v,w) in enumerate(zip(a,b)):compare(v,w,path+"/"+str(i))
 elif isinstance(a,(int,float,np.number)) and not isinstance(a,(bool,np.bool_)):
  req(isinstance(b,(int,float)),"numeric type "+path)
  er=abs(float(a)-float(b));replay_values+=1;replay_error=max(replay_error,er);req(er<=1e-7,("FD39 replay",path,er))
 else:req(a==b,("FD39 replay",path,a,b))
for key in ["source_census","geometry","support","validation_support","summary","gate"]:
 compare(R[key],old39[key],key)
R["fd39_replay"]={"values":replay_values,"max_abs_error":replay_error,"score_rows":len(R["summary"]),"gate":R["gate"]}
R["fd39_reference_support"]=R.pop("validation_support");R["fd39_reference_summary"]=R.pop("summary");R["fd39_reference_gate"]=R.pop("gate");R["fd39_reference_admission"]=R.pop("support")
R["status"]="FD39_REPLAY_PASS";save();print("FD40B_BASELINE_REPLAY",R["fd39_replay"],flush=True)
# Save full original FD39 holdouts by source row. Restrict both train and test, never rehash.
orig_features=list(features);orig_scales=scales.copy()
features=orig_features+["rh_height","rh_cov","rh_ice","rh_ratio","rh_sd"]
scales=np.r_[orig_scales,[10,.25,.25,.1,.1]]
models=["Q","N","B0","L","F","A","WA","U"]
def makeX(X,mo):
 n=len(X);parts=[np.broadcast_to(np.eye(7)[None,:,:],(n,7,7))]
 if mo=="N":return np.concatenate(parts,2)
 parts.append((X[:,:19,None,None]*np.eye(7)[None,None,:,:]).transpose(0,2,1,3).reshape(n,7,-1))
 if mo in ["L","F","A","WA","U"]:
  b0=basis["U"] if mo=="U" else basis["L"]
  if mo in ["F","WA"]:b0=np.c_[b0,basis["F"]]
  if mo in ["A","WA"]:b0=np.c_[b0,basis["A"]]
  parts.append((X[:,19:,None,None]*b0[None,None,:,:]).transpose(0,2,1,3).reshape(n,7,-1))
 return np.concatenate(parts,2)
req(len(features)==21 and len(scales)==21,"new feature count")
# Full baseline main support .5 is fixed for both sampled-support thresholds; .8 FD39 baseline retained for exact replay.
base_ok=(z.area_support>=.5)&(z.tree_points>=200)&z.b50.ne("")&(k>=1)&(k<=6)&np.isfinite(z[orig_features]).all(1)
fullidx=np.flatnonzero(base_ok);full=z.iloc[fullidx].reset_index(drop=True)
req(len(full)==296 and full.tile.nunique()==276,"FD39 primary membership")
orig_folds={}
for design in ["space50","space100","region"]:
 bl,ps=plans(full,design);pp=[]
 prior39=next(s for s in R["fd39_reference_support"] if s["threshold"]==.5 and s["design"]==design)
 oldskip={s["fold"] for s in prior39["skipped"]}
 for tag,tr,te in ps:
  if tag not in oldskip:pp.append((tag,fullidx[tr],fullidx[te]))
 orig_folds[design]=(bl,pp)
summary=[];support=[];admit=[];maxgrad0=0.
for cut,n0,q0 in [(.1,5,3),(.2,10,4)]:
 ok=base_ok&(z.rh_cov>=cut)&(z.rh_pixels>=n0)&(z.rh_quadrants>=q0)&np.isfinite(z[features]).all(1)
 ix=np.flatnonzero(ok);zz=z.iloc[ix].reset_index(drop=True);yy=Y[ix];kk=k[ix];iii=yi[ix];ll=labels[ix]
 info=dict(threshold=cut,min_pixels=n0,min_quadrants=q0,sites=len(zz),tiles=int(zz.tile.nunique()),blocks50=int(zz.b50.nunique()),blocks100=int(zz.b100.nunique()),taxa=int(ll.any(0).sum()),regions=int(zz.higherGeography.nunique()),median_rh_ratio=float(zz.rh_ratio.median()) if len(zz) else None,median_rh_sd=float(zz.rh_sd.median()) if len(zz) else None,median_rh_height=float(zz.rh_height.median()) if len(zz) else None,median_rh_cov=float(zz.rh_cov.median()) if len(zz) else None)
 admit.append(info);R["fd40b_admission"]=admit;save()
 if len(zz)<100 or info["blocks50"]<10 or info["taxa"]<8:continue
 inv=np.full(len(z),-1,int);inv[ix]=np.arange(len(ix))
 for design in ["space50","space100","region"]:
  bl,ps=orig_folds[design];fs=[];sk=[]
  for tag,tr0,te0 in ps:
   tr=inv[tr0];tr=tr[tr>=0];te=inv[te0];te=te[te>=0]
   gate=len(tr)>=50 and len(te)>=10 and zz.b50.iloc[tr].nunique()>=10 and zz[bl].iloc[te].nunique()>=2 and ll[tr].any(0).all()
   a0=dict(fold=tag,train=len(tr),test=len(te),train_blocks=int(zz.b50.iloc[tr].nunique()),test_blocks=int(zz[bl].iloc[te].nunique()),missing_train_taxa=[s for s,v in zip(ns,ll[tr].any(0)) if not v])
   if not gate:sk.append(a0);continue
   req(not set(zz[bl].iloc[tr])&set(zz[bl].iloc[te]) and not set(zz.tile.iloc[tr])&set(zz.tile.iloc[te]),"FD40 split leakage")
   fs.append((tag,tr,te))
  valid=np.zeros(len(zz),bool);foldidx=np.full(len(zz),-1,int)
  for j,(_,tr,te) in enumerate(fs):req(not valid[te].any(),"test overlap");valid[te]=True;foldidx[te]=j
  s0=info|dict(design=design,scored=int(valid.sum()),fraction=float(valid.mean()),folds=len(fs),skipped=sk,scored_blocks=int(zz.b50.iloc[np.flatnonzero(valid)].nunique()))
  support.append(s0);R["fd40b_validation_support"]=support;save()
  if not valid.any():continue
  for lam in [.1,.03,.3]:
   ms=models if lam==.1 else ["Q","N","B0","L","WA","U"];P={m:np.full((len(zz),128),np.nan) for m in ms}
   for tag,tr,te in fs:
    w=weights(zz,tr,bl);xx=zz[features].to_numpy(float);xx=(xx-w@xx[tr])/scales
    for m in ms:
     pr,g=fit_predict(xx,yy,kk,iii,tr,te,w,m,lam);P[m][te]=pr;maxgrad0=max(maxgrad0,g)
   idx=np.flatnonzero(valid);ww=weights(zz,idx,bl);loss={};metric={}
   for m in ms:
    pr=P[m][idx];obs=pr[np.arange(len(idx)),iii[idx]];req(np.all(obs>0) and np.isfinite(pr).all(),"score finite")
    loss[m]=np.log(obs);metric[m]={}
    for dom,(cw,mp) in trait_metrics.items():
     metric[m][dom]={"cwm_mse":float(ww@np.sum((pr@cw-cw[iii[idx]])**2,axis=1)),"mpd_mse":float(ww@((pr@mp-mp[iii[idx]])**2))}
   sc={m:float(ww@loss[m]) for m in ms};contrasts={}
   for a0,b0 in [("U","B0"),("WA","L"),("WA","B0"),("WA","N"),("WA","Q"),("F","L"),("A","L"),("L","B0"),("B0","N")]:
    if a0 not in ms or b0 not in ms:continue
    v0=loss[a0]-loss[b0];bb=zz[bl].to_numpy()[idx];g=np.array([np.average(v0[bb==u],weights=ww[bb==u]) for u in sorted(set(bb))]);loo=(g.sum()-g)/(len(g)-1) if len(g)>1 else [np.nan]
    ff=[float(np.average(v0[foldidx[idx]==j],weights=ww[foldidx[idx]==j])) for j in range(len(fs))]
    req(abs(float(ww@v0)-g.mean())<1e-10,"FD40 block mean")
    contrasts[a0+"_"+b0]={"gain":float(ww@v0),"positive_blocks":int((g>1e-12).sum()),"blocks":len(g),"positive_folds":int(sum(t>1e-12 for t in ff)),"folds":len(ff),"omit_min":float(min(loo)) if len(g)>1 else None}
   summary.append(dict(threshold=cut,design=design,lam=lam,sites=int(valid.sum()),scores=sc,contrasts=contrasts,metrics=metric))
  R.update(fd40b_summary=summary,fd40b_max_gradient=maxgrad0);save();print("FD40B_SCORED",cut,design,int(valid.sum()),flush=True)
R["status"]="COMPLETE_MEASURED_PROFILE_CONDITIONAL_PORTFOLIOS" if summary else "MODEL_SUPPORT_STOP"
R["fd40b_summary"]=summary;R["fd40b_max_gradient"]=maxgrad0;R["fd40b_validation_support"]=support
R["gate"]=bool(len(summary)==18 and all(s["fraction"]>=.8 and s["scored_blocks"]>=10 for s in support) and all(all(s["contrasts"][c]["gain"]>0 for c in ["U_B0","WA_L","WA_B0","WA_N","WA_Q"]) for s in summary) and all(all(s["contrasts"][c]["positive_blocks"]/s["contrasts"][c]["blocks"]>=.6 and s["contrasts"][c]["positive_folds"]>=math.ceil(.8*s["contrasts"][c]["folds"]) and s["contrasts"][c]["omit_min"]>0 for c in ["U_B0","WA_L"]) for s in summary if s["lam"]==.1))
R["limits"]="Sparse sampled gridded relative-return-height proxies, not FHD/PAVD or actual flight height. Public footprints only. Reused NWBS observed positive sets, conditional on recorded richness; no occupancy, abundance, causal or nationally representative inference."
save()
# Report compact result; detailed FD39 replay retained in receipt, not duplicated in log.
print("FD40B_RESULT "+json.dumps({k:v for k,v in R.items() if k not in ["fd39_reference_summary","height_codes"]},allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
