"""FD39: public landscape canopy-surface structure and conditional recorded portfolios."""
import io,json,hashlib,pathlib,zipfile,sys,math,re
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd,requests,rasterio
from rasterio.windows import Window
from pyproj import Transformer
from scipy.special import logsumexp,xlogy
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
O=pathlib.Path("fd39_out");O.mkdir(exist_ok=True);I=pathlib.Path(sys.argv[1]);R={"status":"START","checks":0,"source":[]}
def req(a,m):
 if not np.all(a):raise AssertionError(m)
 R["checks"]+=int(np.asarray(a).size)
def sha(b):return hashlib.sha256(b).hexdigest()
def save():
 (O/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
def finish():
 save();print("FD39_RESULT "+json.dumps(R,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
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
tasks=[(x,root+x,600_000_000,None) for x in files]+[("climate.zip","https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_10m_bio.zip",65_000_000,"00513224583665ec0f2f955a4ec252730c4deb2004cce9e793492a3f26df4dcf")]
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
finish()
