"""FD42: conditional reconstruction of measured absolute PAVD profiles."""
import pathlib,sys,io,json,hashlib,zipfile
import numpy as np,pandas as pd,rasterio
from rasterio.transform import Affine
from scipy.ndimage import binary_dilation
from scipy.special import xlogy
I=pathlib.Path(sys.argv[1]);O=pathlib.Path("fd42_out");O.mkdir(exist_ok=True)
R={"status":"START","checks":0};err=0.
def req(x,m):
 if not np.all(x):raise AssertionError(m)
 R["checks"]+=int(np.asarray(x).size)
def close(x,y,tol=1e-9):
 global err
 x,y=np.asarray(x),np.asarray(y);req(x.shape==y.shape and np.array_equal(np.isnan(x),np.isnan(y)),"shape")
 z=np.isfinite(x)&np.isfinite(y);v=float(np.max(abs(x[z]-y[z]))) if z.any() else 0.
 req(v<=tol,("numeric discrepancy",v));err=max(err,v)
def sha(b):return hashlib.sha256(b).hexdigest()
def load(n,h,m,mh):
 p=I/n;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==h,"archive "+n)
 with zipfile.ZipFile(p) as z:
  req(z.testzip() is None,"CRC");a=[s for s in z.namelist() if s==m or s.endswith("/"+m)];req(len(a)==1,"member");b=z.read(a[0]);req(sha(b)==mh,"member hash")
 with np.load(io.BytesIO(b),allow_pickle=False) as x:return {k:x[k] for k in x.files}
E=load("v95b.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")
V=load("v83.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")
for k in ["row","col","region","regions"]:req(np.array_equal(E[k],V[k]),"grid "+k)
n=len(E["row"]);row=E["row"].astype(int);col=E["col"].astype(int);region=E["regions"][E["region"]].astype(str);regs=sorted(set(region));shape=tuple(map(int,E["shape"]));req(n==167361 and len(regs)==6 and int(E["epsg"])==6933 and E["complete"].all() and E["valid"].all(),"atlas")
req(np.array_equal(E["height_edges_m"],np.arange(17)*5) and np.all(E["count"]>=10) and np.isfinite(E["count"]).all(),"absolute support")
D=E["mean_PAVD"].astype(float);A=5*D.sum(1);P=5*D/A[:,None];Y=np.sqrt(P);v=V["values"].astype(float);H=np.expm1(v[:,0]);req(D.shape==(n,16) and v.shape==(n,11) and np.isfinite(v).all() and np.isfinite(D).all() and np.all(D>=0) and np.all(A>0) and np.all((H>5)&(H<=80)),"source")
close(A,E["integrated_density_index"],1e-7);close(P.sum(1),np.ones(n));mid=np.arange(16)*5+2.5
Cen=P@mid;ent=-xlogy(P,P).sum(1)/np.log(16)
close(Cen,E["foliage_center_m"],1e-7);close(np.exp(ent*np.log(16)),E["effective_bins"],1e-7)
# Input column order fixed: cached RH98, new exact total, climate, cover, PAI, lower-half, exact summary.
X=np.column_stack([v[:,0],np.log1p(A),v[:,2:8],v[:,8:10],v[:,1],Cen,ent])
features=["log1p_RH98","log1p_integrated_PAVD","bio1","bio4","bio5","bio6","bio12","bio15","cover","log1p_PAI","lower_half_PAVD","exact_bin_centroid","exact_bin_entropy"]
models={"N":0,"H":1,"HA":2,"C":10,"V":11,"S":13}
regcode=np.array([regs.index(x) for x in region]);ids=row*shape[1]+col;req(len(set(ids))==n,"unique native grid")
def blocks(g):
 return np.unique(np.c_[regcode,row//g,col//g],axis=0,return_inverse=True)
def weights(idx,b):
 rg=regcode[idx];bc=b[idx];rb=np.unique(np.c_[rg,bc],axis=0);nb=np.bincount(rb[:,0],minlength=len(regs));nc=np.bincount(bc,minlength=int(b.max())+1);w=1/(len(set(rg))*nb[rg]*nc[bc]);close(np.array(w.sum()),np.array(1.));return w
def getfold(g,mode):
 keys,b=blocks(g);out=[]
 if mode=="region":
  plan=[(r,region!=r,region==r) for r in regs]
 else:
  f=np.full(len(keys),-1,int)
  for j in range(len(regs)):
   ii=np.flatnonzero(keys[:,0]==j);ii=sorted(ii,key=lambda a:sha(("FD42|"+":".join(map(str,keys[a]))).encode()))
   for k,bi in enumerate(ii):f[bi]=k%5
  req(np.all(f>=0),"fold assignment");fold=f[b];plan=[(str(k),fold!=k,fold==k) for k in range(5)]
 for tag,tr,te in plan:
  mask=np.zeros(shape,bool);mask[row[te],col[te]]=True;near=binary_dilation(mask,structure=np.ones((3,3),bool));tr=tr&~near[row,col]
  tr=np.flatnonzero(tr);te=np.flatnonzero(te);req(not set(b[tr])&set(b[te]),"block leak")
  ok=len(tr)>=300 and len(set(regcode[tr]))>=(3 if mode=="region" else 6) and len(set(b[te]))>=(3 if mode=="region" else 20)
  if mode!="region":ok=ok and len(set(regcode[te]))==6
  out.append(dict(tag=tag,tr=tr,te=te,ok=bool(ok)))
 req(np.array_equal(np.sort(np.concatenate([f["te"] for f in out])),np.arange(n)),"test partition")
 return keys,b,out
def rootfit(x,tr,te,w,lam,mean):
 z=x[tr];test=x[te];mu=w@z;sd=np.sqrt(w@((z-mu)**2));zero=sd<1e-12;sd[zero]=1
 a=(z-mu)/sd;b=(test-mu)/sd;a[:,zero]=0;b[:,zero]=0
 # Prevent tiny numerical drift in exactly constant columns; no outcome-dependent clipping.
 a=np.c_[a,a*a];b=np.c_[b,b*b];m=w@a;a-=m;b-=m
 ym=w@Y[tr];mat=a.T@(w[:,None]*a)+lam*np.eye(a.shape[1]);rhs=a.T@(w[:,None]*(Y[tr]-ym));coef=np.linalg.solve(mat,rhs)
 close(mat@coef,rhs,1e-6)
 root=np.maximum(ym+b@coef,0);q=root*root;s=q.sum(1);bad=s<=1e-20
 q[~bad]/=s[~bad,None];q[bad]=mean
 req(np.isfinite(q).all() and np.all(q>=0),"profile prediction");close(q.sum(1),np.ones(len(q)))
 return q,int(bad.sum()),int(zero.sum())
def metrics(p,q,ai):
 return np.column_stack([.5*np.sum((np.sqrt(p)-np.sqrt(q))**2,1),.5*np.sum(abs(p-q),1),5*np.sum(abs(np.cumsum(p-q,1)[:,:15]),1),np.mean(((p-q)*ai[:,None]/5)**2,1)])
# Explicit coarse compression JS identity. Use each region's own weighted mean and consistent reference.
def compress(p,g):return p.reshape(len(p),16//g,g).sum(2)
def js(p,w):
 mix=w@p
 # Jensen-Shannon dispersion = entropy(mixture) - mean entropy.
 return float(-xlogy(mix,mix).sum()+w@xlogy(p,p).sum(1))
def coarse_js(p,w,g):
 c=compress(p,g);full=js(p,w);coarse=js(c,w)
 # Conditional entropy chain (within each coarse bin) evaluated without divisions by zero.
 m=w@p;cm=m.reshape(-1,g).sum(1);cond=np.divide(m.reshape(-1,g),cm[:,None],out=np.zeros_like(m.reshape(-1,g)),where=cm[:,None]>0)
 a=p.reshape(len(p),-1,g);local=np.divide(a,c[:,:,None],out=np.zeros_like(a),where=c[:,:,None]>0)
 # all positive local masses imply positive pooled mass with positive weights
 ll=np.zeros_like(a);nz=a>0;ref=np.broadcast_to(cond[None,:,:],a.shape);ll[nz]=a[nz]*np.log(local[nz]/ref[nz])
 fine=float(w@ll.sum((1,2)));close(np.array(full),np.array(coarse+fine),1e-10)
 return dict(full=full,coarse=coarse,within=fine,retained=coarse/full if full>1e-14 else None)
comp=[]
for grain in [40,80]:
 _,b=blocks(grain)
 for r in regs:
  i=np.flatnonzero(region==r);w=weights(i,b)
  for g in [2,4]:comp.append(dict(grain=grain,region=r,height_width=5*g,**coarse_js(P[i],w,g)))
def oracle(tr,te,w,g,C):
 p=P[te];coarse=compress(p,g);mu=w@P[tr];m=mu.reshape(-1,g);den=m.sum(1);r=np.divide(m,den[:,None],out=np.full_like(m,1/g),where=den[:,None]>0)
 uniform=np.repeat(coarse/g,g,axis=1);train=(coarse[:,:,None]*r[None,:,:]).reshape(len(te),16)
 z=C.reshape(len(te),-1,g);mass=z.sum(2);good=mass>1e-20;pr=np.divide(z,mass[:,:,None],out=np.broadcast_to(r[None,:,:],z.shape).copy(),where=good[:,:,None])
 cond=(pr*coarse[:,:,None]).reshape(len(te),16)
 for q in [uniform,train,cond]:close(compress(q,g),coarse);close(q.sum(1),np.ones(len(te)))
 return {"uniform":uniform,"train":train,"C":cond},int((~good&(coarse>0)).sum()),int(((den==0)[None,:]&(coarse>0)).sum())
def make_summary(p,idx,b,w):
 loss=metrics(P[idx],p,A[idx]);s=w@loss;return loss,dict(zip(["hellinger2","TV","W1_midpoint_m","PAVD_MSE"],map(float,s)))|{"PAVD_RMSE":float(np.sqrt(s[3]))}
scores=[];summary=[];perband=[];support=[];foldmeta=[];oracle_rows=[];contrasts=[];map_written=False
rng=np.random.default_rng(20261205);auditids=rng.choice(n,200,replace=False)
for mode,grain in [("spatial",40),("spatial",80),("region",40)]:
 design=f"{mode}{grain}";keys,b,fs=getfold(grain,mode)
 support.append(dict(design=design,blocks=len(keys),folds=[dict(fold=f["tag"],train=len(f["tr"]),test=len(f["te"]),train_blocks=len(set(b[f["tr"]])),test_blocks=len(set(b[f["te"]])),admitted=f["ok"]) for f in fs]))
 if not all(f["ok"] for f in fs):
  print("FD42 design support stop",design,flush=True);continue
 allidx=np.arange(n);wfull=weights(allidx,b);ub=np.unique(b);breg=keys[:,0];blockmass=np.bincount(b,weights=wfull,minlength=len(keys));req(np.all(blockmass>0),"block weight")
 for lam in [.1,.03,.3]:
  pred={m:np.full_like(P,np.nan) for m in models};opred={(g,m):np.full_like(P,np.nan) for g in [2,4] for m in ["uniform","train","C"]} if lam==.1 else {}
  for f in fs:
   tr,te=f["tr"],f["te"];w=weights(tr,b);mean=w@P[tr];pred["N"][te]=mean;rec=dict(design=design,lam=lam,fold=f["tag"],fallback={},zero_columns={})
   for m,k in models.items():
    if m=="N":continue
    q,nb,nz=rootfit(X[:,:k],tr,te,w,lam,mean);pred[m][te]=q;rec["fallback"][m]=nb;rec["zero_columns"][m]=nz
   if lam==.1:
    for g in [2,4]:
     p,zero,unseen=oracle(tr,te,w,g,pred["C"][te]);rec["oracle"+str(g)]=dict(zero_C_groups=zero,unseen_train_groups=unseen)
     for m,q in p.items():opred[g,m][te]=q
   foldmeta.append(rec)
  losses={}
  for m,p in pred.items():
   req(np.isfinite(p).all(),"all predictions");loss,sc=make_summary(p,allidx,b,wfull);losses[m]=loss[:,0]
   scores.append(dict(design=design,lam=lam,model=m,**sc))
   for j in auditids:
    u=P[j];q=p[j];manual=np.array([sum((np.sqrt(float(a))-np.sqrt(float(c)))**2 for a,c in zip(u,q))/2,sum(abs(float(a-c)) for a,c in zip(u,q))/2,5*sum(abs(sum(float(u[k]-q[k]) for k in range(l+1))) for l in range(15)),sum(((float(a-c))*A[j]/5)**2 for a,c in zip(u,q))/16])
    close(manual,loss[j],1e-8)
   if lam==.1:
    for r in regs:
     i=np.flatnonzero(region==r);wr=weights(i,b);er0=p[i]-P[i]
     for j in range(16):
      perband.append(dict(design=design,model=m,region=r,lower_m=5*j,upper_m=5*(j+1),observed_mean=float(wr@P[i,j]),pred_mean=float(wr@p[i,j]),bias=float(wr@er0[:,j]),MAE=float(wr@abs(er0[:,j])),PAVD_MAE=float(wr@(abs(er0[:,j])*A[i]/5))))
  for new,old in [("H","N"),("HA","H"),("C","HA"),("V","C"),("V","HA"),("V","N"),("S","V")]:
   delta=losses[old]-losses[new];gain=float(wfull@delta)
   bg=np.bincount(b,weights=wfull*delta,minlength=len(keys))/blockmass
   rg=np.array([np.mean(bg[breg==j]) for j in range(len(regs))]);close(np.array(gain),np.array(rg.mean()))
   fg=[float(weights(f["te"],b)@delta[f["te"]]) for f in fs]
   oldm=float(wfull@losses[old])
   contrasts.append(dict(design=design,lam=lam,model=new,baseline=old,gain=gain,relative_gain=gain/oldm,positive_folds=int((np.array(fg)>1e-12).sum()),folds=len(fg),positive_blocks=int((bg>1e-12).sum()),blocks=len(bg),positive_regions=int((rg>1e-12).sum()),region_gains=dict(zip(regs,map(float,rg))),omit_region_min=float(((rg.sum()-rg)/(len(rg)-1)).min())))
  if lam==.1:
   for (g,m),q in opred.items():
    _,s=make_summary(q,allidx,b,wfull);oracle_rows.append(dict(design=design,height_width=g*5,split=m,**s))
   if design=="spatial40":
    # Compact observed-grid held predictions; absolute densities at known A (not calibrated whole landscape).
    np.savez_compressed(O/"spatial40_held_profiles.npz",row=row,col=col,region=E["region"],regions=E["regions"],A=A,H=H,observed=P,model_names=np.array(list(models)),predicted=np.stack([pred[m] for m in models]).astype(np.float32),transform=E["transform"],epsg=E["epsg"],height_edges_m=E["height_edges_m"])
    meta=dict(driver="GTiff",width=shape[1],height=shape[0],count=16,dtype="float32",crs="EPSG:6933",transform=Affine(*E["transform"][:6]),nodata=-9999.,compress="DEFLATE",predictor=3,tiled=True,blockxsize=256,blockysize=256)
    for name,arr in [("predicted_V_PAVD",pred["V"]*A[:,None]/5),("residual_V_minus_observed_PAVD",(pred["V"]-P)*A[:,None]/5)]:
     p0=O/(name+".tif")
     with rasterio.open(p0,"w",**meta) as dst:
      for j in range(16):
       band=np.full(shape,-9999.,dtype=np.float32);band[row,col]=arr[:,j];dst.write(band,j+1);dst.set_band_description(j+1,f"{name}_{5*j}_{5*j+5}m")
      dst.update_tags(estimand="conditional observed-summary profile reconstruction, spatial40 held predictions",units="m2/m3",not_animal_use="true")
     with rasterio.open(p0) as src:
      req(src.shape==shape and src.count==16 and src.crs.to_epsg()==6933,"raster")
      for j in range(16):
       b0=src.read(j+1);req(np.array_equal(b0[row,col],arr[:,j].astype(np.float32)) and int((b0!=-9999).sum())==n,"raster readback")
    map_written=True
 print("FD42 complete design",design,flush=True)
pd.DataFrame(scores).to_csv(O/"scores.csv",index=False);pd.DataFrame(contrasts).to_csv(O/"contrasts.csv",index=False);pd.DataFrame(perband).to_csv(O/"per_band_region.csv",index=False);pd.DataFrame(oracle_rows).to_csv(O/"coarse_reconstruction.csv",index=False);pd.DataFrame(comp).to_csv(O/"compression_JS.csv",index=False)
def gate():
 if len(scores)!=3*3*6:return False
 aa=[r for r in contrasts if r["model"]=="V" and r["baseline"] in ["N","HA"]]
 if len(aa)!=18 or not all(r["gain"]>0 and r["omit_region_min"]>0 for r in aa):return False
 return all((r["positive_regions"]>=4 if r["design"].startswith("region") else r["positive_folds"]>=4) for r in aa if r["lam"]==.1)
R.update(status="COMPLETE_PHYSICAL_PROFILE_RECONSTRUCTION" if len(scores)==54 else "PARTIAL_SUPPORT",native_cells=n,regions=regs,features=features,support=support,scores=scores,contrasts=contrasts,compression=comp,coarse_reconstruction=oracle_rows,fold_metadata=foldmeta,band_primary=[r for r in perband if r["design"]=="spatial40" and r["model"] in ["HA","V","S"]],max_numeric_error=err,gate=gate(),map_written=map_written,limits="Known summaries conditional reconstruction; PAVD not solid volume or animal use. All data from same forest-screened atlas; no independent ecological evidence.")
(O/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("FD42_RESULT "+json.dumps({k:v for k,v in R.items() if k not in ["band_primary","fold_metadata"]},allow_nan=False),flush=True)
