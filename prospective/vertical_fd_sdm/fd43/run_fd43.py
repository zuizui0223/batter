"""FD43: independent calibration partitions and exact simplex-bounded physical profiles."""
import pathlib,sys,json,zipfile,hashlib
p=pathlib.Path(__file__).resolve().parents[1]/"fd42"/"run_fd42.py"
prefix=p.read_text().split("# Explicit coarse compression JS identity.")[0]
assert "def rootfit(" in prefix and "def getfold(" in prefix
exec(compile(prefix,str(p),"exec"),globals())
from scipy.optimize import linprog
O=pathlib.Path("fd43_out");O.mkdir(exist_ok=True)
pin=I/"fd42.zip";req(hashlib.file_digest(pin.open("rb"),"sha256").hexdigest()=="a0ead3c1bbf7fbde677c99fc5854a978a54418123de346dda754eb3573a97f9a","FD42 ZIP pin")
with zipfile.ZipFile(pin) as z:
 req(z.testzip() is None,"FD42 CRC");hh=[x for x in z.namelist() if x=="result.json" or x.endswith("/result.json")];req(len(hh)==1,"FD42 receipt");prior=json.loads(z.read(hh[0]))
req(prior["native_cells"]==n and prior["regions"]==regs,"FD42 census")
arms={"H":1,"HA":2,"V":11};levels=[.9,.95];tol0=[0.,.02]
def write_checkpoint():
 (O/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
def wquant(a,w,q):
 a=np.asarray(a,float);req(a.ndim==1 and len(a)==len(w) and np.isfinite(a).all() and np.all(w>0),"quantile")
 o=np.argsort(a,kind="stable");v=a[o];u=w[o];s=np.cumsum(u)/u.sum();i=min(int(np.searchsorted(s,q,side="left")),len(v)-1)
 req(s[i]>=q-1e-12 and (i==0 or s[i-1]<=q+1e-12),"quantile bracket")
 return float(v[i])
def tighten(l,u):
 # All boxes contain the normalized prediction; simplex is nonempty.
 req(np.all(l>=-1e-12) and np.all(u<=1+1e-12) and np.all(l<=u+1e-12) and np.all(l.sum(1)<=1+1e-10) and np.all(u.sum(1)>=1-1e-10),"feasible box")
 ll=np.maximum(l,1-(u.sum(1)[:,None]-u));uu=np.minimum(u,1-(l.sum(1)[:,None]-l))
 req(np.all(ll<=uu+1e-10),"tightened interval");return ll,uu
def group_bounds(l,u,g):
 # Direct sharp group mass bounds on original box intersect simplex.
 ll=l.reshape(len(l),16//g,g).sum(2);uu=u.reshape(len(u),16//g,g).sum(2)
 a=np.maximum(ll,1-(u.sum(1)[:,None]-uu));b=np.minimum(uu,1-(l.sum(1)[:,None]-ll))
 req(np.all(a<=b+1e-10),"group bounds");return a,b
def cover(p,l,u):return (p>=l-1e-10)&(p<=u+1e-10)
def buffer(idx):
 m=np.zeros(shape,bool);m[row[idx],col[idx]]=True;return binary_dilation(m,structure=np.ones((3,3),bool))[row,col]
def summarize_w(x,w):return float(w@x)
def simplex_lp_check(l,u,aa,bb,mode):
 q=np.zeros(16)
 if mode=="difference":q[bb]=1;q[aa]=-1
 else:q[aa:bb]=1
 bounds=list(zip(l,u))
 v=linprog(q,A_eq=np.ones((1,16)),b_eq=[1.],bounds=bounds,method="highs")
 w=linprog(-q,A_eq=np.ones((1,16)),b_eq=[1.],bounds=bounds,method="highs")
 req(v.success and w.success,"LP")
 return np.array([v.fun,-w.fun])
# Deterministic unit tests of weighted quantiles and sharp bounds.
close(np.array(wquant(np.array([2.,0.,1.]),np.array([.2,.5,.3]),.8)),np.array(1.))
l0=np.zeros((1,16));u0=np.ones((1,16));lo0,hi0=tighten(l0,u0)
close(lo0,l0);close(hi0,u0)
close(simplex_lp_check(l0[0],u0[0],0,1,"difference"),np.array([-1.,1.]))
replay=[];support=[];calrows=[];scores=[];bands=[];regional=[];blockrows=[];groups=[];directions=[];lp_checks=0;map_written=False
rng=np.random.default_rng(20261205);audit_idx=rng.choice(n,32,replace=False)
for mode,grain in [("spatial",40),("spatial",80),("region",40)]:
 design=f"{mode}{grain}";keys,b,fs=getfold(grain,mode);allidx=np.arange(n);wfull=weights(allidx,b)
 req(all(f["ok"] for f in fs),"original fold support")
 prev=next(q for q in prior["support"] if q["design"]==design)
 req(prev["blocks"]==len(keys) and len(prev["folds"])==len(fs),"old support")
 for f,pf in zip(fs,prev["folds"]):
  req(f["tag"]==pf["fold"] and len(f["tr"])==pf["train"] and len(f["te"])==pf["test"],"original fold counts")
 # Exact original FD42 primary score replay, before any FD43 calibration.
 for m,j in arms.items():
  pp=np.full_like(P,np.nan)
  for f in fs:
   tr,te=f["tr"],f["te"];w=weights(tr,b);pp[te]=rootfit(X[:,:j],tr,te,w,.1,w@P[tr])[0]
  req(np.isfinite(pp).all(),"replay complete")
  s=wfull@metrics(P,pp,A);old=next(a for a in prior["scores"] if a["design"]==design and a["model"]==m and a["lam"]==.1)
  old0=np.array([old[k] for k in ["hellinger2","TV","W1_midpoint_m","PAVD_MSE"]])
  close(s,old0,1e-7);replay.append(dict(design=design,model=m,max_abs_error=float(np.max(abs(s-old0)))))
 del pp
 plan=[]
 for i,f in enumerate(fs):
  te=f["te"];ca0=fs[(i+1)%len(fs)]["te"];tb=buffer(te);ca=ca0[~tb[ca0]]
  cb=buffer(ca);mask=~tb&~cb&~np.isin(b,b[np.r_[te,ca0]]);tr=np.flatnonzero(mask)
  req(not (set(b[tr])&set(b[ca]) or set(b[tr])&set(b[te]) or set(b[ca])&set(b[te])),"three-way block leak")
  req(not np.any(tb[ca]) and not np.any(tb[tr]) and not np.any(cb[tr]),"buffer leak")
  parts=[tr,ca,te];nr=[len(set(regcode[x])) for x in parts];nb=[len(set(b[x])) for x in parts]
  ok=min(map(len,parts))>=300 and min(nb)>=20 and nr[0]>=3 and (mode=="region" or nr==[6,6,6])
  support.append(dict(design=design,fold=f["tag"],calibration_fold=fs[(i+1)%len(fs)]["tag"],fit=len(tr),calibration=len(ca),test=len(te),fit_blocks=nb[0],cal_blocks=nb[1],test_blocks=nb[2],fit_regions=nr[0],cal_regions=nr[1],test_regions=nr[2],admitted=bool(ok)))
  plan.append((f["tag"],tr,ca,te,ok))
 if not all(a[-1] for a in plan):print("FD43 SUPPORT_STOP",design,flush=True);continue
 # All scores evaluated on same outer test partition; each model independently calibrated.
 for m,j in arms.items():
  pred=np.full_like(P,np.nan);lmar={q:np.full_like(P,np.nan) for q in levels};umar={q:np.full_like(P,np.nan) for q in levels}
  lj={q:np.full_like(P,np.nan) for q in levels};uj={q:np.full_like(P,np.nan) for q in levels}
  for tag,tr,ca,te,ok in plan:
   w=weights(tr,b);wc=weights(ca,b);x=np.r_[ca,te];pr,fb,zc=rootfit(X[:,:j],tr,x,w,.1,w@P[tr])
   pc,pt=pr[:len(ca)],pr[len(ca):];pred[te]=pt
   scale=np.maximum(np.sqrt(w@((P[tr]-w@P[tr])**2)),.005)
   residual=abs(P[ca]-pc);norm=np.max(residual/scale,axis=1)
   previous=None
   for q in levels:
    rad=np.array([wquant(residual[:,k],wc,q) for k in range(16)])
    r=wquant(norm,wc,q);jr=r*scale
    if previous is not None:req(np.all(rad>=previous[0]-1e-12) and r>=previous[1]-1e-12,"nested levels")
    previous=(rad,r)
    lmar[q][te]=np.maximum(0,pt-rad);umar[q][te]=np.minimum(1,pt+rad)
    lo,hi=np.maximum(0,pt-jr),np.minimum(1,pt+jr)
    lj[q][te]=lo;uj[q][te]=hi
    calrows.append(dict(design=design,model=m,fold=tag,level=q,scale=scale.tolist(),marginal_radius=rad.tolist(),joint_multiplier=r,joint_radius=jr.tolist(),cal_joint_coverage=float(wc@(norm<=r+1e-10)),cal_marginal_coverage=(wc@(residual<=rad+1e-10)).tolist(),fallback=fb,zero_columns=zc))
  req(np.isfinite(pred).all(),"all predictions")
  point=wfull@metrics(P,pred,A)
  for q in levels:
   lm,um=lmar[q],umar[q];lo,hi=lj[q],uj[q];ll,uu=tighten(lo,hi)
   req(np.isfinite(ll).all() and np.all((pred>=ll-1e-10)&(pred<=uu+1e-10)),"prediction in simplex box")
   mc=cover(P,lm,um);jc=cover(P,ll,uu);allc=jc.all(1)
   req(np.array_equal(allc,cover(P,lo,hi).all(1)),"simplex coverage equivalence")
   wi=uu-ll;mw=um-lm
   sc=dict(design=design,model=m,level=q,sites=n,point_hellinger2=float(point[0]),point_TV=float(point[1]),point_W1_m=float(point[2]),point_PAVD_RMSE=float(np.sqrt(point[3])),joint_coverage=float(wfull@allc),mean_band_marginal_coverage=float(np.mean(wfull@mc)),mean_joint_band_coverage=float(np.mean(wfull@jc)),mean_joint_width=float(np.mean(wfull@wi)),mean_marginal_width=float(np.mean(wfull@mw)),mean_joint_PAVD_width=float(np.mean(wfull@(wi*A[:,None]/5))))
   scores.append(sc)
   for k0 in range(16):
    nz=P[:,k0]>1e-12;mass=float(wfull@nz)
    bands.append(dict(design=design,model=m,level=q,lower_m=k0*5,upper_m=(k0+1)*5,observed_mean=float(wfull@P[:,k0]),nonzero_mass=mass,marginal_coverage=float(wfull@mc[:,k0]),joint_band_coverage=float(wfull@jc[:,k0]),joint_width=float(wfull@wi[:,k0]),marginal_width=float(wfull@mw[:,k0]),joint_PAVD_width=float(wfull@(wi[:,k0]*A/5)),joint_nonzero_coverage=float(wfull[nz]@jc[nz,k0]/mass) if mass>0 else None))
   for r in regs:
    ix=np.flatnonzero(region==r);wr=weights(ix,b)
    regional.append(dict(design=design,model=m,level=q,region=r,sites=len(ix),joint_coverage=float(wr@allc[ix]),mean_joint_width=float(np.mean(wr@wi[ix])),mean_marginal_coverage=float(np.mean(wr@mc[ix])),band_joint_coverage=(wr@jc[ix]).tolist(),band_mean_width=(wr@wi[ix]).tolist()))
   for bi in range(len(keys)):
    ix=np.flatnonzero(b==bi);blockrows.append(dict(design=design,model=m,level=q,block=sha(("FD43|"+str(grain)+"|"+":".join(map(str,keys[bi]))).encode())[:20],region=regs[keys[bi,0]],sites=len(ix),joint_coverage=float(allc[ix].mean()),mean_joint_width=float(wi[ix].mean())))
   for g in [2,4]:
    a0,b0=group_bounds(lo,hi,g);truth=P.reshape(n,16//g,g).sum(2);cv=cover(truth,a0,b0)
    req(np.all(cv[allc]),"coarse coverage implication")
    for k0 in range(16//g):
     groups.append(dict(design=design,model=m,level=q,height_width=5*g,lower_m=k0*5*g,upper_m=(k0+1)*5*g,coverage=float(wfull@cv[:,k0]),mean_width=float(wfull@(b0[:,k0]-a0[:,k0])),mean_true_mass=float(wfull@truth[:,k0])))
   # Sharp adjacent contrast bounds. Each coordinate endpoint can be jointly attained for opposite-signed pair.
   dl=ll[:,1:]-uu[:,:-1];du=uu[:,1:]-ll[:,:-1];truth=P[:,1:]-P[:,:-1]
   req(np.all(dl<=du+1e-10) and np.all(cover(truth,dl,du)[allc]),"difference coverage")
   for t0 in tol0:
    sig=np.where(dl>t0+1e-12,1,np.where(du<-t0-1e-12,-1,0))
    for k0 in range(15):
     live=sig[:,k0]!=0;wm=float(wfull@live);correct=(sig[:,k0]*truth[:,k0]>t0+1e-12)&live
     directions.append(dict(design=design,model=m,level=q,tolerance=t0,lower_band_m=k0*5,upper_band_m=(k0+1)*5,call_rate=wm,called=int(live.sum()),correct_beyond_tolerance=float(wfull@correct/wm) if wm>0 else None,false_direction_fraction=float(wfull@((sig[:,k0]*truth[:,k0]<-1e-12)&live)/wm) if wm>0 else None,true_beyond_tolerance=float(wfull@(abs(truth[:,k0])>t0+1e-12)),mean_difference_width=float(wfull@(du[:,k0]-dl[:,k0]))))
    live=sig!=0;wm=float(np.mean(wfull@live));cor=float(np.mean(wfull@((sig*truth>t0+1e-12)&live)));bad=float(np.mean(wfull@((sig*truth<-1e-12)&live)))
    directions.append(dict(design=design,model=m,level=q,tolerance=t0,lower_band_m="ALL",upper_band_m="ALL",call_rate=wm,called=int(live.sum()),correct_beyond_tolerance=cor/wm if wm>0 else None,false_direction_fraction=bad/wm if wm>0 else None,true_beyond_tolerance=float(np.mean(wfull@(abs(truth)>t0+1e-12))),mean_difference_width=float(np.mean(wfull@(du-dl)))))
   if q==.9:
    for ii0 in audit_idx:
     k0=int(ii0%15);expect=simplex_lp_check(lo[ii0],hi[ii0],k0,k0+1,"difference")
     close(expect,np.array([dl[ii0,k0],du[ii0,k0]]),1e-8);lp_checks+=2
     g=2 if ii0%2==0 else 4;k1=int(ii0%(16//g));a0,b0=group_bounds(lo[ii0:ii0+1],hi[ii0:ii0+1],g)
     expect=simplex_lp_check(lo[ii0],hi[ii0],k1*g,(k1+1)*g,"group")
     close(expect,np.array([a0[0,k1],b0[0,k1]]),1e-8);lp_checks+=2
   if design=="spatial40" and m=="V" and q==.9:
    np.savez_compressed(O/"spatial40_V90_joint.npz",row=row,col=col,region=E["region"],regions=E["regions"],height_edges_m=E["height_edges_m"],A=A,H=H,observed=P,predicted=pred.astype(np.float32),lower=ll.astype(np.float32),upper=uu.astype(np.float32),joint_covered=allc,transform=E["transform"],epsg=E["epsg"])
    meta=dict(driver="GTiff",width=shape[1],height=shape[0],count=16,dtype="float32",crs="EPSG:6933",transform=Affine(*E["transform"][:6]),nodata=-9999.,compress="DEFLATE",predictor=3,tiled=True,blockxsize=256,blockysize=256)
    for name,arr in [("V90_joint_lower_PAVD",ll*A[:,None]/5),("V90_joint_upper_PAVD",uu*A[:,None]/5)]:
     path=O/(name+".tif")
     with rasterio.open(path,"w",**meta) as dst:
      for k0 in range(16):
       band=np.full(shape,-9999.,np.float32);band[row,col]=arr[:,k0];dst.write(band,k0+1);dst.set_band_description(k0+1,f"{name}_{k0*5}_{(k0+1)*5}m")
      dst.update_tags(estimand="empirical calibration held-block prediction bound, conditional known total plant-area",nominal="0.90",units="m2/m3",coverage_not_guaranteed="true",not_animal_use="true")
     with rasterio.open(path) as src:
      req(src.count==16 and src.shape==shape and src.crs.to_epsg()==6933,"map")
      for k0 in range(16):
       v0=src.read(k0+1);req(np.array_equal(v0[row,col],arr[:,k0].astype(np.float32)) and int((v0!=-9999).sum())==n,"map readback")
    map_written=True
  print("FD43 COMPLETE",design,m,flush=True)
 R.update(status="RUNNING",replay=replay,support=support,scores=scores);write_checkpoint()
# Frozen utility screen (reported separately from joint coverage).
utility=[]
for width in [.025,.05,.1]:
 for mass in [.005,.01,.02]:
  good=[]
  for k0 in range(16):
   a=[v for v in bands if v["model"]=="V" and v["level"]==.9 and v["lower_m"]==5*k0]
   if len(a)==3 and all(v["marginal_coverage"]>=.9 and v["joint_band_coverage"]>=.9 and v["joint_width"]<=width and v["observed_mean"]>=mass for v in a):good.append(f"{k0*5}-{(k0+1)*5}")
  utility.append(dict(max_width=width,min_mean_mass=mass,bands=good,n=len(good)))
joint0=[a for a in scores if a["model"]=="V" and a["level"]==.9];reg0=[a for a in regional if a["model"]=="V" and a["level"]==.9]
gate=bool(len(joint0)==3 and len(reg0)==18 and all(a["joint_coverage"]>=.9 for a in joint0) and all(a["joint_coverage"]>=.85 for a in reg0))
for name,rows in [("scores",scores),("band_scores",bands),("region_scores",regional),("block_scores",blockrows),("coarse_bounds",groups),("adjacent_direction",directions),("calibration",calrows),("split_support",support)]:
 pd.DataFrame(rows).to_csv(O/(name+".csv"),index=False)
R.update(status="COMPLETE_EMPIRICAL_PROFILE_INTERVALS" if len(scores)==18 else "PARTIAL_SUPPORT",native_cells=n,replay=replay,support=support,scores=scores,band_scores=bands,regional=regional,groups=groups,directions=directions,calibration=calrows,utility=utility,lp_checks=lp_checks,max_numeric_error=err,global_joint_gate=gate,map_written=map_written,limits="Empirical conditional profile reconstruction intervals, not guaranteed coverage, measurement uncertainty, true canopy geometry, actual flight volume or animal-use uncertainty.")
write_checkpoint()
print("FD43_RESULT "+json.dumps({k:v for k,v in R.items() if k not in ["calibration","groups","directions","band_scores","regional"]}|{"primary_V_bands":[a for a in bands if a["model"]=="V" and a["level"]==.9],"primary_V_regions":[{k:v for k,v in a.items() if not k.startswith("band_")} for a in regional if a["model"]=="V" and a["level"]==.9],"all_direction_summary":[a for a in directions if a["lower_band_m"]=="ALL"],"coarse_mean":[dict(design=d,model=m,level=q,height_width=g,mean_width=float(np.mean([x["mean_width"] for x in groups if (x["design"],x["model"],x["level"],x["height_width"])==(d,m,q,g)]))) for d,m,q,g in sorted(set((x["design"],x["model"],x["level"],x["height_width"]) for x in groups))]},allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v)),flush=True)
