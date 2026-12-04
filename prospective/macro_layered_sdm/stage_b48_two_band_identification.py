import pathlib,hashlib
base44=pathlib.Path(__file__).with_name("stage_b44_map_source.py")
b=base44.read_bytes()
assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="2c7955e202d22a38d4a26e521f4d365e867f3e83"
pre=b.decode().split("\nreport={",1);assert len(pre)==2
exec(compile(pre[0],str(base44),"exec"),globals())
from scipy.special import expit
from scipy.stats import spearmanr
from scipy.optimize import linprog
assert len(ci)==160 and primary.sum()==2172 and strict.sum()==1948
assert int(df0.loc[primary,"native_n"].sum())==99231
assert int(rawmaps["primary"][0][primary].sum())==31605 and int(rawmaps["primary"][1][primary].sum())==25941
assert [int(q[primary].any(0).sum()) for q in rawmaps["primary"]]==[130,123]
z=Z[ci,:2];assert z.shape==(160,2)
d0=df0.loc[primary].reset_index(drop=True)
# Fixed primary entropy standardization, never fit against a response.
v=d0.within.to_numpy();ent_z=np.zeros(len(d0));w0=np.zeros(len(d0))
for rg in sorted(d0.region.unique()):
 i=np.flatnonzero(d0.region.to_numpy()==rg);w,_=block_weights(d0.iloc[i],5);mu=w@v[i];sd=np.sqrt(w@((v[i]-mu)**2));assert sd>0
 ent_z[i]=np.clip((v[i]-mu)/sd,-2,2);w0[i]=w/len(set(d0.region))
assert abs(w0.sum()-1)<1e-12
e0=np.zeros(len(df0));e0[primary]=ent_z
L2=np.log(2.)
settings={"primary":(1,1,0,0),"weak":(1,.5,0,0),"null":(1,0,0,0),"reverse":(1,-1,0,0),"AR":(0,1,0,0),"constant_up":(1,1,L2,0),"constant_down":(1,1,-L2,0),"entropy_up":(1,1,0,L2),"entropy_down":(1,1,0,-L2)}
Ks=[1.,1.25,1.5,2.,3.,4.]
audit48={"checks":0,"errors":{}}
def ck(k,x,tol=1e-9):
 e=float(np.max(np.abs(x)));audit48["errors"][k]=max(audit48["errors"].get(k,0.),e);audit48["checks"]+=1;assert e<tol,(k,e)
def design(d,m):
 n=m.sum(1).astype(float);w=m/n[:,None];mu=w@z
 centered=z[None,:,:]-mu[:,None,:]
 var=np.einsum("ij,ijk->ik",w,centered**2);fd=2*var.sum(1);assert (fd>1e-10).all()
 a=w[:,:,None]*centered
 return w,mu,a,fd
def nom(q,w,mu,a,fd):
 m=np.sum(w*q,1);assert np.all((m>0)&(m<1))
 cov=np.einsum("ij,ijk->ik",q,a)
 du=cov/m[:,None];dl=-cov/(1-m[:,None])
 u=mu+du;l=mu+dl;delta=u-l
 wu=w*q/m[:,None];wl=w*(1-q)/(1-m[:,None])
 fdu=2*(wu@(z*z)-(wu@z)**2).sum(1);fdl=2*(wl@(z*z)-(wl@z)**2).sum(1)
 between=2*(cov*cov).sum(1)/(m*(1-m))
 ck("total_fd_identity",m*fdu+(1-m)*fdl+between-fd)
 ck("upper_CWM_direct",u-wu@z);ck("lower_CWM_direct",l-wl@z)
 assert np.all((between>=-1e-10)&(between<=fd+1e-10))
 return {"mass":m,"C":cov,"delta":delta,"upper_CWM":u,"lower_CWM":l,"upper_FD":fdu,"lower_FD":fdl,"between_fraction":between/fd}
def box(logits,lk,w,a,fd):
 lo=expit(logits-lk);hi=expit(logits+lk)
 ml=(w*lo).sum(1);mh=(w*hi).sum(1)
 cl=np.sum(np.where(a>=0,a*lo[:,:,None],a*hi[:,:,None]),axis=1)
 ch=np.sum(np.where(a>=0,a*hi[:,:,None],a*lo[:,:,None]),axis=1)
 assert np.all(cl<=ch+1e-12) and np.all(ml<=mh+1e-12)
 dl=ml*(1-ml);dh=mh*(1-mh);dmin=np.minimum(dl,dh);dmax=np.where((ml<=.5)&(mh>=.5),.25,np.maximum(dl,dh))
 assert (dmin>0).all()
 vmin=np.where(cl>0,cl,np.where(ch<0,-ch,0.))
 vmax=np.maximum(abs(cl),abs(ch))
 low=2*(vmin*vmin).sum(1)/dmax/fd
 high=np.minimum(1.,2*(vmax*vmax).sum(1)/dmin/fd)
 assert np.all(low<=high+1e-10) and np.all(low>=-1e-12)
 return cl,ch,low,high,ml,mh,lo,hi
def tip(logits,w,a,fd,axis,nominal):
 # Exact sign robustness, allowing per-species observation distortion.
 left=np.zeros(len(w));right=np.full(len(w),np.log(64.))
 sign=np.sign(nominal["C"][:,axis]);nonzero=abs(nominal["C"][:,axis])>1e-12
 def still(lk):
  lo=expit(logits-lk[:,None]);hi=expit(logits+lk[:,None]);v=a[:,:,axis]
  cl=np.sum(np.where(v>=0,v*lo,v*hi),1)
  ch=np.sum(np.where(v>=0,v*hi,v*lo),1)
  return nonzero&np.where(sign>0,cl>1e-12,ch< -1e-12)
 censored=still(right)
 for _ in range(45):
  mid=(left+right)/2;ok=still(mid)
  left=np.where(ok,mid,left);right=np.where(ok,right,mid)
 assert np.all(~still(right)|censored)
 return np.where(nonzero,np.exp((left+right)/2),1.),censored
def weighted_quantile(x,w,p):
 ix=np.argsort(x,kind="stable");s=np.cumsum(w[ix]);return float(x[ix[np.searchsorted(s,p,side="left")]])
def summarize(d,metrics):
 per={};allw=np.zeros(len(d))
 for rg in sorted(d.region.unique()):
  i=np.flatnonzero(d.region.to_numpy()==rg);w,_=block_weights(d.iloc[i],5);allw[i]=w/len(set(d.region))
  per[rg]={k:float(w@x[i]) for k,x in metrics.items()}
 assert abs(allw.sum()-1)<1e-12
 return {"equal_region":{k:float(allw@x) for k,x in metrics.items()},"regions":per}
rows=[];report48={"source":{"B44_parent":2172,"strict_parent":1948,"candidate_taxa":160,"trait_reference":264,"original_source":source},"settings":{},"definitions":{"bands":"hypothetical relative lower/upper bands; not sampled heights","K":"hypothetical independent species-cell detection odds bound, not estimated","FD":"weighted with-replacement squared trait Rao; between-layer fraction is modeled sorting","bounds":"sharp covariance signs separately; conservative joint between fraction magnitude"}}
rng=np.random.default_rng(20261204)
for mode,sel in [("primary",primary),("strict_known",strict)]:
 d=df0.loc[sel].reset_index(drop=True);maps=rawmaps[mode]
 report48["settings"][mode]={};values={}
 for nm,mask0 in zip(["PHYLACINE","MDD"],maps):
  m=mask0[sel].astype(float);assert (m.sum(1)>=5).all()
  w,mu,a,fd=design(d,m)
  region_weights=np.zeros(len(d))
  for rg in sorted(d.region.unique()):
   i=np.flatnonzero(d.region.to_numpy()==rg);ww,_=block_weights(d.iloc[i],5);region_weights[i]=ww/len(set(d.region))
  ans={"parents":len(d),"taxa":int(m.any(0).sum()),"incidences":int(m.sum()),"scenarios":{}}
  for sn,(axis,beta,al,es) in settings.items():
   logits=np.broadcast_to(beta*z[:,axis],m.shape)+al+es*e0[sel,None]
   q=expit(logits);n=nom(q,w,mu,a,fd)
   if sn=="null":
    ck("null_sorting",n["between_fraction"]);ck("null_upper_FD",n["upper_FD"]-fd);ck("null_lower_FD",n["lower_FD"]-fd)
   # A shared detection shift cannot change rank of the chosen trait tilt.
   if beta:
    for shift in [-np.log(4),np.log(4)]:
     c0=np.einsum("ij,ijk->ik",expit(logits+shift),a)[:,axis]
     assert np.all(np.sign(beta)*c0>=-1e-12)
   values[nm,sn]=n["between_fraction"]
   common={"upper_mass":n["mass"],"FD_total":fd,"FD_upper":n["upper_FD"],"FD_lower":n["lower_FD"],"between_fraction":n["between_fraction"],"delta_AR":n["delta"][:,0],"delta_WL":n["delta"][:,1]}
   s={"nominal":summarize(d,common),"K":{}}
   prev=None
   for K in Ks:
    cl,ch,lo,hi,ml,mh,ql,qh=box(logits,np.log(K),w,a,fd)
    cv=n["C"];bf=n["between_fraction"]
    assert np.all(cl<=cv+1e-10) and np.all(ch>=cv-1e-10)
    assert np.all(lo<=bf+1e-10) and np.all(hi>=bf-1e-10)
    if K==1:
     ck("K1_cov_min",cl-cv);ck("K1_cov_max",ch-cv);ck("K1_fraction_min",lo-bf);ck("K1_fraction_max",hi-bf)
    if prev is not None:
     assert np.all(cl<=prev[0]+1e-12) and np.all(ch>=prev[1]-1e-12)
     assert np.all(lo<=prev[2]+1e-12) and np.all(hi>=prev[3]-1e-12)
    prev=(cl,ch,lo,hi)
    # Independent linear program for selected cells and both trait axes;
    # small cells also enumerate every endpoint combination.
    if sn=="primary":
     for j in np.linspace(0,len(d)-1,15,dtype=int):
      ix=np.flatnonzero(m[j]);bounds=list(zip(ql[j,ix],qh[j,ix]))
      for t in range(2):
       c=a[j,ix,t];aa=linprog(c,bounds=bounds,method="highs");bb=linprog(-c,bounds=bounds,method="highs")
       assert aa.success and bb.success
       ck("linear_bound_min",aa.fun-cl[j,t]);ck("linear_bound_max",-bb.fun-ch[j,t])
       if len(ix)<=10:
        bits=((np.arange(1<<len(ix))[:,None]>>np.arange(len(ix)))&1)
        vv=np.where(bits,qh[j,ix],ql[j,ix]);cvv=vv@c
        ck("enumeration_min",cvv.min()-cl[j,t]);ck("enumeration_max",cvv.max()-ch[j,t])
      # Random admissible q, direct nominal decomposition stays within bounds.
      for _ in range(3):
       vq=ql[j]+rng.random(len(ci))*(qh[j]-ql[j])
       cv0=vq@a[j];mass=w[j]@vq;f=2*(cv0@cv0)/(mass*(1-mass))/fd[j]
       assert lo[j]-1e-10<=f<=hi[j]+1e-10
       audit48["checks"]+=1
    metrics={"between_fraction_lower":lo,"between_fraction_upper":hi,"upper_mass_lower":ml,"upper_mass_upper":mh}
    for t,trait in enumerate(["AR","WL"]):
     metrics[trait+"_strict_positive"]=(cl[:,t]>1e-12).astype(float)
     metrics[trait+"_strict_negative"]=(ch[:,t]<-1e-12).astype(float)
     metrics[trait+"_zero_feasible"]=((cl[:,t]<=1e-12)&(ch[:,t]>=-1e-12)).astype(float)
    s["K"][str(K)]=summarize(d,metrics)
    for j,r0 in d.iterrows():
     rows.append((mode,nm,sn,K,r0.region,int(r0.row),int(r0.col),int(m[j].sum()),float(n["mass"][j]),float(fd[j]),float(n["upper_FD"][j]),float(n["lower_FD"][j]),float(n["between_fraction"][j]),float(lo[j]),float(hi[j]),float(n["delta"][j,0]),float(n["delta"][j,1]),float(cl[j,0]),float(ch[j,0]),float(cl[j,1]),float(ch[j,1]),float(ml[j]),float(mh[j])))
   if sn=="primary":
    t,cens=tip(logits,w,a,fd,axis,n)
    s["tip_K"]={"weighted_q25":weighted_quantile(t,region_weights,.25),"weighted_median":weighted_quantile(t,region_weights,.5),"weighted_q75":weighted_quantile(t,region_weights,.75),"censored_fraction":float(region_weights@cens),"min":float(t.min()),"max":float(t.max())}
    for K in Ks:
     robust=(t>K+1e-9)|cens
     expected=s["K"][str(K)]["equal_region"]["WL_strict_positive"]
     ck("tip_vs_sign_fraction",float(region_weights@robust)-expected)
   ans["scenarios"][sn]=s
   print("B48_SCENARIO",mode,nm,sn,json.dumps({"nominal":s["nominal"]["equal_region"],"K2":s["K"]["2.0"]["equal_region"],"tip":s.get("tip_K")}),flush=True)
  report48["settings"][mode][nm]=ans
 agreement={}
 for sn in settings:
  a0=values["PHYLACINE",sn];b0=values["MDD",sn]
  if sn=="null":agreement[sn]={"spearman":None,"top10_jaccard":None,"reason":"constant theoretical zero sorting"};continue
  rho=float(spearmanr(a0,b0).statistic)
  n10=math.ceil(.1*len(a0));ix=set(np.argsort(-a0,kind="stable")[:n10]);iy=set(np.argsort(-b0,kind="stable")[:n10])
  agreement[sn]={"spearman":rho,"top10_jaccard":len(ix&iy)/len(ix|iy),"mean_absolute_difference":float(np.mean(abs(a0-b0)))}
 report48["settings"][mode]["agreement"]=agreement
cols=["support","source","scenario","K","region","parent_row","parent_col","mapped_richness","nominal_upper_mass","total_FD","upper_FD","lower_FD","nominal_between_fraction","between_lower","between_upper","delta_AR","delta_WL","cov_AR_lower","cov_AR_upper","cov_WL_lower","cov_WL_upper","upper_mass_lower","upper_mass_upper"]
pd.DataFrame(rows,columns=cols).to_csv(out/"parent_two_band_scenarios.csv.gz",index=False,compression={"method":"gzip","mtime":0})
report48["audit"]=audit48;report48["source_census_checks"]=census_checks;report48["parent_output_rows"]=len(rows)
report48["decision"]="SCENARIO_ONLY_SHARP_SIGN_PARTIAL_IDENTIFICATION_NO_CALIBRATION"
(out/"result.json").write_text(json.dumps(report48,indent=2,allow_nan=False))
# Compact log contains all equal-region summaries; full region rows in artifact.
compact={"source":report48["source"],"audit":audit48,"source_census_checks":census_checks,"parent_output_rows":len(rows),"decision":report48["decision"],"settings":{}}
for mode,v in report48["settings"].items():
 compact["settings"][mode]={"agreement":v["agreement"]}
 for nm in ["PHYLACINE","MDD"]:
  u=v[nm];compact["settings"][mode][nm]={**{k:x for k,x in u.items() if k!="scenarios"},"scenarios":{k:{"nominal":x["nominal"]["equal_region"],"K":{kk:y["equal_region"] for kk,y in x["K"].items()},"tip_K":x.get("tip_K")} for k,x in u["scenarios"].items()}}
print("B48_RESULT",json.dumps(compact,allow_nan=False),flush=True)
