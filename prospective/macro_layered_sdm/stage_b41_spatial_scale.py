import pathlib,hashlib
base=pathlib.Path(__file__).with_name("stage_b39_macro_structural_functional.py")
b=base.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="f9a9f6fbd77150ccc9bd91c9895280c1d1539778"
prefix=b.decode().split("\nsettings=[",1);assert len(prefix)==2
exec(compile(prefix[0],str(base),"exec"),globals())
assert len(names)==264 and family is not None
outcomes=["mean_AR","mean_WL"];labels=["within2","between2_within4","between4_within8","between8"];sizes=[2,4,8]
A41={"identity_checks":0,"max_covariance_error":0.,"max_orthogonality_error":0.,"max_slope_replay_error":0.,"max_group_mean_error":0.,"max_null_error":0.,"max_ridge_error":0.}
def check(k,e,tol=1e-9):
 e=float(abs(e));A41[k]=max(A41[k],e);A41["identity_checks"]+=1;assert e<tol,(k,e)
def tile(df,size,shift=0):
 return np.array([str((r+shift)//size)+":"+str((c+shift)//size) for r,c in zip(df.row,df.col)])
def project_group(a,w,ids):
 a=np.asarray(a);uni,inv,n=np.unique(ids,return_inverse=True,return_counts=True)
 mass=np.bincount(inv,weights=w)
 if a.ndim==1:
  means=np.bincount(inv,weights=w*a)/mass;v=means[inv]
  for j in np.linspace(0,len(uni)-1,min(12,len(uni)),dtype=int):
   k=inv==j;check("max_group_mean_error",means[j]-np.sum(w[k]*a[k])/w[k].sum())
 else:
  means=np.column_stack([np.bincount(inv,weights=w*a[:,k])/mass for k in range(a.shape[1])]);v=means[inv]
 return v,{"groups":len(uni),"singletons":int((n==1).sum()),"parents":len(a)}
def parts(a,w,df,shift=0):
 av=[];support={}
 for size in sizes:
  p,s=project_group(a,w,tile(df,size,shift));av.append(p);support[str(size)]=s
 return np.stack([a-av[0],av[0]-av[1],av[1]-av[2],av[2]],axis=1),support
def scale(a,w):
 mu=w@a;sd=np.sqrt(w@((a-mu)**2));assert (sd>1e-12).all() if isinstance(sd,np.ndarray) else sd>1e-12
 return (a-mu)/sd
def get_controls(df):
 a=matrix(df);return a[:,[0,1,2,3,4,5,7]]
def means(M,z):
 return (M@z)/np.asarray(M.sum(1)).ravel()[:,None]
def decompose(df,Y,shift=0,weight_size=5):
 design={};results={}
 for reg in sorted(df.region.unique()):
  i=np.flatnonzero(df.region.to_numpy()==reg);sub=df.iloc[i];w,_=block_weights(sub,weight_size)
  x=scale(sub.within.to_numpy(),w);yy=scale(Y[i],w)
  C=np.c_[np.ones(len(i)),scale(get_controls(sub),w)];sw=np.sqrt(w);inv=np.linalg.pinv(C*sw[:,None])*sw[None,:]
  resid=lambda a:a-C@(inv@a)
  xr=resid(x);yr=resid(yy);den=w@(xr*xr);assert den>1e-12
  xp,support=parts(xr,w,sub,shift);yp,_=parts(yr,w,sub,shift)
  check("max_covariance_error",np.max(abs(xp.sum(1)-xr)))
  check("max_covariance_error",np.max(abs(yp.sum(1)-yr)))
  cross=xp.T@(w[:,None]*xp);diag=np.diag(cross)
  check("max_orthogonality_error",np.max(abs(cross-np.diag(diag))))
  check("max_covariance_error",diag.sum()-den)
  # Each row is a linear functional of region-standardized y, after controls.
  L=(w[:,None]*resid(xp)).T/den
  v=L@yy
  direct=np.einsum("ik,ikt,i->kt",xp,yp,w)/den
  check("max_covariance_error",np.max(abs(v-direct)))
  check("max_covariance_error",np.max(abs(v.sum(0)-(xr*w)@yr/den)))
  reg_full=np.linalg.lstsq(np.c_[C,x]*sw[:,None],yy*sw[:,None],rcond=None)[0][-1]
  check("max_slope_replay_error",np.max(abs(v.sum(0)-reg_full)))
  design[reg]=(i,w,L)
  results[reg]={"parents":len(i),"support":support,"x_residual_variance":float(den),"entropy_variance_share":(diag/den).tolist(),"contributions":v.T.tolist(),"total":v.sum(0).tolist()}
 a=np.array([v["contributions"] for v in results.values()])
 return {"regional":results,"mean":a.mean(0).tolist(),"total":a.mean(0).sum(1).tolist(),"variance_share":np.mean([v["entropy_variance_share"] for v in results.values()],0).tolist(),"omit":{k:np.delete(a,i,axis=0).mean(0).tolist() for i,k in enumerate(results)}},design
df,M=aggregate(inside,P,10);Y=means(M,Z[:,:2])
assert len(df)==3282 and int(df.native_n.sum())==142370 and int((np.asarray(M.sum(0)).ravel()>0).sum())==213
settings={}
settings["primary"],design=decompose(df,Y)
expected=np.array([-.6699735439485213,-.5046408812605654])
check("max_slope_replay_error",np.max(abs(np.array(settings["primary"]["total"])-expected)),1e-10)
settings["shift1"],_=decompose(df,Y,1,5)
settings["block8"],_=decompose(df,Y,0,8)
dc,Mc=aggregate(inside,PC,10)
assert df[["region","row","col","native_n"]].equals(dc[["region","row","col","native_n"]]) and (M!=Mc).nnz==0
settings["centered"],_=decompose(dc,Y)
for k,v in settings.items():print("B41_SCALE",k,json.dumps({"mean":v["mean"],"total":v["total"],"variance_share":v["variance_share"]}),flush=True)
# Fixed permutations; each draw uses the same two-dimensional trait vectors.
obs=np.array(settings["primary"]["mean"]);nn=len(names);rng=np.random.default_rng(20261204);null={};null_rows=[]
for name,cls in [("genus",genus),("family",family)]:
 groups=[np.flatnonzero(cls==a) for a in sorted(set(cls))];perms=[]
 for draw in range(1999):
  p=np.arange(nn)
  for g in groups:
   if len(g)>1:p[g]=rng.permutation(g)
  perms.append(p)
 perms=np.array(perms)
 assert np.all(np.sort(perms,axis=1)==np.arange(nn))
 for g in groups:assert np.isin(perms[:,g],g).all()
 vals=[];k=np.asarray(M.sum(1)).ravel()
 for start in range(0,len(perms),64):
  p=perms[start:start+64];n=len(p)
  yy=(M@Z[p,:2].transpose(1,0,2).reshape(nn,-1))/k[:,None]
  r=[]
  for i,w,L in design.values():r.append((L@scale(yy[i],w)).T.reshape(n,2,4))
  v=np.mean(r,axis=0)
  if start==0:
   d,_=decompose(df,means(M,Z[p[0],:2]))
   check("max_null_error",np.max(abs(np.array(d["mean"])-v[0])))
  vals.extend(v.tolist())
 v=np.array(vals);assert v.shape==(1999,2,4) and np.isfinite(v).all()
 mu=v.mean(0);sd=v.std(0);assert (sd>0).all()
 T=(obs-mu)/sd;maxT=np.max(abs((v-mu)/sd),axis=(1,2));pa=(1+(maxT[:,None,None]>=abs(T)[None,:,:]).sum(0))/2000
 null[name]={"draws":len(v),"exchangeable":sum(len(g) for g in groups if len(g)>1),"mean":mu.tolist(),"sd":sd.tolist(),"q025":np.quantile(v,.025,axis=0).tolist(),"q975":np.quantile(v,.975,axis=0).tolist(),"deviation":T.tolist(),"p_maxT":pa.tolist()}
 for i,a in enumerate(v):
  for j,o in enumerate(outcomes):null_rows.append({"scheme":name,"draw":i,"outcome":o,**dict(zip(labels,a[j]))})
 print("B41_NULL",name,json.dumps(null[name]["p_maxT"]),flush=True)
pd.DataFrame(null_rows).to_csv(out/"null_scale.csv",index=False)
# Held 8x8 neighborhoods: environmental group means may use all held environmental covariates,
# never held response. Group means are weighted by fixed 8x8 weights, so no training/test mixing.
models={"C":list(range(7)),"CW":list(range(8)),"CS":list(range(7))+[8,9,10,11],"CBroad":list(range(7))+[11],"CLocal":list(range(7))+[8,9,10]}
folds=[];cv_support={}
for reg in sorted(df.region.unique()):
 i=np.flatnonzero(df.region.to_numpy()==reg);sub=df.iloc[i];w,ids=block_weights(sub,8);assert len(set(ids))>=5
 x=sub.within.to_numpy();xp,sup=parts(x,w,sub);check("max_covariance_error",np.max(abs(xp.sum(1)-x)))
 # Within8 components plus between8 mean. Components are nested inside held group.
 X=np.c_[get_controls(sub),x,xp];y=Y[i];cv_support[reg]=sup["8"]
 for blk in sorted(set(ids)):
  te0=ids==blk;tr0=~te0;tw,_=block_weights(sub.iloc[np.flatnonzero(tr0)],8)
  ymu=tw@y[tr0];ysd=np.sqrt(tw@((y[tr0]-ymu)**2));assert (ysd>1e-12).all()
  yt=(y[tr0]-ymu)/ysd;ye=(y[te0]-ymu)/ysd
  f={"region":reg,"block":blk,"n":int(te0.sum())}
  for model,cols in models.items():
   a=X[tr0][:,cols];q=X[te0][:,cols];mu=tw@a;sd=np.sqrt(tw@((a-mu)**2));assert (sd>1e-12).all()
   A=np.c_[np.ones(len(a)),(a-mu)/sd];Q=np.c_[np.ones(len(q)),(q-mu)/sd];regu=np.r_[0,np.full(len(cols),.05)]
   beta=np.linalg.solve(A.T@(tw[:,None]*A)+np.diag(regu),A.T@(tw[:,None]*yt))
   ref=np.linalg.lstsq(np.vstack([A*np.sqrt(tw)[:,None],np.diag(np.sqrt(regu))]),np.vstack([yt*np.sqrt(tw)[:,None],np.zeros((len(regu),2))]),rcond=None)[0]
   check("max_ridge_error",np.max(abs(beta-ref)))
   f[model]=np.mean((ye-Q@beta)**2,axis=0).tolist()
  folds.append(f)
pairs=[("C","CW"),("C","CS"),("CW","CS"),("C","CBroad"),("C","CLocal"),("CBroad","CS"),("CLocal","CS")]
cv={}
for j,name in enumerate(outcomes):
 ans={}
 for a,b in pairs:
  r={}
  for reg in cv_support:
   gain=np.array([f[a][j]-f[b][j] for f in folds if f["region"]==reg])
   r[reg]={"gain":float(gain.mean()),"positive":int((gain>0).sum()),"blocks":len(gain)}
  ans[a+"_"+b]={"gain":float(np.mean([v["gain"] for v in r.values()])),"positive_regions":sum(v["gain"]>0 for v in r.values()),"positive_blocks":sum(v["positive"] for v in r.values()),"blocks":len(folds),"regional":r}
 cv[name]=ans
pd.DataFrame([{"region":f["region"],"block":f["block"],"n":f["n"],"outcome":o,**{m:f[m][j] for m in models}} for f in folds for j,o in enumerate(outcomes)]).to_csv(out/"held_scale_scores.csv",index=False)
tests=[]
for i,o in enumerate(outcomes):
 for j,label in enumerate(labels):
  sgn=np.sign(obs[i,j]);reg=[v["contributions"][i][j] for v in settings["primary"]["regional"].values()]
  sens={k:v["mean"][i][j] for k,v in settings.items() if k!="primary"}
  pa={k:v["p_maxT"][i][j] for k,v in null.items()}
  conditions={"regions":sum(np.sign(a)==sgn for a in reg)>=4,"sensitivity":all(np.sign(a)==sgn for a in sens.values()),"restricted_nulls":all(a<=.05 for a in pa.values()),"deviation_sign":all(np.sign(v["deviation"][i][j])==sgn for v in null.values())}
  tests.append({"outcome":o,"component":label,"value":float(obs[i,j]),"regions_same_sign":int(sum(np.sign(a)==sgn for a in reg)),"sensitivity":sens,"p_maxT":pa,"conditions":conditions,"eligible":all(conditions.values())})
report={"source":source,"parents":len(df),"native":int(df.native_n.sum()),"taxa":213,"outcomes":outcomes,"components":labels,"settings":settings,"null":null,"cv":cv,"cv_support":cv_support,"tests":tests,"audit":A41,"limits":"Fixed mapped range support; weighted residual covariance partition, not a realized ecological response scale or causal effect."}
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__))))
print("B41_RESULT",json.dumps(report,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__))),flush=True)
