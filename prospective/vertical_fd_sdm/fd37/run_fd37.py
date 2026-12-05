"""FD37: fixed scaling, train-only environmental support, neutral fallback."""
import pathlib,sys,json,zipfile,hashlib
p=pathlib.Path(__file__).resolve().parents[1]/"fd36"/"run_fd36.py"
prefix=p.read_text().split('models=["N","B","L","W","A","WA","T","U"]')[0]
assert 'plans=[]' in prefix and 'if DESIGN=="bands":plans=' in prefix
exec(compile(prefix,str(p),"exec"),globals())
from scipy.spatial import cKDTree
OUT=pathlib.Path("fd37_out");OUT.mkdir(exist_ok=True)
DIG={"spatial":"5541a433eddc15b3ba76ec548e7b604ee303b2482df32891b2e77a8633789c13","source_block":"3e86605744758a474e7b944c2187762cf394f9761a1324fe10b893fc52448d1c","genus_block":"e07302bc5bc4e2a0b731983596a23e560e200e26ae06c143d5b2b1d11089e9d6","bands":"a3c8faa6040863c6d9fde5d4512122dbb575b9b9ba634f5bfcf41f143be01a95"}
p=pathlib.Path("fd36.zip");req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==DIG[DESIGN],"FD36 artifact")
with zipfile.ZipFile(p) as z:
 req(z.testzip() is None,"CRC FD36");f0=[a for a in z.namelist() if a.endswith("result.json")];req(len(f0)==1,"receipt");old=json.loads(z.read(f0[0]))
req(old["traits"]==report["traits"] and old["original"]==report["original"] and old["design"]==DESIGN,"FD36 roster")
prior={r["fold"]:r for r in old["folds"]};skip={r["fold"]:r for r in old["skips"]}
req(set(prior)|set(skip)==set(a[0] for a in plans) and not set(prior)&set(skip),"fold keys")
features=base+["R50"];req(len(features)==13 and raw.shape[1]==13,"features")
fi=np.array([j for j,s in enumerate(features) if s.startswith("worldcover_class_") or s=="R50"],int)
hi=features.index("GVSM_area_mean_RH98_m");req(len(fi)==6 and np.isfinite(raw).all() and np.all((raw[:,fi]>=-1e-8)&(raw[:,fi]<=1+1e-8)) and np.all(raw[:,hi]>=0),"physical units")
models=["N","B","L","W","A","WA"]
settings=[("O",.1),("F",.1),("P",.1),("P",.03),("P",.3)]
pred={k:np.full((n,len(models)),np.nan) for k in settings}
maxlogit={k:{m:0. for m in models} for k in settings}
foldid=np.full(n,-1,int);marg=np.zeros(n,bool);near=np.zeros(n,bool);foldrows=[];scaling=[];checks=0;maxerr=0.;maxgrad=0.
def close(v,w,tol=1e-9):
 global maxerr,checks
 v,w=np.asarray(v),np.asarray(w);req(v.shape==w.shape and np.array_equal(np.isnan(v),np.isnan(w)),"close shape")
 u=np.isfinite(v)&np.isfinite(w);er=float(np.max(abs(v[u]-w[u]))) if u.any() else 0.
 req(er<=tol,("replay discrepancy",er));maxerr=max(maxerr,er);checks+=v.size
def scale_for(sd,arm):
 s=sd.copy();s[s<1e-12]=1.
 if arm=="P":s[fi]=.1;s[hi]=10.
 if arm=="F":s[fi]=np.maximum(sd[fi],.05);s[hi]=max(sd[hi],5.)
 return s
def support_cells(cells,held,mu,sd):
 # Train labels not used; unique endpoint geometry and train-only leave-block reference.
 sc=scale_for(sd,"P");X=(raw-mu)/sc;xt=X[cells];xh=X[held]
 block=xy[cells]//200
 db=np.full(len(cells),np.nan)
 for bi in np.unique(block,axis=0):
  mm=np.all(block==bi,axis=1)
  req((~mm).any(),"other block")
  db[mm]=cKDTree(xt[~mm]).query(xt[mm],k=1)[0]/np.sqrt(len(features))
 req(np.isfinite(db).all(),"calibration distances")
 threshold=float(np.quantile(db,.95))
 dist,nn=cKDTree(xt).query(xh,k=1);dist=dist/np.sqrt(len(features))
 # Literal checks on first/last held endpoint; independently verify calibration distances.
 for k in sorted(set([0,len(held)-1])):
  close(np.array(dist[k]),np.array(np.min(np.linalg.norm(xt-xh[k],axis=1))/np.sqrt(len(features))))
 for k in sorted(set([0,len(cells)-1])):
  mm=~np.all(block==block[k],axis=1)
  close(np.array(db[k]),np.array(np.min(np.linalg.norm(xt[mm]-xt[k],axis=1))/np.sqrt(len(features))))
 outside=(raw[held]<raw[cells].min(0)-1e-10)|(raw[held]>raw[cells].max(0)+1e-10)
 good_range=~outside.any(1);good_near=dist<=threshold+1e-12
 return sc,outside,good_range,good_near,dist,threshold
def make(mask,x):
 dx=x[ca[mask]]-x[cb[mask]];r=dx[:,-1];base0=(D0[mask,:,None]*dx[:,None,:-1]).reshape(mask.sum(),-1)
 l=Dl[mask]*r[:,None];w=Df[mask]*r[:,None];a=Da[mask]*r[:,None]
 return {"B":base0,"L":np.c_[base0,l],"W":np.c_[base0,l,w],"A":np.c_[base0,l,a],"WA":np.c_[base0,l,w,a]}
def opt(X,T,w,lam):
 global maxgrad,checks
 X=np.ascontiguousarray(X);T=np.ascontiguousarray(T)
 def objective(c):
  z=X@c;return float(w@np.logaddexp(0,-z)+lam*(c@c)),X.T@(-w*expit(-z))+2*lam*c
 sol=minimize(objective,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options=dict(maxiter=400,ftol=1e-13,gtol=1e-8))
 g=float(np.max(abs(objective(sol.x)[1])));req(np.isfinite(sol.x).all() and g<2e-5,("gradient",g,sol.message));maxgrad=max(maxgrad,g)
 z=T@sol.x;req(np.isfinite(z).all(),"test finite");req(np.max(abs(expit(z)+expit(-z)-1))<1e-12,"swap invariance");checks+=len(z)
 return -np.logaddexp(0,-z),float(np.max(abs(z)))
for k,(tag,tr,te) in enumerate(plans):
 if tag in skip:
  req(int(tr.sum())==skip[tag]["train"] and int(te.sum())==skip[tag]["test"],"skipped fold counts")
  continue
 o=prior[tag];req(int(tr.sum())==o["train"] and int(te.sum())==o["test"],"fold counts")
 req(np.all(foldid[te]==-1) and not(set(b[tr])&set(b[te])),"test overlap")
 cells=np.unique(np.r_[ca[tr],cb[tr]]);held=np.unique(np.r_[ca[te],cb[te]]);req(not set(cells)&set(held),"endpoint leak")
 if DESIGN=="source_block":req(not(set(src[tr])&set(src[te])),"source leak")
 if DESIGN=="genus_block":
  hh=int(tag.split(":")[1]);req(not(np.any(ga[tr]==hh) or np.any(gb[tr]==hh)) and np.all(anchor[te]==hh),"genus leak")
 foldid[te]=k;mu=raw[cells].mean(0);sd=raw[cells].std(0);zero=sd<1e-12;w=v.weights(q,tr);wt=v.weights(q,te)
 sc,outside,goodrange,goodnear,dist,threshold=support_cells(cells,held,mu,sd)
 lookup=np.full(len(raw),-1,int);lookup[held]=np.arange(len(held));ia=lookup[ca[te]];ib=lookup[cb[te]];req(np.all(ia>=0)&np.all(ib>=0),"held lookup")
 marg[te]=goodrange[ia]&goodrange[ib];near[te]=goodnear[ia]&goodnear[ib]
 good=marg[te]&near[te]
 fr=dict(fold=tag,train=int(tr.sum()),test=int(te.sum()),train_cells=len(cells),held_cells=len(held),train_zero_columns=int(zero.sum()),threshold=threshold,held_distance_max=float(dist.max()),held_distance_median=float(np.median(dist)),raw_coverage=float(good.mean()),weighted_coverage=float(wt@good),marginal_coverage=float(wt@marg[te]),distance_coverage=float(wt@near[te]),fits=[])
 for j,name in enumerate(features):
  scaling.append(dict(fold=tag,feature=name,train_sd=float(sd[j]),physical_scale=float(sc[j]),outside_cell_fraction=float(outside[:,j].mean()),max_abs_physical_z=float(np.max(abs((raw[held,j]-mu[j])/sc[j])))))
 for arm in ["O","F","P"]:
  scale=scale_for(sd,arm);x=(raw-mu)/scale;x[:,zero]=0
  X=make(tr,x);T=make(te,x)
  for arm0,lam in settings:
   if arm0!=arm:continue
   ms=models if lam==.1 else ["N","B","L","A","WA"]
   pred[(arm,lam)][te,0]=-math.log(2)
   scores={"N":-math.log(2)};logs={"N":0.}
   for m in ms[1:]:
    z,maxz=opt(X[m],T[m],w,lam);pred[(arm,lam)][te,models.index(m)]=z;scores[m]=float(wt@z);logs[m]=maxz;maxlogit[(arm,lam)][m]=max(maxlogit[(arm,lam)][m],maxz)
    if arm=="O":close(np.array(scores[m]),np.array(o["primary_scores"][m]),1e-7)
   fr["fits"].append(dict(arm=arm,lam=lam,scores=scores,max_abs_logit=logs))
  del X,T
 foldrows.append(fr);print("FD37 fold",DESIGN,tag,"support",fr["weighted_coverage"],flush=True)
valid=foldid>=0;req(int(valid.sum())==old["scored_pairs"] and len(foldrows)==len(old["folds"]),"full replay")
w=v.weights(q,valid);bb=b[valid];ub=np.unique(bb);supported=(marg&near)[valid];req(np.isclose(w.sum(),1),"weights")
bm=np.array([w[bb==k].sum() for k in ub]);close(bm,np.full(len(ub),1/len(ub)))
cv=dict(pairs=int(valid.sum()),blocks=len(ub),providers=len(set(src[valid])),raw=float(supported.mean()),weighted=float(w@supported),supported_pairs=int(supported.sum()),supported_blocks=len(set(bb[supported])),supported_providers=len(set(src[valid][supported])),marginal_weighted=float(w@marg[valid]),distance_weighted=float(w@near[valid]),marginal_raw=float(marg[valid].mean()),distance_raw=float(near[valid].mean()))
summary=[];blockrows=[]
for arm,lam in settings:
 p=pred[(arm,lam)][valid];ms=models if lam==.1 else ["N","B","L","A","WA"];ix=[models.index(m) for m in ms]
 req(np.isfinite(p[:,ix]).all(),"score support")
 for policy in ["always","fallback"]+(["marginal_fallback","distance_fallback"] if arm=="P" and lam==.1 else []):
  z=p.copy()
  ok=np.ones(len(z),bool) if policy=="always" else supported if policy=="fallback" else marg[valid] if policy=="marginal_fallback" else near[valid]
  z[~ok]=-math.log(2)
  s={m:float(w@z[:,models.index(m)]) for m in ms}
  cond={}
  for name,mask in [("accepted",supported),("rejected",~supported)]:
   mass=float(w@mask)
   cond[name]={"weight":mass,"scores":{m:float(w[mask]@p[mask,models.index(m)]/mass) for m in ms} if mass>1e-14 else None}
  contrasts={}
  for new,old0 in [("A","L"),("A","B"),("A","N"),("WA","L"),("WA","B"),("WA","N"),("W","L"),("L","B"),("WA","A")]:
   if new not in ms or old0 not in ms:continue
   delta=z[:,models.index(new)]-z[:,models.index(old0)]
   g=np.array([np.average(delta[bb==k],weights=w[bb==k]) for k in ub]);mean=float(w@delta);close(np.array(mean),np.array(g.mean()))
   loo=(g.sum()-g)/(len(g)-1)
   fg=[]
   for k in np.unique(foldid[valid]):
    take=foldid[valid]==k
    # preserve the original fold-internal hierarchy; aggregate uses all held weights.
    wt=v.weights(q,valid&(foldid==k));fg.append(float(wt@delta[take]))
   contrasts[new+"_"+old0]=dict(gain=mean,positive_blocks=int((g>1e-12).sum()),blocks=len(g),positive_folds=int((np.array(fg)>1e-12).sum()),folds=len(fg),omit_block_min=float(loo.min()),omit_block_max=float(loo.max()))
  summary.append(dict(arm=arm,lam=lam,policy=policy,scores=s,conditional=cond,contrasts=contrasts,max_abs_logit=maxlogit[(arm,lam)]))
  if policy=="fallback":
   for m in ms:
    close(np.array(s[m]),np.array((cond["accepted"]["scores"][m]*cond["accepted"]["weight"] if cond["accepted"]["scores"] else 0)-(1-cond["accepted"]["weight"])*math.log(2)),1e-9)
  if lam==.1 and policy in ["always","fallback"]:
   for k in ub:
    take=bb==k;ww=w[take]/w[take].sum()
    blockrows.append(dict(arm=arm,policy=policy,block=sha(("FD37block|"+str(int(k))).encode())[:16],pairs=int(take.sum()),coverage=float(ww@supported[take]),**{m:float(ww@z[take,models.index(m)]) for m in ms}))
# Verify O pooled scores, not just fold scores.
o=next(a for a in summary if a["arm"]=="O" and a["policy"]=="always")
for m in models:close(np.array(o["scores"][m]),np.array(old["scores"][0]["model_scores"][m]),1e-7)
def get(arm,lam,policy):return next(a for a in summary if (a["arm"],a["lam"],a["policy"])==(arm,lam,policy))
P0=get("P",.1,"always");F0=get("F",.1,"always")
method_gain=P0["scores"]["WA"]-o["scores"]["WA"]
gate=cv["raw"]>=.8 and cv["weighted"]>=.8
for arm,lam in [("P",.1),("P",.03),("P",.3),("F",.1)]:
 for pol in ["always","fallback"]:
  r=get(arm,lam,pol);c=r["contrasts"]["A_L"]
  gate=gate and all(r["contrasts"][k]["gain"]>0 for k in ["A_L","A_B","A_N"])
  if arm=="P" and lam==.1:
   gate=gate and c["positive_folds"]>=math.ceil(.8*c["folds"]) and c["positive_blocks"]/c["blocks"]>=.6 and c["omit_block_min"]>0
   accepted=r["conditional"]["accepted"]["scores"]
   gate=gate and accepted is not None and accepted["A"]>accepted["L"] and accepted["A"]>accepted["N"]
pd.DataFrame(blockrows).to_csv(OUT/"block_scores.csv",index=False);pd.DataFrame(scaling).to_csv(OUT/"scaling.csv",index=False)
res=dict(status="COMPLETE_SUPPORT_DIAGNOSTIC",design=DESIGN,traits=report["traits"],coverage=cv,folds=foldrows,summary=summary,scaling=scaling,original_replay_max_error=maxerr,max_gradient=maxgrad,checks=checks,method_gain=method_gain,method_gain_floor=F0["scores"]["WA"]-o["scores"]["WA"],band_logit_reduced=bool(P0["max_abs_logit"]["WA"]<o["max_abs_logit"]["WA"]) if DESIGN=="bands" else None,gate=bool(gate),limits="Post-outcome archive diagnostic, no actual heights/occupancy, no independent ecological validation; support is label-blind heuristic, not conformal.")
(OUT/"result.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
print("FD37_RESULT "+json.dumps(res,allow_nan=False),flush=True)
