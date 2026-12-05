"""FD36B same-roster comparator and band extrapolation audit."""
import pathlib,sys,json,zipfile,hashlib
p=pathlib.Path(__file__).with_name("run_fd36.py")
prefix=p.read_text().split('models=["N","B","L","W","A","WA","T","U"]')[0]
assert 'plans=[]' in prefix and 'if DESIGN=="bands":plans=' in prefix
exec(compile(prefix,str(p),"exec"),globals())
OUT=pathlib.Path("fd36b_out");OUT.mkdir(exist_ok=True)
DIG={"spatial":"5541a433eddc15b3ba76ec548e7b604ee303b2482df32891b2e77a8633789c13","source_block":"3e86605744758a474e7b944c2187762cf394f9761a1324fe10b893fc52448d1c","bands":"a3c8faa6040863c6d9fde5d4512122dbb575b9b9ba634f5bfcf41f143be01a95"}
pin=pathlib.Path("fd36.zip");req(hashlib.file_digest(pin.open("rb"),"sha256").hexdigest()==DIG[DESIGN],"FD36 archive pin")
with zipfile.ZipFile(pin) as z:
 req(z.testzip() is None,"FD36 CRC");ss=[n for n in z.namelist() if n.endswith("result.json")];req(len(ss)==1,"receipt member");old=json.loads(z.read(ss[0]))
req(old["design"]==DESIGN and old["traits"]==report["traits"] and old["original"]==report["original"],"source replay")
prior={r["fold"]:r for r in old["folds"]};skip={r["fold"] for r in old["skips"]}
models=["N","species_B","species_R50"];pred=np.full((n,3),np.nan);foldrows=[];diag=[];refit_checks=[];valid=np.zeros(n,bool)
def refit(tr,te,tag,prior):
 cells=np.unique(np.r_[ca[tr],cb[tr]]);held=np.unique(np.r_[ca[te],cb[te]])
 mu=raw[cells].mean(0);sd=raw[cells].std(0);zero=sd<1e-12;scale=sd.copy();scale[zero]=1
 x=(raw-mu)/scale;x[:,zero]=0
 features=base+["R50"]
 req(len(features)==raw.shape[1],"feature names")
 def matrix(mask,prof):
  dx=x[ca[mask]]-x[cb[mask]]
  b0=(D0[mask,:,None]*dx[:,None,:-1]).reshape(mask.sum(),-1)
  if not prof:return b0
  rr=dx[:,-1]
  return np.c_[b0,Dl[mask]*rr[:,None],Df[mask]*rr[:,None],Da[mask]*rr[:,None]]
 w=v.weights(q,tr);wt=v.weights(q,te);dx=x[ca[te]]-x[cb[te]]
 for name in ["B","WA"]:
  X=matrix(tr,name=="WA");T=matrix(te,name=="WA")
  sol=minimize(v.objective,np.zeros(X.shape[1]),args=(X,w),jac=True,method="L-BFGS-B",options=dict(maxiter=400,ftol=1e-13,gtol=1e-8))
  z=T@sol.x;s=-np.logaddexp(0,-z);score=float(wt@s)
  error=abs(score-prior["primary_scores"][name]);req(error<1e-7,("FD36 refit score",error))
  d0=D0.shape[1];nb=d0*(raw.shape[1]-1)
  contrib=np.einsum("ni,ij,nj->nj",D0[te],sol.x[:nb].reshape(d0,-1),dx[:,:-1],optimize=True)
  r50=T[:,nb:]@sol.x[nb:] if name=="WA" else np.zeros(len(z))
  contrib=np.c_[contrib,r50];req(np.max(abs(contrib.sum(1)-z))<1e-8,"logit decomposition")
  refit_checks.append(dict(fold=tag,model=name,score=score,abs_replay_error=error,max_abs_logit=float(abs(z).max()),min_logit=float(z.min()),weighted_abs_logit=float(wt@abs(z))))
  for j,f in enumerate(features):
   z0=x[held,j];outside=(raw[held,j]<raw[cells,j].min()-1e-12)|(raw[held,j]>raw[cells,j].max()+1e-12)
   diag.append(dict(fold=tag,model=name,feature=f,train_sd=float(sd[j]),max_abs_test_z=float(abs(z0).max()),outside_fraction=float(outside.mean()),mean_abs_logit_contribution=float(wt@abs(contrib[:,j])),mean_signed_logit_contribution=float(wt@contrib[:,j])))
for tag,tr,te in plans:
 if tag in skip:continue
 req(tag in prior,"fold membership");o=prior[tag];req(int(tr.sum())==o["train"] and int(te.sum())==o["test"],"fold counts")
 req(not(valid&te).any(),"test overlap");valid|=te
 p=v.fit(q,tr,te)
 req(p.shape==(te.sum(),3) and np.isfinite(p).all(),"species comparator")
 pred[te]=p;w=v.weights(q,te);s=w@p
 foldrows.append(dict(fold=tag,train=int(tr.sum()),test=int(te.sum()),scores=dict(zip(models,map(float,s))),FD36_B=o["primary_scores"]["B"],FD36_WA=o["primary_scores"]["WA"]))
 if DESIGN=="bands":refit(tr,te,tag,o)
 print("FD36B fold",DESIGN,tag,dict(zip(models,map(float,s))),flush=True)
req(int(valid.sum())==old["scored_pairs"] and len(foldrows)==len(old["folds"]),"scored support")
w=v.weights(q,valid);s=w@pred[valid];req(abs(s[0]-old["scores"][0]["model_scores"]["N"])<1e-10,"neutral replay")
bb=q["block"][valid];rows=[]
for k in np.unique(bb):
 ii=bb==k;rows.append(dict(block=sha(("FD36block|"+str(int(k))).encode())[:16],pairs=int(ii.sum()),**dict(zip(models,map(float,np.average(pred[valid][ii],axis=0,weights=w[ii]))))))
pd.DataFrame(rows).to_csv(OUT/"block_scores.csv",index=False);pd.DataFrame(diag).to_csv(OUT/"scaling_diagnostics.csv",index=False)
dlt=pred[valid,2]-pred[valid,1];gs=np.array([np.average(dlt[bb==k],weights=w[bb==k]) for k in np.unique(bb)])
summary=dict(status="COMPLETE_DIAGNOSTIC",design=DESIGN,pairs=int(valid.sum()),blocks=len(gs),scores=dict(zip(models,map(float,s))),species_increment=float(s[2]-s[1]),positive_blocks=int((gs>1e-12).sum()),FD36_scores=old["scores"][0]["model_scores"],folds=foldrows,refit_checks=refit_checks,scaling=diag,limits="Post-outcome comparator on same support, not a rescue or independent validation.")
(OUT/"result.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n");print("FD36B_RESULT "+json.dumps(summary,allow_nan=False),flush=True)
