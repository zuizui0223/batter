"""FD36: trait transfer on fixed European recorded-label pairs."""
import pathlib,sys,hashlib,io,json,zipfile,importlib.util,math
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
ROOT=pathlib.Path(__file__).resolve().parents[2];OUT=pathlib.Path("fd36_out");OUT.mkdir(exist_ok=True)
DESIGN=sys.argv[1];assert DESIGN in ["spatial","source_block","genus_block","bands"]
def req(x,m):
 if not np.all(x):raise AssertionError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
PINS={
"wing.zip":("fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"),
"acoustic.zip":("81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4","candidate_table.csv","69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74"),
"phylo.zip":("a5d1f6621547da3ed843b1b01dab0493c3da717913f39e06867a26688cafea6b","phylogeny.npz","cb237a6d4d097b4b47c4ec376feb342ee519228f3b3821311952899f010a1753")}
def member(n):
 h,m,k=PINS[n];p=pathlib.Path(n);req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==h,"archive "+n)
 with zipfile.ZipFile(p) as z:
  req(z.testzip() is None,"CRC "+n);a=[x for x in z.namelist() if x==m or x.endswith("/"+m)];req(len(a)==1,"member "+m);b=z.read(a[0]);req(sha(b)==k,"member pin "+n);return b
spec=importlib.util.spec_from_file_location("v31",ROOT/"macro_community_fd"/"macro_fd_v31_within_landscape_structure.py");v=importlib.util.module_from_spec(spec);spec.loader.exec_module(v)
meta={};d,ns,base,_=v.broad(meta);q,orig=v.construct(d,ns,base,None,False);del d
expected=dict(pairs=69674,species=18,candidate_species=18,blocks=56,providers=52,squares100=116,endpoint_cells=2032,pair_groups=3346,pairs50=43444,pairs10=10125)
req(orig==expected,"V31 exact pair replay");print("FD36 original replay",orig,flush=True)
norm=lambda s:s.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
f=pd.read_csv(io.BytesIO(member("wing.zip")));f["name"]=norm(f["scientificName.iucn"]);f=f.set_index("name")
a=pd.read_csv(io.BytesIO(member("acoustic.zip")));a["name"]=norm(a.Species);a=a.set_index("name")
req(len(f)==280 and len(a)==329 and f.index.is_unique and a.index.is_unique,"trait source roster")
F=np.log(f[["AR","WL_N_m2","mass_g_physical"]]);A=np.log(a[["PF","Band","Call  Dur"]]);req(np.isfinite(F).all().all() and np.isfinite(A).all().all(),"finite traits")
F=(F-F.mean())/F.std(ddof=0);A=(A-A.mean())/A.std(ddof=0)
with np.load(io.BytesIO(member("phylo.zip")),allow_pickle=False) as z:
 tn=z["names"].astype(str).tolist();K0=z["cov"]
req(len(tn)==len(set(tn)) and K0.shape==(len(tn),len(tn)),"phylo keys")
nn=np.array([s.replace(" ","_") for s in ns]);valid=np.isin(nn,F.index)&np.isin(nn,A.index)&np.isin(nn,tn);keep=np.flatnonzero(valid);taxa=nn[keep];gen=np.array([s.split("_")[0] for s in taxa])
missing=[dict(species=s,wing=bool(s in F.index),acoustic=bool(s in A.index),phylo=bool(s in tn)) for s in nn[~valid]]
use=valid[q["sa"]]&valid[q["sb"]];old_to_new=np.full(len(nn),-1,int);old_to_new[keep]=np.arange(len(keep))
sa=old_to_new[q["sa"]];sb=old_to_new[q["sb"]];n=len(use);b=q["block"];src=q["src"];ca,cb=q["ca"],q["cb"];xy=q["xy"];raw=q["raw"]
# original 1-km endpoints, pair group IDs and weights kept on masked rows.
report=dict(design=DESIGN,original=orig,source_hashes=PINS,traits=dict(names=taxa.tolist(),missing=missing,species=len(taxa),genera=len(set(gen)),pairs=int(use.sum()),blocks=len(set(b[use])),providers=len(set(src[use]))),folds=[],skips=[],scores=[],status="SUPPORT_STOP",gate=False,limits="European fixed archive, conditional recorded label assignment; not actual occurrence/height or independent survey. No global transfer.")
def save():
 (OUT/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
def finish():
 save();print("FD36_RESULT "+json.dumps(report,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
if len(taxa)<10 or len(set(gen))<5 or use.sum()<5000 or len(set(b[use]))<30 or len(set(src[use]))<10:
 finish();sys.exit(0)
def scaled(t):
 z=t.loc[taxa].to_numpy(float);z=z-z.mean(0);ss=np.sqrt(np.mean(np.sum(z*z,axis=1)));req(ss>0,"trait scale");return z/ss
Zf=scaled(F);Za=scaled(A);ix=[tn.index(s) for s in taxa];K=K0[np.ix_(ix,ix)];K=K/np.diag(K).mean();req(np.allclose(K,K.T,rtol=0,atol=1e-12) and np.linalg.eigvalsh(K).min()>0,"positive covariance")
Zl=np.linalg.cholesky(K);req(np.max(abs(Zl@Zl.T-K))<1e-10,"lineage factor")
# Only valid pair rows will be used; invalid indices replaced by 0 as a placeholder.
s0=np.maximum(sa,0);s1=np.maximum(sb,0)
def diff(z):return z[s0]-z[s1]
D0=diff(np.c_[Zl,Zf,Za]);Dl=diff(Zl);Df=diff(Zf);Da=diff(Za);Du=diff(np.eye(len(taxa)))
G=sorted(set(gen),key=lambda s:sha(("FD36|"+s).encode()));gm={g:i%3 for i,g in enumerate(G)}
ga=np.array([gm[g] for g in gen])[s0];gb=np.array([gm[g] for g in gen])[s1]
pick=np.empty((len(taxa),len(taxa)),bool)
for i in range(len(taxa)):
 for j in range(len(taxa)):pick[i,j]=int(sha((taxa[i]+"|"+taxa[j]).encode())[-1],16)%2==0
anchor=np.where(pick[s0,s1],ga,gb)
# Whole original block bands along northing, independent of response.
by=xy[ca,1]//200;req(np.array_equal(by,xy[cb,1]//200),"block y")
yb=sorted(set(by[use]));bands=np.array_split(yb,4);bandmap={int(y):i for i,g in enumerate(bands) for y in g};band=np.array([bandmap.get(int(y),-1) for y in by])
report["genus_groups"]={g:int(k) for g,k in gm.items()};report["band_sizes"]=[len(v0) for v0 in bands]
bf=b%5;sf=src%5
plans=[]
if DESIGN=="spatial":plans=[(str(k),use&(bf!=k),use&(bf==k)) for k in range(5)]
if DESIGN=="source_block":plans=[(f"{k}:{j}",use&(bf!=k)&(sf!=j),use&(bf==k)&(sf==j)) for k in range(5) for j in range(5)]
if DESIGN=="genus_block":plans=[(f"{k}:{j}",use&(bf!=k)&(ga!=j)&(gb!=j),use&(bf==k)&(anchor==j)) for k in range(5) for j in range(3)]
if DESIGN=="bands":plans=[(str(k),use&(band!=k),use&(band==k)) for k in range(4)]
models=["N","B","L","W","A","WA","T","U"];penalties=[.1,.03,.3]
pred={l:np.full((n,len(models)),np.nan) for l in penalties};foldid=np.full(n,-1,int);checks=0;gradmax=0.;auditmax=0.
def construct(tr,te):
 cells=np.unique(np.r_[ca[tr],cb[tr]]);mu=raw[cells].mean(0);sd=raw[cells].std(0);zero=sd<1e-12;sd[zero]=1
 x=(raw-mu)/sd;x[:,zero]=0
 # Differences in actual recorded cells. Scaling is training-only.
 def make(mask):
  dx=x[ca[mask]]-x[cb[mask]];r=dx[:,-1];base=(D0[mask,:,None]*dx[:,None,:-1]).reshape(mask.sum(),-1)
  l=Dl[mask]*r[:,None];w=Df[mask]*r[:,None];a=Da[mask]*r[:,None];u=Du[mask]*r[:,None]
  return dict(B=base,L=np.c_[base,l],W=np.c_[base,l,w],A=np.c_[base,l,a],WA=np.c_[base,l,w,a],T=np.c_[base,w,a],U=np.c_[base,u])
 return make(tr),make(te)
def opt(X,T,w,lam):
 global gradmax,checks
 X=np.ascontiguousarray(X);T=np.ascontiguousarray(T)
 def objective(c):
  z=X@c;return float(w@np.logaddexp(0,-z)+lam*(c@c)),X.T@(-w*expit(-z))+2*lam*c
 sol=minimize(objective,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options=dict(maxiter=400,ftol=1e-13,gtol=1e-8))
 g=float(np.max(abs(objective(sol.x)[1])));req(np.isfinite(sol.x).all() and g<2e-5,("gradient",g,sol.message));gradmax=max(gradmax,g)
 z=T@sol.x;req(np.isfinite(z).all(),"test scores")
 # Opposite label/cell orientation has complementary probability.
 req(np.max(abs(expit(z)+expit(-z)-1))<1e-12,"swap symmetry");checks+=len(z)
 return -np.logaddexp(0,-z)
for k,(tag,tr,te) in enumerate(plans):
 train_taxa=set(np.r_[sa[tr],sb[tr]]);test_taxa=set(np.r_[sa[te],sb[te]])
 train_g=set(gen[list(train_taxa)]) if train_taxa else set();test_g=set(gen[list(test_taxa)]) if test_taxa else set()
 counts=dict(fold=tag,train=int(tr.sum()),test=int(te.sum()),train_blocks=len(set(b[tr])),test_blocks=len(set(b[te])),train_genera=len(train_g),test_genera=len(test_g),unseen_taxa=len(test_taxa-train_taxa))
 ok=counts["train"]>=300 and counts["test"]>=10 and counts["train_blocks"]>=10 and counts["test_blocks"]>=3 and counts["train_genera"]>=4
 if DESIGN!="genus_block":ok=ok and not(test_taxa-train_taxa)
 if not ok:report["skips"].append(counts);continue
 req(not(set(b[tr])&set(b[te])) and not(set(np.r_[ca[tr],cb[tr]])&set(np.r_[ca[te],cb[te]])),"block/cell leakage")
 if DESIGN=="source_block":req(not(set(src[tr])&set(src[te])),"source leak")
 if DESIGN=="genus_block":
  h=int(tag.split(":")[1]);req(not(np.any(ga[tr]==h) or np.any(gb[tr]==h)) and np.all(anchor[te]==h),"genus leak")
  counts["both_cold_share"]=float(np.mean((ga[te]==h)&(gb[te]==h)))
 req(np.all(foldid[te]==-1),"test overlap");foldid[te]=k
 # Reuse original equal-block/square/group weights.
 w=v.weights(q,tr);req(np.isclose(w.sum(),1),"weights")
 X,T=construct(tr,te)
 for lam in penalties:
  pred[lam][te,0]=-math.log(2)
  for m in (models[1:] if lam==.1 else ["B","L","WA"]):
   pred[lam][te,models.index(m)]=opt(X[m],T[m],w,lam)
 counts["primary_scores"]={m:float(v.weights(q,te)@pred[.1][te,i]) for i,m in enumerate(models)}
 counts["WA_L"]=counts["primary_scores"]["WA"]-counts["primary_scores"]["L"];report["folds"].append(counts)
 print("FD36 fold",DESIGN,tag,counts["train"],counts["test"],"WA-L",counts["WA_L"],flush=True)
 del X,T
valid=foldid>=0;report["scored_pairs"]=int(valid.sum());report["scored_fraction"]=float(valid.sum()/use.sum());report["scored_blocks"]=len(set(b[valid]));report["scored_providers"]=len(set(src[valid]));report["checks"]=checks;report["max_gradient"]=gradmax
if valid.any():
 w=v.weights(q,valid);bb=b[valid];ub=np.unique(bb);bw=np.array([w[bb==k].sum() for k in ub]);req(np.allclose(bw,1/len(ub),atol=1e-12),"equal block weights")
 for lam in penalties:
  p=pred[lam][valid];ms=models if lam==.1 else ["N","B","L","WA"];ix=[models.index(m) for m in ms]
  req(np.isfinite(p[:,ix]).all(),"common scored support")
  vals={m:float(w@p[:,models.index(m)]) for m in ms}
  contrasts={}
  for new,old in [("WA","L"),("WA","B"),("WA","N"),("W","L"),("A","L"),("WA","W"),("WA","A"),("L","B"),("T","B"),("U","B")]:
   if new not in ms or old not in ms:continue
   delta=p[:,models.index(new)]-p[:,models.index(old)]
   g=np.array([np.average(delta[bb==k],weights=w[bb==k]) for k in ub]);mean=float(w@delta)
   e0=abs(mean-g.mean());req(e0<1e-10,"block aggregate");auditmax=max(auditmax,e0)
   loo=(g.sum()-g)/(len(g)-1) if len(g)>1 else np.array([np.nan]);fg=[]
   for k in np.unique(foldid[valid]):
    mm=valid&(foldid==k);fg.append(float(v.weights(q,mm)@(pred[lam][mm,models.index(new)]-pred[lam][mm,models.index(old)])))
   contrasts[new+"_"+old]=dict(gain=mean,positive_blocks=int((g>1e-12).sum()),blocks=len(g),positive_folds=int((np.array(fg)>1e-12).sum()),folds=len(fg),omit_block_min=float(loo.min()) if len(g)>1 else None,omit_block_max=float(loo.max()) if len(g)>1 else None)
  report["scores"].append(dict(lam=lam,model_scores=vals,contrasts=contrasts))
  if lam==.1:
   # Only anonymized aggregate block outputs, no raw locations/providers.
   rows=[]
   for j,k in enumerate(ub):
    ii=bb==k;tag=sha(("FD36block|"+str(int(k))).encode())[:16];rows.append(dict(block=tag,pairs=int(ii.sum()),**{m:float(np.average(p[ii,i],weights=w[ii])) for i,m in enumerate(models)}))
   pd.DataFrame(rows).to_csv(OUT/"block_scores.csv",index=False)
report["max_aggregate_error"]=auditmax
need={"spatial":5,"source_block":12,"genus_block":9,"bands":4}[DESIGN];coverage=report["scored_fraction"]>=(1-1e-12 if DESIGN=="spatial" else .8) and len(report["folds"])>=need and report["scored_blocks"]>=30 and report["scored_providers"]>=10
report["status"]="COMPLETE" if coverage else "FOLD_SUPPORT_STOP"
if coverage and len(report["scores"])==3:
 p=report["scores"][0]["contrasts"]["WA_L"]
 report["gate"]=bool(p["gain"]>0 and p["positive_folds"]>=math.ceil(.8*p["folds"]) and p["positive_blocks"]/p["blocks"]>=.6 and p["omit_block_min"]>0 and all(all(r["contrasts"][k]["gain"]>0 for k in ["WA_L","WA_B","WA_N"]) for r in report["scores"]))
finish()
