"""Paired standardized wing-trait difference in a fixed external source, Table 1."""
import hashlib,io,json,sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import cholesky,solve_triangular
from scipy.stats import t
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/"wing_guild_lineage"))
from wing_guild_lineage import tree_source,tipset,cov,INDICES,artifact,labels,norm
OUT=Path("neotropical_wing_result.json")
CONTRACT="b23bfe86c8de1712d1a72d71b332f7269d9bf20f"
TABLE_BLOB="4b525fa356f75635c206ee84f000a8a01e19c47e"
def save(o):
 OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
 print("NEOTROPICAL_WING",o["status"],flush=True)
def count(d):
 c={str(s):{"species":len(q),"genera":q.species.str.split("_").str[0].nunique(),"families":q.family.nunique(),"source_n_sum":int(q.n.sum()),"n1_species":int(q.n.eq(1).sum())} for s,q in d.groupby("space")}
 mix=sorted(f for f,q in d.groupby("family") if q.space.nunique()==2)
 return {"arms":c,"mixed_families":mix,"mixed_family_count":len(mix)}
def eligible(d,weak=False):
 c=count(d)
 return len(c["arms"])==2 and all(x["species"]>=(5 if weak else 10) and x["genera"]>=(2 if weak else 3) for x in c["arms"].values()) and (weak or c["mixed_family_count"]>=2)
def fit(d,K,scales,lam):
 Y=np.log(d[["WAR","RWL"]].to_numpy(float))
 Z=(Y-scales[0])/scales[1]
 Y=np.c_[Z,Z[:,1]-Z[:,0],Y]
 X=np.column_stack([np.ones(len(d)),d.space.eq("open").astype(float)])
 M=lam*K+(1-lam)*np.eye(len(d))
 L=cholesky(M,lower=True)
 x=solve_triangular(L,X,lower=True);z=solve_triangular(L,Y,lower=True)
 assert np.linalg.matrix_rank(x)==2
 beta=np.linalg.lstsq(x,z,rcond=None)[0];df=len(d)-2
 direct=np.linalg.solve(X.T@np.linalg.solve(M,X),X.T@np.linalg.solve(M,Y))
 assert np.allclose(beta,direct,atol=1e-9,rtol=1e-9)
 assert np.allclose(beta[:,2],beta[:,1]-beta[:,0],atol=1e-10)
 R=z-x@beta;V=(R.T@R)/df
 assert np.isclose(V[2,2],V[0,0]+V[1,1]-2*V[0,1],atol=1e-10)
 se=np.sqrt(np.diag(V)*np.linalg.inv(x.T@x)[1,1]);q=t.ppf(.975,df)
 a={}
 for j,k in enumerate(["z_AR","z_RWL","paired_D","log_AR","log_RWL"]):
  b=beta[1,j];lo=b-q*se[j];hi=b+q*se[j]
  a[k]={"estimate":float(b),"se":float(se[j]),"lower95":float(lo),"upper95":float(hi),"p":float(2*t.sf(abs(b/se[j]),df))}
  if j>=3:a[k].update(percent=float(100*np.expm1(b)),percent_lower95=float(100*np.expm1(lo)),percent_upper95=float(100*np.expm1(hi)))
 return {"coefficients":a,"residual_correlation":float(V[0,1]/np.sqrt(V[0,0]*V[1,1])),"df":df,
         "positive_direction":a["z_RWL"]["estimate"]>0 and a["paired_D"]["estimate"]>0,
         "conditional_CI_pass":a["z_RWL"]["lower95"]>0 and a["paired_D"]["lower95"]>0}
def main():
 o={"status":"START","contract":CONTRACT,"scope":"published source-specific species means; not individual data, absolute WL, new forest observations, or causal convergence"}
 save(o)
 try:
  raw=(ROOT/"table1_aerial_species.csv").read_bytes()
  assert hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\x00"+raw).hexdigest()==TABLE_BLOB
  d=pd.read_csv(io.BytesIO(raw));d["species"]=d.species.map(norm);d=d.sort_values("species").reset_index(drop=True)
  assert len(d)==31 and d.species.is_unique and d["mode"].eq("AF").all()
  assert d.space.value_counts().to_dict()=={"edge":18,"open":13}
  assert np.isfinite(d[["WAR","RWL","n"]]).all().all() and (d[["WAR","RWL","n"]]>0).all().all()
  o["table"]={"git_blob":TABLE_BLOB,"sha256":hashlib.sha256(raw).hexdigest(),"source":"10.1093/biolinnean/blad157 Table 1","counts":count(d)}
  prior=labels(artifact(15463069010));w=pd.read_csv(io.BytesIO(artifact(15069663941)));w["species"]=w["scientificName.iucn"].map(norm)
  old=set(prior.species)&set(w.species);assert len(old)==97
  o["overlap_pre_tree"]={"old97_species":len(old&set(d.species)),"new_name_count":len(set(d.species)-old)}
  o["status"]="TREE_ACQUISITION";save(o);trees=tree_source(o)
  tips=tipset(trees[0]);assert all(tipset(tr)==tips for tr in trees)
  o["unmatched_names"]=sorted(set(d.species)-tips)
  d=d[d.species.isin(tips)].reset_index(drop=True)
  o["tree_matched_counts"]=count(d);o["tree_matched_species"]=d.species.tolist()
  o["old97_overlap"]={"shared":sorted(old&set(d.species)),"new":sorted(set(d.species)-old)}
  o["primary_support_pass"]=eligible(d)
  o["stronger_three_family_support"]=count(d)["mixed_family_count"]>=3
  o["status"]="SUPPORT_CENSUS";save(o)
  if not eligible(d):
   o["status"]="SUPPORT_STOP";save(o);return
  names=d.species.tolist();ks=np.array([cov(tr,names) for tr in trees]);K=ks.mean(0)
  np.savez_compressed("neotropical_wing_covariance.npz",names=np.array(names),covariances=ks,indices=np.array(INDICES))
  Y=np.log(d[["WAR","RWL"]].to_numpy(float));scales=(Y.mean(0),Y.std(0,ddof=1));assert np.all(scales[1]>0)
  o["scales"]={"log_trait_mean":scales[0].tolist(),"log_trait_sd":scales[1].tolist()}
  o["status"]="SCORING";save(o)
  o["lambda"]={str(l):fit(d,K,scales,l) for l in (0.,.5,1.)}
  o["per_tree"]=[{"tree_index":i,**fit(d,c,scales,1.)} for i,c in zip(INDICES,ks)]
  o["family_deletion"]={}
  for f in sorted(d.family.unique()):
   q=d[d.family.ne(f)];k=q.index.to_numpy();r={"support":count(q),"status":"SUPPORT_STOP"};o["family_deletion"][f]=r
   if eligible(q,weak=True):r.update(status="SCORED",**fit(q,K[np.ix_(k,k)],scales,1.))
  q=d[d.n>1];k=q.index.to_numpy();o["exclude_n1"]={"support":count(q),"status":"SUPPORT_STOP"}
  if eligible(q):o["exclude_n1"].update(status="SCORED",**fit(q,K[np.ix_(k,k)],scales,1.))
  n=sum(v["positive_direction"] for v in o["per_tree"])
  deletions=[v for v in o["family_deletion"].values() if v["status"]=="SCORED"]
  o["positive_trees"]=n;o["scored_family_deletions"]=len(deletions)
  o["primary_pass"]=o["lambda"]["1.0"]["conditional_CI_pass"] and n>=18 and bool(deletions) and all(v["positive_direction"] for v in deletions)
  o["status"]="COMPLETE";save(o)
 except Exception as e:
  o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
  if isinstance(e,(AssertionError,ValueError,KeyError)):o["validation"]=str(e)[:200]
  save(o);raise
if __name__=="__main__":main()
