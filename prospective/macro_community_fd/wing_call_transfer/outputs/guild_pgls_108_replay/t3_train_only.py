"""Technical repair only: original T3 with fold-local lambda estimation."""
import hashlib,json,sys
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/"guild_pgls_108"
WORK=ROOT.parents[1]/"work"/"v55b_global"
OUT=Path("guild_pgls_t3_train_only_result.json")
def save(o):
 OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
 print("T3_AUDIT",o["status"],flush=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def compare(d,old):
 for k,v in d.items():
  if k in old:
   if isinstance(v,dict):compare(v,old[k])
   elif isinstance(v,(int,float,list)):assert np.allclose(v,old[k],atol=1e-6,rtol=1e-6),k
def report(errors):
 ms={k:float(np.mean(v)) for k,v in errors.items()}
 out={"MSE":ms,"call_vs_wing_pct":100*(1-ms["A"]/ms["W"]),"call_vs_base_pct":100*(1-ms["A"]/ms["B"]),"wing_vs_base_pct":100*(1-ms["W"]/ms["B"]),"call_added_to_wing_pct":100*(1-ms["AW"]/ms["W"]),"wing_added_to_call_pct":100*(1-ms["AW"]/ms["A"]),"genera_call_better_than_wing":int((np.array(errors["A"])<np.array(errors["W"])).sum()),"genera_total":len(errors["A"])}
 rng=np.random.default_rng(20261201);A=np.array(errors["A"]);W=np.array(errors["W"]);n=len(A)
 draws=rng.integers(0,n,size=(4999,n));out["call_vs_wing_ci95"]=np.percentile(100*(1-A[draws].mean(1)/W[draws].mean(1)),[2.5,97.5]).tolist()
 return out
def run(a,d,prior):
 q,cc=a.dummies(d.assign(L3=d.level),"L3",["narrow","edge","open"]);base=["log_BM"]+cc
 models={"B":base,"W":base+a.WING,"A":base+a.CALL,"AW":base+a.WING+a.CALL}
 result={"n":len(q),"genera":q.genus.nunique()}
 for endpoint in ("rh98","pavd"):
  old_fits={k:a.pgls(q,v,endpoint) for k,v in models.items()}
  old={k:[] for k in models};new={k:[] for k in models};rows=[]
  for g,test in q.groupby("genus"):
   train=q[q.genus.ne(g)];assert set(train.genus).isdisjoint(test.genus) and set(train.species).isdisjoint(test.species)
   row={"genus":g,"n_train":len(train),"n_test":len(test),"models":{}}
   for k,v in models.items():
    fit=a.pgls(train,v,endpoint)
    oldp=a.blup_predict(train,test,v,endpoint,old_fits[k]["lam"])
    newp=a.blup_predict(train,test,v,endpoint,fit["lam"])
    y=test[endpoint].to_numpy()
    olde=float(np.mean((y-oldp)**2));newe=float(np.mean((y-newp)**2))
    assert np.isfinite([olde,newe,fit["lam"]]).all()
    old[k].append(olde);new[k].append(newe)
    row["models"][k]={"global_lambda":old_fits[k]["lam"],"train_only_lambda":fit["lam"],"original_MSE":olde,"corrected_MSE":newe}
   rows.append(row)
  r0=report(old);r1=report(new);compare(r0,prior[endpoint])
  result[endpoint]={"original":r0,"corrected":r1,"folds":rows,"lambda_summary":{k:{"zero_folds":sum(r["models"][k]["train_only_lambda"]==0 for r in rows),"near_one_folds":sum(r["models"][k]["train_only_lambda"]>=1-1e-8 for r in rows),"range":[min(r["models"][k]["train_only_lambda"] for r in rows),max(r["models"][k]["train_only_lambda"] for r in rows)]} for k in models}}
 return result
def main():
 o={"status":"START","contract":"adc06d3eab6bf7df878998878ce65f5269a2692e","scope":"training-only lambda technical correction, no new ecological claim"}
 save(o)
 try:
  for f,h in {"analyse.py":"7d47e483e42be6551ad522d9802682c49e231ad2","guild_map.py":"536ec13f0e7283c6dfc1f79f6ee8883389fb6fec","results.json":"93786477a230a18afc6fcf7b41ae0426d4ea4a1e","species_guilds.csv":"360e63c7d33a3a46ab4eaeae04ab6cd3f3d43195"}.items():assert blob((OLD/f).read_bytes())==h,f
  for f,h in {"macro_fd_v55b_predictions.csv":"f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf","macro_fd_v55b_phylo.npz":"d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69"}.items():assert sha((WORK/f).read_bytes())==h,f
  prior=json.loads((OLD/"results.json").read_text())
  sys.path.insert(0,str(OLD));import analyse as a
  d=a.sp[a.sp.level.ne("plant")].copy();assert len(d)==108
  o["samples"]={}
  for k,q,n in (("T3_primary",d,108),("T3_no_CF_families",d[~d.family.isin(["rhinolophidae","hipposideridae"])],85),("T3_certain_only",d[~d.uncertain],83)):
   assert len(q)==n
   o["status"]="SCORING_"+k;save(o)
   o["samples"][k]=run(a,q,prior[k])
   save(o)
  o["status"]="COMPLETE";save(o)
 except Exception as e:
  o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
  if isinstance(e,(AssertionError,KeyError,ValueError)):o["validation"]=str(e)[:300]
  save(o);raise
if __name__=="__main__":main()
