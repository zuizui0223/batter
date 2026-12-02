"""Cross-branch evidence audit: verify saved outputs, independently reconstruct scores, no new outcome fits."""
import hashlib,io,json,os,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
OUT=Path("v56_cross_branch_evidence.json")
REPO="zuizui0223/batter"
PIN={
 "competition":(15572174088,"fad84be9995bc0858fd1e9c552c0e8371f2e58c8e717d041b9ebf56cf18ecea5"),
 "displacement":(15572506549,"f4190a00756831e17c82ba6ea15a7eaaecc1324a1cd6ce1d91db877d7e1b8bb3")}
MODELS=["N","B","W","A","WA"]
YCOL=["log_breadth_height","log_breadth_pavd"]
KEY=["species","region","genus"]
def save(o):
 OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n");print("V56_STAGE="+o["status"],flush=True)
def get(name,o):
 aid,pin=PIN[name]
 with requests.get(f"https://api.github.com/repos/{REPO}/actions/artifacts/{aid}/zip",headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
  r.raise_for_status();buf=bytearray()
  for a in r.iter_content(65536):
   buf.extend(a);assert len(buf)<=4*1024**2
 b=bytes(buf);assert hashlib.sha256(b).hexdigest()==pin
 z=zipfile.ZipFile(io.BytesIO(b));assert sum(x.file_size for x in z.infolist())<=20*1024**2 and z.testzip() is None
 o["artifacts"][name]={"id":aid,"sha256":pin,"bytes":len(b),"members":z.namelist(),"crc_verified":True}
 return z
def member(z,name):
 f=[x for x in z.infolist() if Path(x.filename).name==name];assert len(f)==1
 return z.read(f[0])
def weights(d):
 ng=d.groupby("region").genus.transform("nunique").to_numpy()
 ns=d.groupby(["region","genus"]).species.transform("size").to_numpy()
 w=1/(d.region.nunique()*ng*ns);assert abs(w.sum()-1)<1e-10
 return w
def geo_ratio(d):
 g=d.groupby(["region","genus"])[YCOL].mean().groupby("region").mean()
 return np.exp(g.mean().to_numpy())
def model_replay(d,p,ref,kind):
 assert len(d)==len(p) and not p.duplicated(KEY).any()
 a=d[KEY+YCOL].merge(p,on=KEY,how="inner",validate="one_to_one",suffixes=("","_p"))
 assert len(a)==len(d)
 for y in YCOL:assert np.allclose(a[y],a[y+"_p"],atol=1e-12)
 y=a[YCOL].to_numpy()
 reg=a.region.to_numpy();gen=a.genus.to_numpy();scale=np.empty_like(y)
 for i in range(len(a)):
  tr=gen!=gen[i]
  if kind=="double":tr&=reg!=reg[i]
  assert tr.sum()>=30
  w=weights(a[tr]);mu=w@y[tr];scale[i]=w@((y[tr]-mu)**2)
  assert np.all(scale[i]>1e-12)
  assert np.allclose(a.loc[i,["N_"+z for z in YCOL]].to_numpy(float),mu,atol=1e-10)
 losses={};err=[]
 for m in MODELS:
  pred=a[[m+"_"+z for z in YCOL]].to_numpy(float)
  loss=(pred-y)**2/scale
  val=weights(a)@loss;err.extend(abs(val-ref["standardized_mse"][m]))
  losses[m]=val.tolist()
 assert max(err)<1e-10,max(err)
 return {"max_error":float(max(err)),"standardized_mse":losses,"gain_percent":{k:ref["gain_percent"][k] for k in ("W_vs_B","A_vs_B","WA_vs_B","WA_vs_W")},"regional_gain_percent":ref["regional_gain_percent"],"conditional_genus_bootstrap_95":ref["conditional_genus_bootstrap_95"]}
def main():
 o={"status":"START","scope":"parallel executed evidence audit; no new fits; original 20-taxon SDM not admitted","artifacts":{}}
 save(o)
 try:
  with get("competition",o) as z:
   a=json.loads(member(z,"support.json"))
  assert a["status"]=="STOP_INSUFFICIENT_COMPETITOR_CONTEXT_SUPPORT" and a["source_comparisons"]==28284 and a["slope_fits"]==0
  assert not any(c["admitted"] for c in a["candidates"])
  assert all(c["matched_strata"]==0 for c in a["candidates"])
  o["competition"]={k:v for k,v in a.items() if k!="candidates"}
  o["competition"]["candidate_summary"]={k:{"candidate_directions":sum(c["kind"]==k for c in a["candidates"]),"effort_eligible_strata_sum":sum(c["effort_eligible_strata"] for c in a["candidates"] if c["kind"]==k),"matched_strata_sum":sum(c["matched_strata"] for c in a["candidates"] if c["kind"]==k)} for k in sorted(set(c["kind"] for c in a["candidates"]))}
  o["competition"]["decision"]="No admissible competitor-context change. Non-recording is not absence. No effect estimated."
  o["status"]="COMPETITION_VERIFIED";save(o)
  with get("displacement",o) as z:
   b=json.loads(member(z,"receipt.json"));s=pd.read_csv(io.BytesIO(member(z,"support.csv")))
   d=pd.read_csv(io.BytesIO(member(z,"matched.csv"))) if b["status"]=="COMPLETE" else None
   p=pd.read_csv(io.BytesIO(member(z,"predictions.csv"))) if b["status"]=="COMPLETE" else None
  assert b["status"] in ("COMPLETE","PRIMARY_SUPPORT_STOP")
  o["displacement"]={"status":b["status"],"design":b["design"],"replay_max_mean_error":b["replay_max_mean_error"],"analyses":{}}
  for tag,r in b["analyses"].items():
   q=s[s.analysis==tag];assert not q.duplicated(KEY).any()
   f=q[q.tiles>=5]
   reg=[rg for rg,sub in f.groupby("region") if sub.species.nunique()>=10 and sub.genus.nunique()>=5]
   assert set(reg)==set(r["regions"])
   rec={"status":r["status"],"rows":r["rows"],"species":r["species"],"genera":r["genera"],"families":r["families"],"regions":r["regions"],"support":r["support"]}
   if r["status"]=="SCORED":
    x=d[d.analysis==tag].copy().reset_index(drop=True);assert len(x)==r["rows"] and not x.duplicated(KEY).any()
    assert set(map(tuple,x[KEY].to_numpy()))==set(map(tuple,f[f.region.isin(reg)][KEY].to_numpy()))
    assert int(x.inside_pairs.sum())==r["total_inside_pairs"] and int(x.strata.sum())==r["total_strata"]
    assert np.allclose(x.geometry_ratio,1,atol=1e-9)
    ratio=geo_ratio(x);assert np.allclose(ratio,r["matched"]["ratio"],atol=1e-10)
    rec.update(matched=r["matched"],geometry_max_error=r["geometry_max_error"],environment_contrast_mean=r["environment_contrast_mean"],total_inside_pairs=r["total_inside_pairs"],independent_ratio_replay_error=float(np.max(abs(ratio-r["matched"]["ratio"]))))
    if tag=="primary":
     rec["predictive_replay"]={kind:model_replay(x,p[p.holdout==kind],r[kind],kind) for kind in ("double","genus")}
   o["displacement"]["analyses"][tag]=rec
  o["status"]="COMPLETE";save(o)
  print("V56_RESULT="+json.dumps(o,allow_nan=False),flush=True)
 except Exception as e:
  o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
