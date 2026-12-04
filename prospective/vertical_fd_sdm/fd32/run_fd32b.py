"""FD32B fixed-support sensitivity; read exact FD32 archive."""
import io,sys,json,zipfile,hashlib,pathlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr
P=pathlib.Path(sys.argv[1]);O=pathlib.Path("fd32b_out");O.mkdir(exist_ok=True)
assert hashlib.file_digest(P.open("rb"),"sha256").hexdigest()=="be8a9341864dd6a620785fd695408a8e2b4a97577dd59d165bccd9d99abe512a"
with zipfile.ZipFile(P) as z:
 assert z.testzip() is None
 def member(n):
  a=[x for x in z.namelist() if x==n or x.endswith("/"+n)];assert len(a)==1,(n,a);return pd.read_csv(io.BytesIO(z.read(a[0])))
 J=member("joined_forest_context.csv");old=member("predictions.csv")
keys=["cohort","source","cut","min_species","smoothing","domain","region"]
J=J[J.source.eq("B4_capture") & J.status.eq("ADMITTED")].copy()
old=old[old.source.eq("B4_capture")].copy();old["cell"]=old.cell.astype(str);J["cell"]=J.cell.astype(str)
base=["log_n","log_records","null_expected"];st=["log_H","log_density","relative_center"]
models={"M0":[],"M1":base,"M2":base+st,"M3":st,"M1_H":base+["log_H"],"M1_density":base+["log_density"],"M1_center":base+["relative_center"]}
def prep(z):
 z=z.copy()
 z["log_n"]=np.log(z.n);z["log_records"]=np.log1p(z.records);z["log_H"]=np.log(z.H);z["log_density"]=np.log1p(z.density)
 return z.sort_values("cell").reset_index(drop=True)
def ridge(a,b,cols,lam):
 y=a.effect_pp.to_numpy()
 if not cols:return float(y.mean())
 X=a[cols].to_numpy(float);Z=b[cols].to_numpy(float);m=X.mean(0);sd=X.std(0);sd[sd<1e-12]=1.
 X=(X-m)/sd;Z=(Z-m)/sd
 w=np.linalg.solve(X.T@X+lam*np.eye(len(cols)),X.T@(y-y.mean()))
 return float((y.mean()+Z@w)[0])
def pred(z,info):
 z=prep(z);rows=[]
 for lam in [.1,1.,10.]:
  for k in range(len(z)):
   tr=z.iloc[np.arange(len(z))!=k];te=z.iloc[[k]]
   for m,cols in models.items():
    v=ridge(tr,te,cols,lam);y=float(te.effect_pp.iloc[0]);rows.append(info|dict(lam=lam,cell=te.cell.iloc[0],forest=te.forest.iloc[0],model=m,cells=len(z),actual=y,prediction=v,sq_error=(y-v)**2))
 return rows
R=[];audit=[];support=[];corr=[]
for key,g in J.groupby(keys,sort=True):
 info=dict(zip(keys,key));c=g[g.grain.eq("coarse")].copy();n=g[g.grain.eq("native")].copy()
 same=sorted(set(c.forest)&set(n.forest))
 a=c[c.forest.isin(same)].sort_values("forest");b=n[n.forest.isin(same)].sort_values("forest")
 assert a.forest.tolist()==b.forest.tolist()
 for col in ["effect_pp","n","records","null_expected"]:assert np.allclose(a[col],b[col],rtol=0,atol=1e-10)
 ok=len(same)>=6 and a.cell.is_unique and b.cell.is_unique and np.ptp(a.effect_pp)>1e-12
 support.append(info|dict(coarse_forests=len(c),native_forests=len(n),matched_forests=len(same),status="SCORED" if ok else "SUPPORT_STOP",forests=";".join(same)))
 if not ok:continue
 for grain,z in [("coarse",c),("native",n)]:
  if len(z)<6 or not z.cell.is_unique:continue
  o=old
  for k,v in info.items():o=o[o[k].eq(v)]
  o=o[o.grain.eq(grain)]
  q=pd.DataFrame(pred(z,info|dict(grain=grain)))
  m=q.merge(o,on=["lam","cell","model"],suffixes=("_new","_old"),validate="one_to_one")
  assert len(m)==len(q)==len(o)
  err=float(np.max(abs(m.prediction_new-m.prediction_old)));assert err<1e-7,err
  audit.append(info|dict(grain=grain,rows=len(m),max_error=err))
  if grain=="coarse":R.extend(pred(z,info|dict(grain="coarse_full")))
 for grain,z in [("coarse_matched",a),("native_matched",b)]:
  R.extend(pred(z,info|dict(grain=grain)))
  for v in ["H","density","relative_center"]:
   rho=float(spearmanr(z[v],z.effect_pp).statistic)
   loo=[float(spearmanr(z[v].iloc[np.arange(len(z))!=i],z.effect_pp.iloc[np.arange(len(z))!=i]).statistic) for i in range(len(z))]
   corr.append(info|dict(grain=grain,feature=v,rho=rho,loo_min=float(np.nanmin(loo)),loo_max=float(np.nanmax(loo))))
D=pd.DataFrame(R);D.to_csv(O/"predictions.csv",index=False);pd.DataFrame(audit).to_csv(O/"audit.csv",index=False);pd.DataFrame(support).to_csv(O/"support.csv",index=False);C=pd.DataFrame(corr);C.to_csv(O/"correlations.csv",index=False)
W=[]
for key,g in D.groupby(keys+["grain","lam"]):
 info=dict(zip(keys+["grain","lam"],key));p=g.pivot(index="forest",columns="model",values="sq_error")
 for m,b in [("M2","M1"),("M2","M0"),("M3","M0"),("M1_H","M1"),("M1_density","M1"),("M1_center","M1")]:
  q=p[b]-p[m];W.append(info|dict(model=m,baseline=b,cells=len(p),gain=float(q.mean()),wins=int((q>1e-12).sum()),base_mse=float(p[b].mean()),model_mse=float(p[m].mean())))
W=pd.DataFrame(W);W.to_csv(O/"gains.csv",index=False)
def clean(x):return json.loads(x.to_json(orient="records"))
primary="cohort=='FAT146' and cut==5 and min_species==3 and domain in ['A','F','I3','A_minus_F']"
result=dict(status="COMPLETE_MATCHED_GRAIN_DIAGNOSTIC",audit_rows=sum(x["rows"] for x in audit),max_replay_error=max(x["max_error"] for x in audit),pred_rows=len(D),primary_gains=clean(W.query(primary+" and lam==1 and model=='M2'")),primary_center=clean(C.query(primary+" and feature=='relative_center'")),support=clean(pd.DataFrame(support).query(primary+" and smoothing==0")),limits="Post-outcome cohort diagnostic, not independent validation; failed FD32 gate unchanged.")
(O/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n");print("FD32B_RESULT "+json.dumps(result,allow_nan=False),flush=True)
