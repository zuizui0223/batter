"""FD32 context/recorded-layer assignment diagnostic; no new height model."""
import io,json,hashlib,sys,zipfile,pathlib
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from pyproj import Transformer
P=pathlib.Path(__file__).resolve().parent;I=pathlib.Path(sys.argv[1]);O=pathlib.Path("fd32_out");O.mkdir(exist_ok=True)
PINS={
"fd31b.zip":"e9669f2e6ba3d2297d411a9f6f55c650788350eeb584b14bf0364c5e3c8be8bd",
"v95b.zip":"c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3",
"b9.zip":"2840ee598d8436baa010829bf639498928d01675d2925daf72fbeb2a0a8be60e",
"v83.zip":"843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7"}
checks=0;err=0.
def req(x,msg):
 global checks
 assert np.all(x),msg
 checks+=np.asarray(x).size
def close(a,b,tol=1e-9):
 global err
 a,b=np.asarray(a),np.asarray(b)
 req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),"shape/missing")
 good=np.isfinite(a)&np.isfinite(b);v=float(np.max(abs(a[good]-b[good]))) if good.any() else 0.
 req(v<=tol,("numeric",v));err=max(err,v)
def sha(b):return hashlib.sha256(b).hexdigest()
def pin(n):
 p=I/n;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==PINS[n],"pin "+n)
 z=zipfile.ZipFile(p);req(z.testzip() is None,"CRC "+n);return z
def member(z,n):
 p=[k for k in z.namelist() if k==n or k.endswith("/"+n)];req(len(p)==1,"member "+n);return z.read(p[0])
def load_np(z,n,h):
 b=member(z,n);req(sha(b)==h,"member pin "+n)
 with np.load(io.BytesIO(b),allow_pickle=False) as a:return {k:a[k] for k in a.files}
with pin("fd31b.zip") as z:
 p=pd.read_csv(io.BytesIO(member(z,"panel_scores.csv")));pa=pd.read_csv(io.BytesIO(member(z,"paired_domains.csv")))
req(len(p)==630 and len(pa)==180,"FD31 panel sizes")
key=["cohort","source","cut","min_species","forest","condition","region","smoothing"]
req(not p.duplicated(key+["domain"]).any() and not pa.duplicated(key).any(),"panel keys")
u=pa.rename(columns={"A_minus_F_pp":"excess_pp"}).copy();u["domain"]="A_minus_F";u["null_expected"]=0.
# The paired contrast still uses the actual common null of the constituent domains as nuisance, not zero.
n0=p[p.domain.eq("F")][key+["null_expected"]]
u=u.drop(columns="null_expected").merge(n0,on=key,how="left",validate="one_to_one")
req(u.null_expected.notna().all(),"paired null")
p=pd.concat([p,u],ignore_index=True,sort=False)
p=p[np.isfinite(p.excess_pp)].copy()
keys0=["cohort","source","cut","min_species","smoothing","domain"]
# Independently aggregate all FD31 primary effects and verify logged receipt.
agg=p.groupby(keys0+["forest"],as_index=False).excess_pp.mean().groupby(keys0,as_index=False).excess_pp.mean()
receipt=json.loads((P.parent/"fd31"/"fd31b_result.json").read_text())
for row in receipt["primary"]:
 q=agg
 for k in keys0:q=q[q[k].eq(row[k])]
 req(len(q)==1,"primary key");close(np.array(q.excess_pp.iloc[0]),np.array(row["effect_pp"]),1e-8)
# Fixed source coordinate tables; no target-specific changes.
def blobfile(path,h):
 b=path.read_bytes()
 req(hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==h,"source blob "+path.name)
 return b
cap=pd.read_csv(io.BytesIO(blobfile(P/"capture_coordinates.csv","e4c0a70dc91b2c75e38a3d6510141de09af45181")))
obs=pd.read_csv(io.BytesIO(blobfile(P/"acoustic_observations.csv","54708440540f9387f7f4e704e6de72755db9cfac")))
aco=obs[["forest","lat","lon","region"]].drop_duplicates()
req(aco.forest.is_unique and cap.forest.is_unique,"forest coordinates")
# Source method labels remain separate; repeat coordinate lookup for M1 capture sensitivity only.
co=pd.concat([cap.assign(source="B4_capture"),cap.assign(source="M1_capture_overlap_sensitivity"),aco.drop(columns="region").assign(source="M1_acoustic")],ignore_index=True)
req(not co.duplicated(["source","forest"]).any(),"coordinate keys")
with pin("v95b.zip") as z:e=load_np(z,"gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")
with pin("b9.zip") as z:r=load_np(z,"source_ranges.npz","71c9b92f4058dd4fb89486d57bb7c5d4a109ceff267898ed3ff637dce6f2b0f8")
with pin("v83.zip") as z:
 b=member(z,"native_environment_cache.npz");req(sha(b)=="6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf","V83 member")
 # Read only required arrays; no object-array unpickling.
 with np.load(io.BytesIO(b),allow_pickle=False) as a:v={k:a[k] for k in ["row","col","region","regions","values"]}
req(len(e["row"])==167361 and int(e["epsg"])==int(r["epsg"])==6933,"grid support")
for k in ["row","col","region","regions"]:req(np.array_equal(e[k],v[k]),"V83 keys "+k)
H=np.expm1(v["values"][:,0]);D=e["integrated_density_index"];C=e["foliage_center_m"]/H
req(np.all(np.isfinite(H)) and H.min()>6 and H.max()<79 and np.all(np.isfinite(D)) and np.all(D>=0) and np.all(np.isfinite(C)) and np.all(C>=0),"environment")
er=e["transform"];ra=r["transform"];xx=er[2]+(e["col"]+.5)*er[0];yy=er[5]+(e["row"]+.5)*er[4]
rr=np.floor((yy-ra[5])/ra[4]).astype(int);cc=np.floor((xx-ra[2])/ra[0]).astype(int)
req(np.all((rr>=0)&(rr<r["shape"][0])&(cc>=0)&(cc<r["shape"][1])),"coarse bounds")
nc=rr*int(r["shape"][1])+cc
env=pd.DataFrame(dict(nrow=e["row"],ncol=e["col"],cell=nc,H=H,density=D,relative_center=C))
req(not env.duplicated(["nrow","ncol"]).any(),"native unique")
nlook=env.set_index(["nrow","ncol"]);clook=env.groupby("cell").agg(native_cells=("H","size"),H=("H","mean"),density=("density","mean"),relative_center=("relative_center","mean"))
proj=Transformer.from_crs(4326,6933,always_xy=True)
geo=[]
forestkeys=p[["source","forest","region"]].drop_duplicates()
req(not forestkeys.duplicated(["source","forest"]).any(),"forest regions")
for f in forestkeys.merge(co,on=["source","forest"],how="left",validate="one_to_one").itertuples():
 for grain in ["coarse","native"]:
  d=dict(source=f.source,forest=f.forest,region=f.region,grain=grain,lat=f.lat,lon=f.lon,status="MISSING_COORDINATE",cell=None,native_cells=0,H=np.nan,density=np.nan,relative_center=np.nan)
  if np.isfinite(f.lat) and np.isfinite(f.lon):
   x,y=proj.transform(f.lon,f.lat)
   i,j=int(np.floor((y-ra[5])/ra[4])),int(np.floor((x-ra[2])/ra[0]));a,b=int(np.floor((y-er[5])/er[4])),int(np.floor((x-er[2])/er[0]))
   if grain=="coarse":
    cell=i*int(r["shape"][1])+j;d.update(cell=str(cell),status="NO_COARSE_PROFILE")
    if 0<=i<int(r["shape"][0]) and 0<=j<int(r["shape"][1]) and cell in clook.index:
     v0=clook.loc[cell];d.update(native_cells=int(v0.native_cells),H=float(v0.H),density=float(v0.density),relative_center=float(v0.relative_center),status="ADMITTED" if v0.native_cells>=5 else "COARSE_LT5_NATIVE")
   else:
    d.update(cell=f"{a}:{b}",status="NO_EXACT_NATIVE_PROFILE")
    if (a,b) in nlook.index:
     v0=nlook.loc[(a,b)];d.update(native_cells=1,H=float(v0.H),density=float(v0.density),relative_center=float(v0.relative_center),status="ADMITTED")
  geo.append(d)
G=pd.DataFrame(geo);G.to_csv(O/"forest_geometry.csv",index=False)
F=p.groupby(keys0+["forest","region"],as_index=False).agg(effect_pp=("excess_pp","mean"),n=("n","mean"),records=("records","mean"),null_expected=("null_expected","mean"),panels=("condition","size"))
J=F.merge(G,on=["source","forest","region"],validate="many_to_many")
req(len(J)==len(F)*2,"two grain join")
J.to_csv(O/"joined_forest_context.csv",index=False)
# Distinct cell as sampling unit; no multiple panels or duplicate coordinates counted as independent.
features0=["log_n","log_records","null_expected"];struct=["log_H","log_density","relative_center"]
modelcols={"M0":[],"M1":features0,"M2":features0+struct,"M3":struct,"M1_H":features0+["log_H"],"M1_density":features0+["log_density"],"M1_center":features0+["relative_center"]}
def ridge(train,test,cols,lam):
 y=train.effect_pp.to_numpy()
 if not cols:return np.repeat(y.mean(),len(test)),np.empty(0)
 X=train[cols].to_numpy(float);Z=test[cols].to_numpy(float);mu=X.mean(0);sd=X.std(0);sd[sd<1e-12]=1.
 A=(X-mu)/sd;B=(Z-mu)/sd
 beta=np.linalg.solve(A.T@A+lam*np.eye(len(cols)),A.T@(y-y.mean()))
 # separate augmented least-squares check
 ref=np.linalg.lstsq(np.vstack([A,np.sqrt(lam)*np.eye(len(cols))]),np.r_[y-y.mean(),np.zeros(len(cols))],rcond=None)[0];close(beta,ref)
 return y.mean()+B@beta,beta
support=[];pred=[];corr=[]
keys1=keys0+["region","grain"]
for key,g in J.groupby(keys1,sort=True,dropna=False):
 info=dict(zip(keys1,key));z=g[g.status.eq("ADMITTED")].copy()
 missing=g.status.value_counts().to_dict()
 z=z.groupby("cell",as_index=False).agg(effect_pp=("effect_pp","mean"),n=("n","mean"),records=("records","mean"),null_expected=("null_expected","mean"),H=("H","mean"),density=("density","mean"),relative_center=("relative_center","mean"),forests=("forest","size"))
 z["log_n"]=np.log(z.n);z["log_records"]=np.log1p(z.records);z["log_H"]=np.log(z.H);z["log_density"]=np.log1p(z.density)
 ok=len(z)>=6 and np.isfinite(z[features0+struct+["effect_pp"]].to_numpy()).all() and np.ptp(z.effect_pp)>1e-12
 support.append(info|dict(source_forests=len(g),admitted_forests=int(z.forests.sum()),cells=len(z),status="SCORED" if ok else "SUPPORT_STOP",missing=json.dumps(missing),distinct_H=int(z.log_H.nunique()),distinct_density=int(z.log_density.nunique()),distinct_center=int(z.relative_center.nunique())))
 if not ok:continue
 for x in struct:
  a=z[x].to_numpy();b=z.effect_pp.to_numpy()
  if np.ptp(a)<=1e-12:continue
  rho=float(spearmanr(a,b).statistic);loo=[]
  for k in range(len(z)):
   keep=np.arange(len(z))!=k
   if np.ptp(a[keep])>1e-12 and np.ptp(b[keep])>1e-12:loo.append(float(spearmanr(a[keep],b[keep]).statistic))
  corr.append(info|dict(feature=x,cells=len(z),rho=rho,loo_min=min(loo) if loo else None,loo_max=max(loo) if loo else None))
 for lam in [.1,1.,10.]:
  for k in range(len(z)):
   tr=z.iloc[np.arange(len(z))!=k];te=z.iloc[[k]]
   for m,cols in modelcols.items():
    v0,b0=ridge(tr,te,cols,lam);res=float(te.effect_pp.iloc[0]-v0[0])
    pred.append(info|dict(lam=lam,cell=te.cell.iloc[0],model=m,cells=len(z),actual=float(te.effect_pp.iloc[0]),prediction=float(v0[0]),sq_error=res**2,abs_error=abs(res),coef=json.dumps(b0.tolist())))
S=pd.DataFrame(support);S.to_csv(O/"support.csv",index=False)
D=pd.DataFrame(pred);D.to_csv(O/"predictions.csv",index=False)
CR=pd.DataFrame(corr);CR.to_csv(O/"correlations.csv",index=False)
R=[];wins=[]
if len(D):
 for key,g in D.groupby(keys1+["lam"]):
  info=dict(zip(keys1+["lam"],key));pv=g.pivot(index="cell",columns="model",values="sq_error");av=g.pivot(index="cell",columns="model",values="abs_error")
  for m in modelcols:
   R.append(info|dict(model=m,cells=len(pv),mse=float(pv[m].mean()),mae=float(av[m].mean())))
  for m,b0 in [("M2","M1"),("M2","M0"),("M3","M0"),("M1_H","M1"),("M1_density","M1"),("M1_center","M1")]:
   v0=pv[b0]-pv[m];wins.append(info|dict(model=m,baseline=b0,cells=len(pv),gain=float(v0.mean()),wins=int((v0>1e-12).sum()),baseline_mse=float(pv[b0].mean()),model_mse=float(pv[m].mean())))
R=pd.DataFrame(R);W=pd.DataFrame(wins);R.to_csv(O/"summary.csv",index=False);W.to_csv(O/"gains.csv",index=False)
def clean(x):return json.loads(x.to_json(orient="records"))
primary="cohort=='FAT146' and cut==5 and min_species==3 and source in ['B4_capture','M1_acoustic'] and domain in ['F','A','I3','A_minus_F']"
sp=S.query(primary)
pr=W.query(primary+" and lam==1") if len(W) else W
cr=CR.query(primary) if len(CR) else CR
# Explicit gate: both grains, both smoothing, all penalties for capture and acoustic; no unsupported rows treated as positive.
gate={}
for source in ["B4_capture","M1_acoustic"]:
 s=sp.query("source==@source and domain=='I3'")
 v0=W.query("source==@source and cohort=='FAT146' and cut==5 and min_species==3 and domain=='I3' and model=='M2'") if len(W) else W
 eligible=bool(len(s)>0 and s.status.eq("SCORED").all() and len(v0)==len(s)*3*2 and (v0.gain>0).all() and (v0[v0.baseline.eq("M1")].wins>v0[v0.baseline.eq("M1")].cells/2).all())
 gate[source]=eligible
result=dict(status="COMPLETE_CONTEXT_DIAGNOSTIC",checks=checks,max_error=err,source_hashes=PINS,forests=len(forestkeys),support_rows=len(S),prediction_rows=len(D),geometry=clean(G),primary_support=clean(sp),primary_gains=clean(pr),primary_correlations=clean(cr),gate=gate,limits="Old archived recorded-layer data; representative coordinate, coarse/12km GEDI context, no plot/time matching, no actual ecological q or causal structure inference.")
(O/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print("FD32_RESULT "+json.dumps(result,allow_nan=False),flush=True)
