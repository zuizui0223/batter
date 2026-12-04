import sys,pathlib,hashlib,zipfile,json,collections,re,math
import numpy as np
from openpyxl import load_workbook
from scipy.special import logsumexp
from scipy.optimize import minimize
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
p=root/"figshare_0_data_Amana.xlsx";b=p.read_bytes()
assert len(b)==14070 and hashlib.sha256(b).hexdigest()=="a5ada47665050bf01eb8a915f23169c93d9d90a8ebf584d02140d8427f8c0a4a"
assert hashlib.md5(b).hexdigest()=="aaa617cb69ed98dbbd437ed852ef9807"
with zipfile.ZipFile(p) as q:assert q.testzip() is None
wb=load_workbook(p,read_only=True,data_only=True)
habitats=["forest","riverbank"];layers=["ground","subcanopy","canopy"]
assert wb.sheetnames==habitats
def norm(s):return re.sub(r"[\s_]+","_",str(s).strip().lower())
def integer(x):return isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x) and x>=0 and x==int(x)
raw={};headers={};allrows=[];checks=0
for h in habitats:
 a=list(wb[h].values);assert len(a)==32 and a[0][4]=="bat passes" and list(a[1][:4])==["Site","stratum","vegetation","recording minutes"]
 labels=[norm(s) for s in a[1][4:]];assert len(set(labels))==len(labels)
 headers[h]=labels
 for row in a[2:]:
  sid,l,h0,e,*cs=row;assert h0==h and integer(sid) and 1<=sid<=10 and l in layers and integer(e)
  assert len(cs)==len(labels) and all(integer(x) for x in cs)
  assert e>0 or sum(cs)==0,(h,sid,l,"positive count with zero effort")
  k=(h,int(sid),l);assert k not in raw
  raw[k]=(int(e),dict(zip(labels,map(int,cs))))
  allrows.append({"habitat":h,"site":int(sid),"layer":l,"minutes":int(e),"counts":int(sum(cs))})
  checks+=5
assert set(raw)==set((h,i,l) for h in habitats for i in range(1,11) for l in layers)
labels=sorted(set(headers["forest"])&set(headers["riverbank"]))
assert len(labels)>=5
eff=np.array([[sum(raw[h,s,l][0] for s in range(1,11)) for l in layers] for h in habitats])
cts=np.array([[sum(sum(raw[h,s,l][1].values()) for s in range(1,11)) for l in layers] for h in habitats])
known_cts=np.array([[sum(sum(raw[h,s,l][1][v] for v in labels) for s in range(1,11)) for l in layers] for h in habitats])
paper_e=np.array([[4175,4506,4649],[4143,4088,4936]])
paper_n=np.array([[366,1175,2650],[4837,2491,1827]])
for i,h in enumerate(habitats):
 for j,l in enumerate(layers):
  rr=[v for v in allrows if v["habitat"]==h and v["layer"]==l]
  assert sum(v["minutes"] for v in rr)==eff[i,j] and sum(v["counts"] for v in rr)==cts[i,j]
  checks+=2
complete=[];incomplete=[];rows=[]
for h in habitats:
 for s in range(1,11):
  e=[raw[h,s,l][0] for l in layers]
  key=h+":"+str(s)
  if all(x>0 for x in e):complete.append(key)
  else:incomplete.append({"site":key,"minutes":e})
  for label in labels:
   y=[raw[h,s,l][1][label] for l in layers];assert all(t==0 or a>0 for t,a in zip(y,e))
   rows.append({"habitat":h,"site_id":s,"site":key,"label":label,"minutes":e,"counts":y,"total":sum(y),"complete":all(x>0 for x in e)})
def census(a):
 return {"rows":len(a),"sites":len(set(r["site"] for r in a)),"labels":len(set(r["label"] for r in a)),"counts":sum(r["total"] for r in a),"by_habitat":{h:{"rows":sum(r["habitat"]==h for r in a),"sites":len({r["site"] for r in a if r["habitat"]==h}),"labels":len({r["label"] for r in a if r["habitat"]==h}),"counts":sum(r["total"] for r in a if r["habitat"]==h)} for h in habitats}}
report={"source":"10.6084/m9.figshare.1466945.v1 file2153892","source_census":{"sheets":habitats,"detector_site_rows":len(raw),"nominal_labels":{h:len(v) for h,v in headers.items()},"common_labels":labels,"excluded_sheet_specific":{h:sorted(set(v)-set(labels)) for h,v in headers.items()},"minutes":eff.tolist(),"paper_minutes":paper_e.tolist(),"minutes_match":bool(np.array_equal(eff,paper_e)),"counts":cts.tolist(),"paper_full_activity":paper_n.tolist(),"counts_minus_paper":(cts-paper_n).tolist(),"common_counts":known_cts.tolist(),"complete_sites":complete,"incomplete_sites":incomplete,"zero_effort_rows":sum(r["minutes"]==0 for r in allrows),"all_zero_counts_at_zero_effort":True,"no_actual_detector_height_or_nightly_keys":True},"settings":{}}
# A reference category fixes two free layer logits, with measured effort as offset.
modelnames=["E","N","H","S","SH","I"]
def weights(a,ct=False):
 site_mass=collections.Counter();hs=collections.defaultdict(set)
 for r in a:
  hs[r["habitat"]].add(r["site"]);site_mass[r["site"]]+=r["total"] if ct else 1
 w=np.array([(r["total"] if ct else 1)/(len(hs)*len(hs[r["habitat"]])*site_mass[r["site"]]) for r in a])
 assert abs(w.sum()-1)<1e-12
 return w
def design(a,m):
 X=[]
 for r in a:
  H=float(r["habitat"]=="riverbank");L=[float(r["label"]==v) for v in labels]
  X.append([1.]+([H] if m in ["H","SH","I"] else [])+(L if m in ["S","SH","I"] else [])+([H*v for v in L] if m=="I" else []))
 return np.asarray(X)
def endpoint(a):
 y=np.array([r["counts"] for r in a],float);y/=y.sum(1)[:,None]
 e=np.array([r["minutes"] for r in a],float)
 o=np.full_like(e,-np.inf);np.log(e,out=o,where=e>0)
 assert np.all(np.isfinite(o[y>0]))
 return y,o
audit={"checks":checks,"max_gradient":0.,"max_objective_difference":0.,"max_prediction_difference":0.,"max_ce_difference":0.}
def loss_each(z,y):
 d=logsumexp(z,axis=1)
 return d-np.sum(y*np.where(np.isfinite(z),z,0.),axis=1)
def fit(tr,te,m,pen,ct):
 y,o=endpoint(tr);yt,ot=endpoint(te);w=weights(tr,ct)
 if m=="E":z=ot
 else:
  X=design(tr,m);T=design(te,m);shape=(X.shape[1],2);r=np.full(shape,pen);r[0]=0
  def logits(b,X,o):
   return o+np.c_[np.zeros(len(X)),X@b.reshape(shape)]
  def obj(b):
   B=b.reshape(shape);z=logits(b,X,o);logp=z-logsumexp(z,axis=1)[:,None];pr=np.exp(logp)
   f=float(w@loss_each(z,y)+.5*np.sum(r*B*B))
   g=X.T@(w[:,None]*(pr[:,1:]-y[:,1:]))+r*B
   return f,g.ravel()
  init=np.zeros(np.prod(shape))
  a=minimize(obj,init,jac=True,method="BFGS",options={"gtol":1e-9,"maxiter":1500})
  f,g=obj(a.x);err=float(np.max(abs(g)));assert err<1e-6,(m,a.message,err)
  alt=minimize(obj,init,jac=True,method="L-BFGS-B",options={"gtol":1e-10,"ftol":1e-15,"maxiter":2000})
  ff,gg=obj(alt.x);assert np.max(abs(gg))<1e-5
  z=logits(a.x,T,ot);z2=logits(alt.x,T,ot);pp=np.exp(z-logsumexp(z,axis=1)[:,None]);p2=np.exp(z2-logsumexp(z2,axis=1)[:,None])
  diff=float(np.max(abs(pp-p2)));assert abs(ff-f)<1e-8 and diff<2e-4,(m,ff-f,diff)
  audit["max_gradient"]=max(audit["max_gradient"],err);audit["max_objective_difference"]=max(audit["max_objective_difference"],abs(ff-f));audit["max_prediction_difference"]=max(audit["max_prediction_difference"],diff);audit["checks"]+=3
 losses=loss_each(z,yt);rr=[]
 for zz,yy in zip(z,yt):
  finite=[float(x) for x in zz if np.isfinite(x)];mx=max(finite);ref=mx+math.log(sum(math.exp(v-mx) for v in finite))-sum(float(p)*float(q) for p,q in zip(yy,zz) if p>0)
  rr.append(ref)
 e=float(np.max(abs(losses-rr)));assert e<1e-10
 audit["max_ce_difference"]=max(audit["max_ce_difference"],e);audit["checks"]+=len(rr)
 return losses
def score(a,pen,ct,paired):
 folds=[];scored=[];excluded=0
 blocks=sorted({r["site_id"] if paired else r["site"] for r in a})
 for bid in blocks:
  tr=[r for r in a if (r["site_id"] if paired else r["site"])!=bid]
  tt=[r for r in a if (r["site_id"] if paired else r["site"])==bid]
  assert set(r["site"] for r in tr).isdisjoint(r["site"] for r in tt)
  donor=collections.defaultdict(set)
  for r in tr:donor[r["label"],r["habitat"]].add(r["site"])
  te=[r for r in tt if all(len(donor[r["label"],h])>=2 for h in habitats)]
  excluded+=len(tt)-len(te)
  if not te:continue
  pred={m:fit(tr,te,m,pen,ct) for m in modelnames}
  for j,r in enumerate(te):
   scored.append({**r,**{m:float(pred[m][j]) for m in modelnames}})
  folds.append({"held":str(bid),"train":len(tr),"test":len(te),"excluded":len(tt)-len(te),"sites":sorted(set(r["site"] for r in te))})
 sc=census(scored)
 if any(sc["by_habitat"][h]["sites"]<4 for h in habitats) or sc["labels"]<5:
  return {"gate":"support_stop","scored":sc,"excluded":excluded,"folds":folds},scored
 res={}
 for h in habitats:
  d=[r for r in scored if r["habitat"]==h];w=weights(d,ct)
  res[h]={m:float(w@np.array([r[m] for r in d])) for m in modelnames}
 means={m:float(np.mean([res[h][m] for h in habitats])) for m in modelnames}
 pairs=[("E","N"),("N","H"),("N","S"),("S","SH"),("SH","I")]
 gains={a+"_"+b:{"mean":means[a]-means[b],"by_habitat":{h:res[h][a]-res[h][b] for h in habitats},"positive_habitats":sum(res[h][a]>res[h][b] for h in habitats)} for a,b in pairs}
 return {"gate":"eligible","scored":sc,"excluded":excluded,"means":means,"by_habitat":res,"gains":gains,"folds":folds},scored
specs=[("primary",5,.05,False,False,True),("min1",1,.05,False,False,True),("min10",10,.05,False,False,True),("ridge01",5,.01,False,False,True),("ridge20",5,.2,False,False,True),("count_weight",5,.05,True,False,True),("grouped_id",5,.05,False,True,True),("incomplete_masked",5,.05,False,False,False)]
allscored=[]
for label,cut,pen,ct,paired,comp in specs:
 a=[r for r in rows if r["total"]>=cut and (r["complete"] or not comp) and sum(x>0 for x in r["minutes"])>=2]
 result,ss=score(a,pen,ct,paired)
 report["settings"][label]={"input":census(a),**result}
 allscored.extend({"setting":label,**r} for r in ss)
 print("B47D_SETTING",label,json.dumps({"input":census(a),"gains":result.get("gains"),"means":result.get("means"),"scored":result.get("scored"),"excluded":result.get("excluded")}),flush=True)
conds={}
for k in ["S_SH","SH_I"]:
 conds[k]=all(v["gate"]=="eligible" and v["gains"][k]["positive_habitats"]==2 for name,v in report["settings"].items() if name!="incomplete_masked")
report["gate"]={"context":bool(conds["S_SH"]),"species_specific_context":bool(conds["SH_I"])}
report["audit"]=audit
report["limits"]="Original workbook cohort, not necessarily full published count total; one campaign, sites pooled across nights, nominal detector strata, effort offset not detector sensitivity correction, conditional on positive total. No actual flight height or calibrated SDM."
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
(out/"scored_rows.json").write_text(json.dumps(allscored,allow_nan=False))
print("B47D_RESULT",json.dumps(report,allow_nan=False),flush=True)
