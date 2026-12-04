import sys,pathlib,json,math,collections
import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
rows=json.loads((root/"primary_intervals.json").read_text())
old=json.loads(pathlib.Path(sys.argv[3]).read_text())["settings"]["primary"]
assert len(rows)==264 and sum(r["count"] for r in rows)==9297 and all(r["dt"]==5 for r in rows)
assert sorted({r["block"] for r in rows})==list(range(9))
for r in rows:
 r["t"]=(r["lo"]+r["hi"])/2-72000;r["t2"]=r["t"]**2
features={"N":[],"V":["v"],"VZ":["v","vz"],"VZA":["v","vz","alt"],"VA":["v","alt"],"L":["t"],"LV":["t","v"],"LVA":["t","v","alt"],"LVAZ":["t","v","alt","vz"],"Q":["t","t2"],"QV":["t","t2","v"],"QVA":["t","t2","v","alt"],"QVAZ":["t","t2","v","alt","vz"]}
def design(a,fs):return np.array([[1]+[math.log1p(r[k]) if k in ("v","vz") else r[k] for k in fs] for r in a],float)
maxgrad=0;maxreplay=0;maxcoef=0;checks=0
def fit(tr,te,fs):
 global maxgrad,checks
 X=design(tr,fs);T=design(te,fs);y=np.array([r["count"] for r in tr],float);yt=np.array([r["count"] for r in te],float)
 off=np.log([r["dt"] for r in tr]);ot=np.log([r["dt"] for r in te]);c=collections.Counter(r["block"] for r in tr);w=np.array([1/(len(c)*c[r["block"]]) for r in tr])
 if fs:
  avg=w@X[:,1:];sd=np.sqrt(w@((X[:,1:]-avg)**2));assert np.all(sd>1e-10)
  X[:,1:]=(X[:,1:]-avg)/sd;T[:,1:]=(T[:,1:]-avg)/sd
 reg=np.r_[0,np.full(len(fs),.05)]
 def fg(b):
  z=off+X@b;mu=np.exp(np.clip(z,-700,700))
  return float(w@(mu-y*z)+.5*np.dot(reg,b*b)),X.T@(w*(mu-y))+reg*b,mu
 b=np.zeros(X.shape[1]);b[0]=math.log((w@y)/(w@np.exp(off)))
 start=b.copy()
 for step in range(100):
  val,gr,mu=fg(b)
  if np.max(np.abs(gr))<1e-9:break
  H=X.T@((w*mu)[:,None]*X)+np.diag(reg);delta=np.linalg.solve(H,gr);t=1.
  while t>1e-10 and fg(b-t*delta)[0]>val+1e-12:t*=.5
  b-=t*delta
 gr=float(np.max(np.abs(fg(b)[1])));assert gr<2e-6;maxgrad=max(maxgrad,gr)
 opt=minimize(lambda v:fg(v)[:2],start,jac=True,method="BFGS",options={"gtol":1e-9,"maxiter":1000})
 err=float(np.max(np.abs(b-opt.x)));assert err<2e-5,(err,opt.message)
 mu=np.exp(ot+T@b);dev=float(np.mean(2*(xlogy(yt,yt)-xlogy(yt,mu)-yt+mu)))
 direct=2*np.mean([a*math.log(a/m)-a+m if a>0 else m for a,m in zip(yt,mu)])
 assert abs(dev-direct)<1e-8;checks+=3
 return {"loss":dev,"coef":b.tolist(),"gradient":gr,"independent_coef_error":err}
folds=[]
for block in range(9):
 lo=72000+300*block;hi=lo+300
 tr=[r for r in rows if r["block"]!=block and (r["hi"]<=lo-30 or r["lo"]>=hi+30)];te=[r for r in rows if r["block"]==block]
 f={"block":block,"train":len(tr),"test":len(te)}
 for m,fs in features.items():f[m]=fit(tr,te,fs)
 prev=old["score"]["folds"][block]
 assert prev["block"]==block and prev["train"]==len(tr) and prev["test"]==len(te)
 for m in ["N","V","VZ","VZA"]:
  e=abs(f[m]["loss"]-prev[m]["loss"]);ce=float(np.max(np.abs(np.array(f[m]["coef"])-prev[m]["coef"])))
  maxreplay=max(maxreplay,e);maxcoef=max(maxcoef,ce);assert e<1e-8 and ce<1e-8;checks+=2
 folds.append(f)
pairs=[("N","L"),("N","Q"),("L","Q"),("V","VA"),("L","LV"),("LV","LVA"),("LVA","LVAZ"),("Q","QV"),("QV","QVA"),("QVA","QVAZ"),("Q","QVA")]
def aggregate(ff):
 return {"means":{m:float(np.mean([f[m]["loss"] for f in ff])) for m in features},"contrasts":{a+"_"+b:{"gain":float(np.mean([f[a]["loss"]-f[b]["loss"] for f in ff])),"positive":sum(f[a]["loss"]>f[b]["loss"] for f in ff),"n":len(ff)} for a,b in pairs}}
def corr(a,b):return float(np.corrcoef(a,b)[0,1])
def demean(k):
 return [r[k]-np.mean([s[k] for s in rows if s["block"]==r["block"]]) for r in rows]
r={"source":"B35 exact archived primary intervals","n":len(rows),"time_correlations":{k:corr([r["t"] for r in rows],[r[k] for r in rows]) for k in ["v","vz","alt","count"]},"within_block_correlations":{k:corr(demean(k),demean("count")) for k in ["v","vz","alt","t"]},"all":aggregate(folds),"interior":aggregate(folds[1:-1]),"folds":folds,"features":features,"audit":{"checks":checks,"max_gradient":maxgrad,"max_b35_loss_discrepancy":maxreplay,"max_b35_coef_discrepancy":maxcoef},"note":"Single individual, temporal controls not causal, altitude ASL; registered threshold events."}
(out/"result.json").write_text(json.dumps(r,indent=2));print("B36_RESULT",json.dumps(r))
