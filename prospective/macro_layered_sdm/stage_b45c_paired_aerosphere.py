import sys,pathlib,hashlib,csv,collections,json,math,datetime
import numpy as np
from scipy.special import expit
from scipy.optimize import minimize
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
p=root/"bat_activity_transects_EN.txt";assert sha(p)=="b81b2dc89702947d9fed502f55855bef646bc3afd1ca09b7f0ead587a766aa3a"
q=root/"analysis.R";assert sha(q)=="83686d7062d747caed3085f8f78137540f523cf2138a18a283021b7181dab231"
assert "zeros are kept, they are real" in q.read_text()
with p.open(encoding="utf-8-sig",newline="") as f:
 reader=csv.DictReader(f,delimiter="\t");assert reader.fieldnames==["process_id","survey_night","transect_replicate","study_site","multicopter","habitat","recording_height","species","echolocation_group","bat_activity"];raw=list(reader)
assert len(raw)==2436
keys=["survey_night","study_site","multicopter","habitat","transect_replicate"]
labels=sorted({r["species"] for r in raw});groups=sorted({r["echolocation_group"] for r in raw});habitats=sorted({r["habitat"] for r in raw})
assert len(labels)==14 and len(groups)==len(habitats)==3
groupmap={s:{r["echolocation_group"] for r in raw if r["species"]==s} for s in labels};assert all(len(x)==1 for x in groupmap.values())
groupmap={s:next(iter(g)) for s,g in groupmap.items()}
surveys={};checks=0
for r in raw:
 datetime.date.fromisoformat(r["survey_night"]);n=int(r["bat_activity"]);assert n>=0 and r["recording_height"] in ["ground","104m"]
 key=tuple(r[k] for k in keys);k=(r["species"],r["recording_height"])
 d=surveys.setdefault(key,{});assert k not in d;d[k]=n;checks+=1
assert len(surveys)==87 and all(set(d)==set((s,h) for s in labels for h in ["ground","104m"]) for d in surveys.values())
sites=sorted({k[1] for k in surveys});dates=sorted({k[0] for k in surveys});assert len(sites)==2 and len(dates)==18
events=[]
for key,d in sorted(surveys.items()):
 for s in labels:
  lo=d[s,"ground"];hi=d[s,"104m"];events.append({"date":key[0],"site":key[1],"drone":key[2],"habitat":key[3],"replicate":key[4],"survey":"|".join(key),"label":s,"group":groupmap[s],"lo":lo,"hi":hi,"n":lo+hi})
def summary(a):
 lo=sum(x["lo"] for x in a);hi=sum(x["hi"] for x in a)
 return {"pairs":len(a),"lower":lo,"upper":hi,"share":hi/(lo+hi) if lo+hi else None,"both_positive":sum(x["lo"]>0 and x["hi"]>0 for x in a),"lower_only":sum(x["lo"]>0 and x["hi"]==0 for x in a),"upper_only":sum(x["lo"]==0 and x["hi"]>0 for x in a),"double_zero":sum(x["n"]==0 for x in a)}
for h,k in [("ground","lo"),("104m","hi")]:
 assert sum(int(r["bat_activity"]) for r in raw if r["recording_height"]==h)==sum(x[k] for x in events);checks+=1
report={"source":"10.48441/41201.3385.2 original published TSV and R","surveys":len(surveys),"dates":len(dates),"sites":sites,"labels":labels,"groups":groups,"habitats":habitats,"groupmap":groupmap,"total":summary(events),"by_label":{s:summary([x for x in events if x["label"]==s]) for s in labels},"by_group":{g:summary([x for x in events if x["group"]==g]) for g in groups},"by_site_group":{site:{g:summary([x for x in events if x["site"]==site and x["group"]==g]) for g in groups} for site in sites},"by_habitat_group":{h:{g:summary([x for x in events if x["habitat"]==h and x["group"]==g]) for g in groups} for h in habitats},"surveys_by_site":dict(collections.Counter(k[1] for k in surveys)),"settings":{}}
def weights(a,count):
 # Equal sites then dates then surveys, optionally count-weight labels inside survey.
 dates=collections.defaultdict(set);sur=collections.defaultdict(set);mass=collections.Counter()
 for x in a:
  dates[x["site"]].add(x["date"]);sur[x["site"],x["date"]].add(x["survey"]);mass[x["survey"]]+=x["n"] if count else 1
 w=np.array([(x["n"] if count else 1)/(len(dates)*len(dates[x["site"]])*len(sur[x["site"],x["date"]])*mass[x["survey"]]) for x in a])
 assert abs(w.sum()-1)<1e-10
 return w
def design(a,model):
 rr=[]
 for x in a:
  g=[int(x["group"]==v) for v in groups];s=[int(x["label"]==v) for v in labels];h=[int(x["habitat"]==v) for v in habitats];gh=[i*j for i in g for j in h]
  rr.append([1.]+(g if model!="N" else [])+(s if model in ("S","SH") else [])+(h+gh if model in ("GH","SH") else []))
 return np.array(rr)
maxgrad=0;maxcoef=0;maxloss=0
def fit(tr,te,model,pen,count):
 global checks,maxgrad,maxcoef,maxloss
 X=design(tr,model);T=design(te,model);w=weights(tr,count);wt=weights(te,count)
 y=np.array([x["hi"]/x["n"] for x in tr]);yt=np.array([x["hi"]/x["n"] for x in te])
 assert 0<w@y<1
 r=np.r_[0,np.full(X.shape[1]-1,pen)]
 def fg(b):
  z=X@b;return float(w@(np.logaddexp(0,z)-y*z)+.5*np.dot(r,b*b)),X.T@(w*(expit(z)-y))+r*b
 b=np.zeros(X.shape[1]);b[0]=math.log((w@y)/(1-w@y));start=b.copy()
 for k in range(100):
  val,gr=fg(b)
  if np.max(abs(gr))<1e-10:break
  pr=expit(X@b);H=X.T@((w*pr*(1-pr))[:,None]*X)+np.diag(r)
  step=np.linalg.solve(H,gr);a=1.
  while a>1e-10 and fg(b-a*step)[0]>val+1e-13:a*=.5
  b-=a*step
 grad=float(np.max(abs(fg(b)[1])));assert grad<1e-7
 opt=minimize(fg,start,jac=True,method="BFGS",options={"gtol":1e-10,"maxiter":1000})
 err=float(np.max(abs(opt.x-b)));assert err<1e-5,(model,err,opt.message)
 z=T@b;loss=float(wt@(np.logaddexp(0,z)-yt*z))
 ref=sum(float(q0)*(math.log1p(math.exp(-abs(float(v))))+max(float(v),0)-float(t)*float(v)) for q0,v,t in zip(wt,z,yt))
 assert abs(loss-ref)<1e-10
 maxgrad=max(maxgrad,grad);maxcoef=max(maxcoef,err);maxloss=max(maxloss,abs(loss-ref));checks+=3
 return loss
models=["N","G","S","GH","SH"];contrasts=[("N","G"),("G","S"),("G","GH"),("S","SH"),("GH","SH")]
def score(a,hold,pen,count):
 folds=[];excluded=0
 for value in sorted({x[hold] for x in a}):
  tr=[x for x in a if x[hold]!=value];te0=[x for x in a if x[hold]==value]
  support={k:{x[k] for x in tr} for k in ["label","group","habitat"]}
  te=[x for x in te0 if all(x[k] in support[k] for k in support)];excluded+=len(te0)-len(te)
  if not tr or not te:continue
  f={"hold":value,"train":len(tr),"test":len(te),"excluded":len(te0)-len(te),"test_sites":sorted({x["site"] for x in te})}
  for model in models:f[model]=fit(tr,te,model,pen,count)
  f["uniform"]=math.log(2);folds.append(f)
 if len(folds)<2:return {"gate":"insufficient_folds","folds":folds,"excluded":excluded}
 means={m:float(np.mean([f[m] for f in folds])) for m in models+["uniform"]}
 gains={a+"_"+b:{"gain":means[a]-means[b],"positive":sum(f[a]>f[b] for f in folds),"folds":len(folds)} for a,b in contrasts}
 return {"gate":"eligible","means":means,"contrasts":gains,"folds":folds,"excluded":excluded,"scored":sum(f["test"] for f in folds)}
for name,cut,pen,count in [("primary",1,.05,False),("min5",5,.05,False),("min10",10,.05,False),("ridge20",1,.2,False),("ridge01",1,.01,False),("count_weight",1,.05,True)]:
 a=[x for x in events if x["n"]>=cut]
 report["settings"][name]={"support":summary(a),"site":score(a,"site",pen,count),"date":score(a,"date",pen,count)}
 print("B45C_SETTING",name,json.dumps({k:{"means":v.get("means"),"contrasts":v.get("contrasts"),"excluded":v.get("excluded")} for k,v in report["settings"][name].items() if k!="support"}),flush=True)
report["audit"]={"checks":checks,"max_gradient":maxgrad,"max_independent_solver_coefficient_difference":maxcoef,"max_loss_error":maxloss}
report["limits"]="Two sites, selected source cohort; nominal acoustic height, no duration/uptime or actual animal altitude, unresolved labels kept, no calibrated forest vertical use."
with (out/"paired_counts.csv").open("w",newline="") as f:
 w=csv.DictWriter(f,fieldnames=list(events[0]));w.writeheader();w.writerows(events)
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B45C_RESULT",json.dumps(report,allow_nan=False),flush=True)
