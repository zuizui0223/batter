import sys,pathlib,hashlib,zipfile,io,re,json,collections,math
import numpy as np
from openpyxl import load_workbook
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
p=root/"niga.zip";raw=p.read_bytes()
assert hashlib.sha256(raw).hexdigest()=="a74b430211ac0b8efe5ef42c711f8b998867effc6a830ece4d90c7afe7812f45"
with zipfile.ZipFile(io.BytesIO(raw)) as z:
 assert z.testzip() is None
 names=[x for x in z.namelist() if x.endswith("Microphone-array_data.xlsx")];assert len(names)==1
 b=z.read(names[0])
assert hashlib.sha256(b).hexdigest()=="0343ca7db720e32f5269877da5eefa44007bf99b4b1a81ebb12f24bcf8be1c0a"
wb=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
assert len(wb.sheetnames)==38
def finite(x):
 return isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x)
def norm(x):return re.sub(r"\s+"," ",str(x or "")).strip().lower()
seq=[];audit=[];couple=[];checks=0;maxinterp=0;maxsolve=0;maxloss=0
for ws in wb:
 assert re.fullmatch(r"\d{8}_no\d+_\d+",ws.title),ws.title
 rows=list(ws.values);h=[norm(x) for x in rows[0]]
 assert h[1]=="time [s]" and h[2].startswith("sx") and h[3].startswith("sy") and h[4].startswith("sz") and h[5]=="ipi [ms]" and h[6]=="flight speed [m/s]",(ws.title,h)
 attacks=[j for j,x in enumerate(h) if x.startswith("distance to the attack point")]
 assert attacks,ws.title
 a=[r for r in rows[1:] if any(v is not None for v in r)]
 assert all(all(finite(r[j]) for j in [1,2,3,4]) for r in a),ws.title
 t=np.array([r[1] for r in a],float);xyz=np.array([r[2:5] for r in a],float)
 assert len(t)>=3 and np.all(np.diff(t)>0),ws.title
 day=ws.title[:8]
 seq.append((ws.title,day,a,t,xyz,attacks));checks+=4
 audit.append({"sequence":ws.title,"day":day,"rows":len(a),"span":float(t[-1]-t[0]),"attack_columns":len(attacks)})
 for i in range(1,len(a)):
  dt=t[i]-t[i-1];dist=float(np.linalg.norm(xyz[i]-xyz[i-1]))
  if finite(a[i][5]) and a[i][5]>0 and finite(a[i][6]) and a[i][6]>0:
   couple.append([float(a[i][5]),float(dt*1000),float(a[i][6]),dist/dt])
settings=[("primary",1.,.5,"ipi",.05,True),("gap025",1.,.25,"ipi",.05,True),("gap075",1.,.75,"ipi",.05,True),("lag05",.5,.5,"ipi",.05,True),("onset_interval",1.,.5,"onset",.05,True),("ridge20",1.,.5,"ipi",.2,True),("event_weight",1.,.5,"ipi",.05,False)]
features={"N":[],"G":["elapsed","phase","attack","height","radius"],"GV":["elapsed","phase","attack","height","radius","lag_speed"],"GVS":["elapsed","phase","attack","height","radius","lag_speed","source_speed"]}
def make(lag,gap,response):
 global checks,maxinterp
 rr=[];excluded=collections.Counter()
 for name,day,a,t,xyz,attacks in seq:
  for i in range(1,len(t)):
   prev=i-1;left=t[prev]-lag
   if left<t[0]-1e-10:excluded["lag_left_outside"]+=1;continue
   j=int(np.searchsorted(t,left,side="right")-1)
   if j<0 or j>=prev:excluded["lag_bracket"]+=1;continue
   if np.max(np.diff(t[j:prev+1]))>gap+1e-10:excluded["lag_gap"]+=1;continue
   f=(left-t[j])/(t[j+1]-t[j]);x=xyz[j]+f*(xyz[j+1]-xyz[j])
   ref=np.array([np.interp(left,t[:prev+1],xyz[:prev+1,k]) for k in range(3)])
   e=float(np.max(np.abs(x-ref)));maxinterp=max(maxinterp,e);assert e<1e-9;checks+=1
   speed=float(np.linalg.norm(xyz[prev]-x)/lag)
   attack=[float(a[prev][k]) for k in attacks if finite(a[prev][k]) and a[prev][k]>=0]
   if not attack:excluded["attack_missing"]+=1;continue
   if not (finite(a[i][5]) and a[i][5]>0 and finite(a[i][6]) and a[i][6]>0 and speed>0):excluded["ipi_speed_missing"]+=1;continue
   elapsed=float(t[prev]-t[0]);dt=float(t[i]-t[prev])
   rr.append({"seq":name,"day":day,"row":i+2,"y":math.log(float(a[i][5]) if response=="ipi" else 1000*dt),"elapsed":math.log1p(elapsed),"phase":elapsed/float(t[-1]-t[0]),"attack":math.log1p(min(attack)),"height":float(xyz[prev,2]),"radius":math.log1p(float(np.linalg.norm(xyz[prev]))),"lag_speed":math.log1p(speed),"source_speed":math.log1p(float(a[i][6])),"speed_ms":speed,"ipi_ms":float(a[i][5]),"onset_ms":1000*dt})
 assert len(rr)+sum(excluded.values())==sum(len(s[2])-1 for s in seq);checks+=1
 return rr,dict(excluded)
def weights(a,eq):
 if not eq:return np.full(len(a),1/len(a))
 dates=collections.defaultdict(collections.Counter)
 for r in a:dates[r["day"]][r["seq"]]+=1
 w=np.array([1/(len(dates)*len(dates[r["day"]])*dates[r["day"]][r["seq"]]) for r in a])
 assert abs(w.sum()-1)<1e-12
 return w
def design(a,fs):return np.array([[1.]+[r[k] for k in fs] for r in a])
def fit(tr,te,fs,pen,eq):
 global checks,maxsolve,maxloss
 X=design(tr,fs);T=design(te,fs);y=np.array([r["y"] for r in tr]);yt=np.array([r["y"] for r in te]);w=weights(tr,eq);wt=weights(te,eq)
 if fs:
  avg=w@X[:,1:];sd=np.sqrt(w@((X[:,1:]-avg)**2));assert np.all(sd>1e-12)
  X[:,1:]=(X[:,1:]-avg)/sd;T[:,1:]=(T[:,1:]-avg)/sd
 reg=np.r_[0,np.full(len(fs),pen)];b=np.linalg.solve(X.T@(w[:,None]*X)+np.diag(reg),X.T@(w*y))
 Xa=np.vstack([np.sqrt(w)[:,None]*X,np.diag(np.sqrt(reg))]);ya=np.r_[np.sqrt(w)*y,np.zeros(len(reg))]
 ref=np.linalg.lstsq(Xa,ya,rcond=None)[0];err=float(np.max(np.abs(b-ref)));maxsolve=max(maxsolve,err);assert err<1e-9
 loss=float(wt@((yt-T@b)**2));direct=sum(float(q)*(float(a)-float(p))**2 for q,a,p in zip(wt,yt,T@b));maxloss=max(maxloss,abs(loss-direct));assert abs(loss-direct)<1e-10;checks+=2
 return {"loss":loss,"coef":b.tolist()}
def within(rr):
 groups=collections.defaultdict(list)
 for r in rr:groups[r["seq"]].append(r)
 vals=[]
 for k,a in sorted(groups.items()):
  if len(a)<3:continue
  x=np.array([r["lag_speed"] for r in a]);y=np.array([r["y"] for r in a]);vx=float(np.mean((x-x.mean())**2));cv=float(np.mean((x-x.mean())*(y-y.mean())))
  if vx<=1e-12:continue
  vals.append({"seq":k,"n":len(a),"cov":cv,"var":vx,"slope":cv/vx})
 return {"n":len(vals),"positive":sum(x["slope"]>0 for x in vals),"equal_sequence_slope":sum(x["cov"] for x in vals)/sum(x["var"] for x in vals) if vals else None,"sequences":vals}
def score(rr,pen,eq):
 days=sorted({r["day"] for r in rr})
 if len(days)<5:return {"gate":"insufficient_dates","dates":days}
 folds=[]
 for day in days:
  tr=[r for r in rr if r["day"]!=day];te=[r for r in rr if r["day"]==day]
  if len({r["seq"] for r in tr})<3:return {"gate":"insufficient_train_sequences"}
  f={"day":day,"train":len(tr),"test":len(te),"test_sequences":len({r["seq"] for r in te})}
  for m,fs in features.items():f[m]=fit(tr,te,fs,pen,eq)
  folds.append(f)
 means={m:float(np.mean([f[m]["loss"] for f in folds])) for m in features};contrasts={}
 for a,b in [("N","G"),("G","GV"),("GV","GVS")]:
  gs=[f[a]["loss"]-f[b]["loss"] for f in folds];contrasts[a+"_"+b]={"gain":float(np.mean(gs)),"positive":sum(x>0 for x in gs),"n":len(gs)}
 return {"gate":"eligible","means":means,"contrasts":contrasts,"folds":folds}
results={}
for name,lag,gap,response,pen,eq in settings:
 rr,ex=make(lag,gap,response)
 desc={"n":len(rr),"dates":len({r["day"] for r in rr}),"sequences":len({r["seq"] for r in rr}),"excluded":ex,"by_date":dict(collections.Counter(r["day"] for r in rr))}
 if rr:desc.update(median_lag_speed=float(np.median([r["speed_ms"] for r in rr])),median_ipi=float(np.median([r["ipi_ms"] for r in rr])))
 results[name]={"description":desc,"within_sequence":within(rr),"score":score(rr,pen,eq)}
 if name=="primary":(out/"primary_rows.json").write_text(json.dumps(rr,indent=2))
c=np.array(couple)
report={"source":"10.5061/dryad.mgqnk993n version242522 exact array workbook","sheet_count":len(seq),"raw_pulse_rows":sum(x["rows"] for x in audit),"dates":sorted({s[1] for s in seq}),"sheet_audit":audit,"coupling_audit":{"n":len(c),"median_ipi_minus_onset_ms":float(np.median(c[:,0]-c[:,1])),"correlation_ipi_onset":float(np.corrcoef(c[:,0],c[:,1])[0,1]),"median_source_speed_minus_chord_speed":float(np.median(c[:,2]-c[:,3])),"correlation_source_chord_speed":float(np.corrcoef(c[:,2],c[:,3])[0,1])},"settings":results,"audit":{"checks":checks,"max_interp_error":maxinterp,"max_independent_solver_coef_error":maxsolve,"max_loss_error":maxloss},"note":"Selected detected calls; lagged speed is 3D chord displacement/lag, not path length; retrospective attack distance and phase controls; no individual identity or nondetection."}
(out/"result.json").write_text(json.dumps(report,indent=2));print("B37_RESULT",json.dumps(report))
