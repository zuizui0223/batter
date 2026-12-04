import sys,pathlib,hashlib,zipfile,io,re,json,collections,math,bisect
import numpy as np
from openpyxl import load_workbook
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
raw=(root/"niga.zip").read_bytes()
assert hashlib.sha256(raw).hexdigest()=="a74b430211ac0b8efe5ef42c711f8b998867effc6a830ece4d90c7afe7812f45"
with zipfile.ZipFile(io.BytesIO(raw)) as z:
 assert z.testzip() is None
 names=[x for x in z.namelist() if x.endswith("Microphone-array_data.xlsx")];assert len(names)==1
 b=z.read(names[0])
assert hashlib.sha256(b).hexdigest()=="0343ca7db720e32f5269877da5eefa44007bf99b4b1a81ebb12f24bcf8be1c0a"
wb=load_workbook(io.BytesIO(b),read_only=True,data_only=True)
assert len(wb.sheetnames)==38
def finite(x):return isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x)
def norm(x):return re.sub(r"\s+"," ",str(x or "")).strip().lower()
seq=[];checks=0;maxinterp=0.;maxsolve=0.;maxloss=0.
for ws in wb:
 assert re.fullmatch(r"\d{8}_no\d+_\d+",ws.title),ws.title
 rows=list(ws.values);h=[norm(x) for x in rows[0]]
 assert h[1]=="time [s]" and h[2].startswith("sx") and h[3].startswith("sy") and h[4].startswith("sz") and h[5]=="ipi [ms]"
 attacks=[j for j,x in enumerate(h) if x.startswith("distance to the attack point")]
 assert attacks
 a=[r for r in rows[1:] if any(v is not None for v in r)]
 assert all(all(finite(r[j]) for j in [1,2,3,4]) for r in a)
 t=np.array([r[1] for r in a],float);xyz=np.array([r[2:5] for r in a],float)
 assert len(t)>=3 and np.all(np.diff(t)>0)
 seq.append((ws.title,ws.title[:8],a,t,xyz,attacks));checks+=4
assert sum(len(x[2]) for x in seq)==2938
settings=[("primary",1.,1.,.5,.05,True),("gap025",1.,1.,.25,.05,True),("gap075",1.,1.,.75,.05,True),("bin2",2.,1.,.5,.05,True),("lag05",1.,.5,.5,.05,True),("ridge20",1.,1.,.5,.2,True),("event_weight",1.,1.,.5,.05,False)]
features={"N":[],"G":["elapsed","height","radius"]}
features["O"]=features["G"]+["age","maxgap","past_count"]
features["C"]=features["O"]+["attack","straightness"]
features["V"]=features["C"]+["speed"]
features["I"]=features["V"]+["speed_attack","speed_straight"]
features["K"]=features["O"]+["straightness"]
features["KV"]=features["K"]+["speed"]
features["KI"]=features["KV"]+["speed_straight"]
pairs=[("N","G"),("G","O"),("O","C"),("C","V"),("V","I"),("O","K"),("K","KV"),("KV","KI"),("O","I"),("O","KI")]
def make(width,lag,gap):
 global checks,maxinterp
 rr=[];ex=collections.Counter();total=0
 for name,day,a,t,xyz,attacks in seq:
  for k in range(int(math.floor((t[-1]-t[0])/width+1e-12))):
   start=float(t[0]+k*width);end=start+width
   if end>t[-1]+1e-10:continue
   total+=1
   p=int(np.searchsorted(t,start,side="left")-1)
   if p<0:ex["no_past_anchor"]+=1;continue
   age=start-t[p]
   if age>gap+1e-10:ex["anchor_age"]+=1;continue
   left=t[p]-lag
   if left<t[0]-1e-10:ex["lag_left_outside"]+=1;continue
   j=int(np.searchsorted(t,left,side="right")-1)
   if j<0 or j>=p:ex["lag_bracket"]+=1;continue
   maxgap=float(np.max(np.diff(t[j:p+1])))
   if maxgap>gap+1e-10:ex["lag_gap"]+=1;continue
   f=(left-t[j])/(t[j+1]-t[j]);x=xyz[j]+f*(xyz[j+1]-xyz[j])
   ref=np.array([np.interp(left,t[:p+1],xyz[:p+1,v]) for v in range(3)])
   err=float(np.max(np.abs(x-ref)));maxinterp=max(maxinterp,err);assert err<1e-9;checks+=1
   chord=float(np.linalg.norm(xyz[p]-x));path=float(np.sum(np.linalg.norm(np.diff(np.vstack([x,xyz[j+1:p+1]]),axis=0),axis=1)))
   if path<=0 or chord<=0:ex["zero_displacement"]+=1;continue
   assert chord<=path+1e-9;checks+=1
   ds=[float(a[p][v]) for v in attacks if finite(a[p][v]) and a[p][v]>=0]
   if not ds:ex["attack_missing"]+=1;continue
   first=int(np.searchsorted(t,start,side="left"));last=int(np.searchsorted(t,end,side="left"));n=last-first
   assert first==p+1 and n==sum(start<=q<end for q in t) and first==bisect.bisect_left(t.tolist(),start) and last==bisect.bisect_left(t.tolist(),end)
   past=int(np.sum((t>left)&(t<=t[p])))
   assert past==p-int(np.searchsorted(t,left,side="right"))+1;checks+=4
   ipi=[float(a[v][5]) for v in range(first+1,last) if finite(a[v][5]) and a[v][5]>0]
   common=n>=2 and len(ipi)==n-1
   onset=[1000*float(t[v]-t[v-1]) for v in range(first+1,last)]
   speed=math.log1p(chord/lag);attack=math.log1p(min(ds));straight=min(1.,chord/path)
   rr.append({"seq":name,"day":day,"bin":k,"start":start,"end":end,"anchor":float(t[p]),"n":n,"count":math.log1p(n),"ipi":float(np.mean(np.log(ipi))) if common else None,"onset":float(np.mean(np.log(onset))) if common else None,"elapsed":math.log1p(float(t[p]-t[0])),"height":float(xyz[p,2]),"radius":math.log1p(float(np.linalg.norm(xyz[p]))),"age":float(age),"maxgap":maxgap,"past_count":math.log1p(past),"attack":attack,"attack_m":min(ds),"straightness":straight,"speed":speed,"speed_attack":speed*attack,"speed_straight":speed*straight})
 assert total==len(rr)+sum(ex.values());checks+=1
 return rr,dict(ex),total
def weights(a,eq):
 if not eq:return np.full(len(a),1/len(a))
 d=collections.defaultdict(collections.Counter)
 for r in a:d[r["day"]][r["seq"]]+=1
 w=np.array([1/(len(d)*len(d[r["day"]])*d[r["day"]][r["seq"]]) for r in a]);assert abs(w.sum()-1)<1e-12
 return w
def fit(tr,te,fs,response,pen,eq):
 global checks,maxsolve,maxloss
 X=np.array([[1.]+[r[k] for k in fs] for r in tr]);T=np.array([[1.]+[r[k] for k in fs] for r in te])
 y=np.array([r[response] for r in tr]);yt=np.array([r[response] for r in te]);w=weights(tr,eq);wt=weights(te,eq)
 if fs:
  m=w@X[:,1:];sd=np.sqrt(w@((X[:,1:]-m)**2))
  if np.any(sd<=1e-12):return None
  X[:,1:]=(X[:,1:]-m)/sd;T[:,1:]=(T[:,1:]-m)/sd
 reg=np.r_[0,np.full(len(fs),pen)]
 coef=np.linalg.solve(X.T@(w[:,None]*X)+np.diag(reg),X.T@(w*y))
 ref=np.linalg.lstsq(np.vstack([np.sqrt(w)[:,None]*X,np.diag(np.sqrt(reg))]),np.r_[np.sqrt(w)*y,np.zeros(len(reg))],rcond=None)[0]
 err=float(np.max(np.abs(coef-ref)));maxsolve=max(maxsolve,err);assert err<1e-9
 pred=T@coef;loss=float(wt@((yt-pred)**2));direct=sum(float(q)*(float(a)-float(b))**2 for q,a,b in zip(wt,yt,pred));err=abs(loss-direct);maxloss=max(maxloss,err);assert err<1e-10;checks+=2
 return {"loss":loss,"coef":coef.tolist()}
def score(rr,response,pen,eq):
 days=sorted({r["day"] for r in rr})
 if len(days)<5:return {"gate":"insufficient_dates","dates":days}
 folds=[]
 for day in days:
  tr=[r for r in rr if r["day"]!=day];te=[r for r in rr if r["day"]==day]
  if len({r["seq"] for r in tr})<3:return {"gate":"insufficient_train_sequences"}
  f={"day":day,"train":len(tr),"test":len(te),"test_sequences":len({r["seq"] for r in te})}
  for m,fs in features.items():
   v=fit(tr,te,fs,response,pen,eq)
   if v is None:return {"gate":"constant_training_column","day":day,"model":m}
   f[m]=v
  folds.append(f)
 means={m:float(np.mean([f[m]["loss"] for f in folds])) for m in features}
 contrasts={}
 for a,b in pairs:
  gs=[f[a]["loss"]-f[b]["loss"] for f in folds];contrasts[a+"_"+b]={"gain":float(np.mean(gs)),"positive":sum(x>0 for x in gs),"n":len(gs)}
 return {"gate":"eligible","means":means,"contrasts":contrasts,"folds":folds}
def slopes(rr,response):
 out={}
 for label,cond in [("near",lambda d:d<=5),("middle",lambda d:5<d<=15),("far",lambda d:d>15)]:
  a=[r for r in rr if cond(r["attack_m"])]
  groups=collections.defaultdict(list)
  for r in a:groups[r["seq"]].append(r)
  vals=[]
  for k,b in sorted(groups.items()):
   if len(b)<3:continue
   x=np.array([r["speed"] for r in b]);y=np.array([r[response] for r in b]);vx=float(np.mean((x-x.mean())**2));cv=float(np.mean((x-x.mean())*(y-y.mean())))
   if vx<=1e-12:continue
   vals.append({"seq":k,"n":len(b),"cov":cv,"var":vx,"slope":cv/vx})
  out[label]={"bins":len(a),"sequences":len(vals),"positive":sum(v["slope"]>0 for v in vals),"equal_sequence_slope":sum(v["cov"] for v in vals)/sum(v["var"] for v in vals) if vals else None}
 return out
def desc(rr):
 return {"n":len(rr),"dates":len({r["day"] for r in rr}),"sequences":len({r["seq"] for r in rr}),"pulses":sum(r["n"] for r in rr),"zeros":sum(r["n"]==0 for r in rr),"median_count":float(np.median([r["n"] for r in rr])) if rr else None,"median_geomean_ipi":float(np.median([math.exp(r["ipi"]) for r in rr if r["ipi"] is not None])) if any(r["ipi"] is not None for r in rr) else None}
results={}
for name,width,lag,gap,pen,eq in settings:
 rr,ex,total=make(width,lag,gap);common=[r for r in rr if r["ipi"] is not None]
 result={"description":{"all":desc(rr),"common":desc(common),"total_candidate_bins":total,"excluded":ex},"scores":{},"slopes":{}}
 for label,a,response in [("all_count",rr,"count"),("common_count",common,"count"),("common_ipi",common,"ipi"),("common_onset",common,"onset")]:
  result["scores"][label]=score(a,response,pen,eq);result["slopes"][label]=slopes(a,response)
 results[name]=result
 if name=="primary":(out/"primary_bins.json").write_text(json.dumps(rr,indent=2))
report={"source":"10.5061/dryad.mgqnk993n version242522 exact array workbook","sheet_count":len(seq),"raw_pulse_rows":sum(len(s[2]) for s in seq),"features":features,"settings":results,"audit":{"checks":checks,"max_interp_error":maxinterp,"max_independent_solver_coef_error":maxsolve,"max_loss_error":maxloss},"note":"Fixed bins of selected localized pulses; common support conditional on >=2 detections. Attack distance retrospective proxy; state not independently labeled. No true emission/detection probability."}
(out/"result.json").write_text(json.dumps(report,indent=2));print("B38_RESULT",json.dumps(report))
