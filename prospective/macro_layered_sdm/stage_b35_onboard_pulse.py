import sys,pathlib,hashlib,zipfile,io,csv,datetime,math,json,collections,bisect,xml.etree.ElementTree as ET
import numpy as np
from scipy.optimize import minimize
from scipy.special import xlogy
root=pathlib.Path(sys.argv[1]); out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
archive=(root/"niga.zip").read_bytes()
assert sha(archive)=="a74b430211ac0b8efe5ef42c711f8b998867effc6a830ece4d90c7afe7812f45"
pins={"Acoustic-GPS_logger(GPS_coordinate).CSV":"ba2ff65768b458a541737cb359325c81de5f094a9be898489102f64ff4dc2cb5","Acoustic-GPS_logger(GPS_coordinate).kml":"08f174ef966c2f4f3e6918a9f44e0efb8951828bb0c25d5a1b24e96ffe9a7393","Acoustic-GPS_logger(Pulse_emission_timing).xlsx":"70bb6b22c70f8e410f36c718102144c1f0d0fd661b75ecce58951eae1159a87f","Microphone-array_data.xlsx":"0343ca7db720e32f5269877da5eefa44007bf99b4b1a81ebb12f24bcf8be1c0a","README.md":"d8ff1f7bebb3c3835e3e6c59262ac2372ab560ef3fb733f9838e819c67ec1093"}
with zipfile.ZipFile(io.BytesIO(archive)) as z:
 assert z.testzip() is None
 files={}
 for k,h in pins.items():
  n=[n for n in z.namelist() if n==k or n.endswith("/"+k)]
  assert len(n)==1
  files[k]=z.read(n[0]);assert sha(files[k])==h,k
print("README",files["README.md"].decode(errors="replace"))
gps=list(csv.DictReader(io.StringIO(files["Acoustic-GPS_logger(GPS_coordinate).CSV"].decode("utf-8-sig"))))
ns={"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
with zipfile.ZipFile(io.BytesIO(files["Acoustic-GPS_logger(Pulse_emission_timing).xlsx"])) as z:
 assert z.testzip() is None
 rows=ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//m:row",ns)
 times=[]
 for r in rows:
  cells=r.findall("m:c",ns);assert len(cells)==1 and cells[0].get("r").startswith("A")
  times.append(float(cells[0].find("m:v",ns).text)*86400)
pulses=np.array(times)
assert len(gps)==371 and len(pulses)==28935
assert np.isfinite(pulses).all() and np.min(np.diff(pulses))>=0 and 72000<=pulses[0]<pulses[-1]<75600
def sec(t):
 h,m,s=t.strip().split(":");return int(h)*3600+int(m)*60+float(s)
def utcsec(t):
 t=t.strip();v=t.split(".")[0].zfill(6);assert len(v)==6
 return (int(v[:2])*3600+int(v[2:4])*60+float(v[4:]+("."+t.split(".")[1] if "." in t else ""))+32400)%86400
def coord(t,h):
 v=float(t);d=math.floor(v/100);m=v-d*100;assert 0<=m<60
 return (d+m/60)*(-1 if h.strip() in ("S","W") else 1)
g=[]
for r in gps:
 try:
  lat=coord(r["latitude"],r["north and south"]);lon=coord(r["longitude"],r["east and west"])
  x={"jst":sec(r["JST time"]),"utc":utcsec(r["UTC time [hhmmss]"]),"lat":lat,"lon":lon,"alt":float(r["altitude asl [m]"]),"hdop":float(r["HDOP"]),"quality":int(r["GPS fix quality"]),"date":r["JST date"]}
  x["valid"]=all(math.isfinite(x[k]) for k in ["lat","lon","alt","jst","utc","hdop"]) and x["quality"]>0 and x["hdop"]>0 and abs(lat)<=90 and abs(lon)<=180
 except (ValueError,AssertionError,KeyError):x={"valid":False}
 g.append(x)
assert all(x.get("date")=="2021/7/31" for x in g if x["valid"])
vg=[x for x in g if x["valid"]]
for k in ["jst","utc"]:assert all(b[k]>a[k] for a,b in zip(vg,vg[1:])),k
checks=10;max_dist=0;max_score=0;max_grad=0;max_independent_fit=0
def stats(a):
 a=np.asarray(a,dtype=float)
 return {"n":len(a),"min":float(np.min(a)),"q25":float(np.quantile(a,.25)),"median":float(np.median(a)),"q75":float(np.quantile(a,.75)),"max":float(np.max(a)),"mean":float(np.mean(a))} if len(a) else {"n":0}
R=6371008.8
def distance(a,b):
 global checks,max_dist
 la,lb,dl=math.radians(a["lat"]),math.radians(b["lat"]),math.radians(b["lon"]-a["lon"])
 h=math.sin((lb-la)/2)**2+math.cos(la)*math.cos(lb)*math.sin(dl/2)**2
 d=2*R*math.asin(math.sqrt(min(1,max(0,h))))
 def v(x):
  lat,lon=map(math.radians,[x["lat"],x["lon"]]);return np.array([math.cos(lat)*math.cos(lon),math.cos(lat)*math.sin(lon),math.sin(lat)])
 u,w=v(a),v(b);ref=R*math.atan2(np.linalg.norm(np.cross(u,w)),float(u@w));max_dist=max(max_dist,abs(d-ref))
 assert abs(d-ref)<1e-6;checks+=1
 return d
settings=[("primary","jst",2,6,False,False,.05),("positive_only","jst",2,6,True,False,.05),("utc_clock","utc",2,6,False,False,.05),("hdop15","jst",1.5,6,False,False,.05),("gap11","jst",2,11,False,False,.05),("unique_timestamps","jst",2,6,False,True,.05),("ridge20","jst",2,6,False,False,.2)]
features={"N":[],"V":["v"],"VZ":["v","vz"],"VZA":["v","vz","alt"]}
def build(clock,hdop,gap,positive,unique):
 global checks
 p=np.unique(pulses) if unique else pulses
 pp=p.tolist();rows=[];excluded=collections.Counter()
 for i,(a,b) in enumerate(zip(g,g[1:])):
  if not(a["valid"] and b["valid"]):excluded["invalid_fix"]+=1;continue
  if max(a["hdop"],b["hdop"])>hdop:excluded["hdop"]+=1;continue
  lo,hi=a[clock],b[clock];dt=hi-lo
  if dt<4 or dt>gap:excluded["gap"]+=1;continue
  if lo<p[0] or hi>p[-1]:excluded["outside_pulse_span"]+=1;continue
  block=int((lo-72000)//300)
  if hi>72000+300*(block+1):excluded["cross_block"]+=1;continue
  k=int(np.searchsorted(p,hi,side="left")-np.searchsorted(p,lo,side="left"))
  assert k==bisect.bisect_left(pp,hi)-bisect.bisect_left(pp,lo)==int(np.count_nonzero((p>=lo)&(p<hi)));checks+=2
  if positive and k==0:excluded["zero_count"]+=1;continue
  d=distance(a,b)
  rows.append({"i":i,"lo":lo,"hi":hi,"dt":dt,"block":block,"count":k,"v":d/dt,"vz":abs(b["alt"]-a["alt"])/dt,"signed_vz":(b["alt"]-a["alt"])/dt,"alt":(a["alt"]+b["alt"])/2})
 assert sum(excluded.values())+len(rows)==len(g)-1;checks+=1
 eligible=collections.Counter(r["block"] for r in rows)
 blocks=sorted(b for b,n in eligible.items() if n>=10)
 return rows,blocks,dict(excluded),dict(eligible)
def design(rows,fs):
 return np.array([[1]+[math.log1p(r[k]) if k!="alt" else r[k] for k in fs] for r in rows],float)
def loss(y,mu):return 2*(xlogy(y,y)-xlogy(y,mu)-y+mu)
def fit(tr,te,fs,pen):
 global checks,max_score,max_grad,max_independent_fit
 X=design(tr,fs);T=design(te,fs);y=np.array([r["count"] for r in tr],float);yt=np.array([r["count"] for r in te],float)
 off=np.log([r["dt"] for r in tr]);ot=np.log([r["dt"] for r in te]);c=collections.Counter(r["block"] for r in tr);w=np.array([1/(len(c)*c[r["block"]]) for r in tr])
 if fs:
  avg=w@X[:,1:];sd=np.sqrt(w@((X[:,1:]-avg)**2))
  if np.any(sd<1e-10):return None
  X[:,1:]=(X[:,1:]-avg)/sd;T[:,1:]=(T[:,1:]-avg)/sd
 if not w@y>0:return None
 reg=np.r_[0,np.full(len(fs),pen)]
 def fg(b):
  z=off+X@b;mu=np.exp(np.clip(z,-700,700))
  return float(w@(mu-y*z)+.5*np.dot(reg,b*b)),X.T@(w*(mu-y))+reg*b,mu
 b=np.zeros(X.shape[1]);b[0]=math.log((w@y)/(w@np.exp(off)))
 start=b.copy()
 for step in range(100):
  val,gr,mu=fg(b)
  if np.max(np.abs(gr))<1e-9:break
  H=X.T@((w*mu)[:,None]*X)+np.diag(reg)
  delta=np.linalg.solve(H,gr)
  t=1.
  while t>1e-10 and fg(b-t*delta)[0]>val+1e-12:t*=.5
  b-=t*delta
 gr=float(np.max(np.abs(fg(b)[1])));assert gr<2e-6,gr;max_grad=max(max_grad,gr)
 opt=minimize(lambda v:fg(v)[:2],start,jac=True,method="BFGS",options={"gtol":1e-9,"maxiter":1000})
 err=float(np.max(np.abs(b-opt.x)));max_independent_fit=max(max_independent_fit,err);assert err<2e-5,(err,opt.message)
 mu=np.exp(ot+T@b);dev=float(np.mean(loss(yt,mu)))
 direct=2*np.mean([a*math.log(a/m)-a+m if a>0 else m for a,m in zip(yt,mu)])
 max_score=max(max_score,abs(dev-direct));assert abs(dev-direct)<1e-9;checks+=3
 return {"loss":dev,"coef":b.tolist(),"gradient":gr}
result={}
for name,clock,hdop,gap,pos,uniq,pen in settings:
 rows,blocks,excluded,support=build(clock,hdop,gap,pos,uniq)
 folds=[]
 if len(blocks)>=5:
  for block in blocks:
   lo=72000+300*block;hi=lo+300
   tr=[r for r in rows if r["block"] in blocks and r["block"]!=block and (r["hi"]<=lo-30 or r["lo"]>=hi+30)];te=[r for r in rows if r["block"]==block]
   f={"block":block,"train":len(tr),"test":len(te),"test_counts":sum(r["count"] for r in te)}
   for m,fs in features.items():f[m]=fit(tr,te,fs,pen)
   if any(f[m] is None for m in features):continue
   folds.append(f)
 desc={"intervals":len(rows),"zero":sum(r["count"]==0 for r in rows),"registered_timings":sum(r["count"] for r in rows),"duration_s":sum(r["dt"] for r in rows),"blocks":blocks,"block_counts":support,"excluded":excluded}
 for k in ["v","vz","alt","count"]:desc[k]=stats([r[k] for r in rows])
 if len(folds)>=5:
  means={m:float(np.mean([f[m]["loss"] for f in folds])) for m in features}
  contrasts={}
  for a,b in zip(features,list(features)[1:]):
   gs=[f[a]["loss"]-f[b]["loss"] for f in folds]
   contrasts[a+"_"+b]={"gain":float(np.mean(gs)),"positive":sum(x>0 for x in gs),"n":len(gs)}
  score={"gate":"eligible","means":means,"contrasts":contrasts,"folds":folds}
 else:score={"gate":"insufficient_block_support","n":len(folds)}
 result[name]={"description":desc,"score":score}
 if name=="primary":(out/"primary_intervals.json").write_text(json.dumps(rows,indent=2))
gaps=np.diff(pulses)
dense=[];start=0
for end in range(1,len(pulses)+1):
 if end==len(pulses) or pulses[end]-pulses[end-1]>=.02:
  if end-start>=5 and pulses[start+4]-pulses[start]<=.1:dense.append((start,end))
  start=end
report={"source":"10.5061/dryad.mgqnk993n version242522","gps_fixes":len(g),"valid_fixes":len(vg),"pulse_times":len(pulses),"unique_pulse_times":len(np.unique(pulses)),"pulse_span_s":[float(pulses[0]),float(pulses[-1])],"pulse_gaps_s":stats(gaps),"clock_jst_minus_utc_s":stats([r["jst"]-r["utc"] for r in vg]),"candidate_dense_runs":len(dense),"candidate_dense_run_spans_s":stats([pulses[b-1]-pulses[a] for a,b in dense]),"published_buzz_count":120,"settings":result,"audit":{"checks":checks,"max_distance_m":max_dist,"max_score_error":max_score,"max_gradient":max_grad,"max_independent_fit_coef_difference":max_independent_fit},"note":"One adult female, registered threshold events within nominal active pulse span; no independent uptime or AGL, no multispecies generalization."}
(out/"result.json").write_text(json.dumps(report,indent=2));print("B35_RESULT",json.dumps(report))
