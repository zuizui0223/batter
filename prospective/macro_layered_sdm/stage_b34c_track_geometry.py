import sys,pathlib,hashlib,json,datetime,re,collections,csv,math
import numpy as np
from scipy.io import loadmat
from scipy.optimize import minimize
from scipy.special import expit
from openpyxl import load_workbook
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
pins={"3D_Tracks.7z":"a043dcaa3c4181afa709d6cd2e8cf7351c31a16bdb18491de6e30fe36769c080","AudioDetections.7z":"762cf292bfe9c84b7027f341bf0f2834263ea7a445d16a82052dc82a211f3028","AudioVideoData.xlsx":"ff6de9abb4c20f71cf3c1c1670596a9b628b779824b9e319ce30a6a54d813810","Scenes.7z":"dfd353d0f435a020f310926cd9f66fed75629bc6613b4339d96925c5fc535a6f","MatlabCode.7z":"7ba494a493db03bb3e286d18d8dc86d1ec6adf7ab15f5581a998a63418a9c671","README.txt":"117d20157c5eea40ace87d9c249b78d5a2d4f5e61ba04ba7fe3b7925fda9b0b4"}
for name,sha in pins.items(): assert hashlib.sha256((root/name).read_bytes()).hexdigest()==sha,name
readme=(root/"README.txt").read_text()
print("README",readme)
code="\n".join(p.read_text(errors="replace") for p in root.rglob("*.m"))
refs=[l.strip() for l in code.splitlines() if re.search(r"\bmicsr\b",l)]
print("MICS_SOURCE_LINES",json.dumps(refs[:50]))
wb=load_workbook(root/"AudioVideoData.xlsx",read_only=True,data_only=True)
raw=list(wb["Hoary Passes"].values);header=list(raw[0]);print("HEADER",header)
labels=collections.Counter();scenes={};scene_audit=[]
for p in sorted(root.rglob("Layout*.mat")):
 d=loadmat(p);m=np.asarray(d.get("micsr"),dtype=float);shape=list(m.shape)
 if m.shape==(3,4):m=m.T
 ok=m.shape==(4,3) and np.isfinite(m).all()
 tag=p.stem.replace("Layout","")
 scene_audit.append({"file":p.name,"shape":shape,"valid":bool(ok),"mics":m.tolist() if ok else None})
 if ok:scenes[tag]=m
print("SCENES",json.dumps(scene_audit))
# README plus source code references (if any) establish named shared coordinate array; never infer AGL.
frame_documented=("micsr" in readme or bool(refs)) and "meter" in readme.lower()
def clean(v):return str(v or "").strip()
events=[]
for i,r in enumerate(raw[1:],2):
 if not any(x is not None for x in r):continue
 date,video,audio,label=r[:4]
 label=clean(label).lower();labels[label]+=1
 stem=pathlib.Path(clean(video)).stem
 datev=date.date() if isinstance(date,datetime.datetime) else date
 try:
  night=datetime.datetime.strptime(stem[:8],"%m-%d-%y").date()
  valid_date=datev==night
 except Exception:
  night=None;valid_date=False
 events.append({"row":i,"video":stem,"audio":clean(audio),"label":label,"night":str(night),"date_valid":valid_date})
vc=collections.Counter(x["video"] for x in events);ac=collections.Counter((x["night"],x["audio"]) for x in events)
tracks=list(root.rglob("*AutoXYZ*.csv"));audios=list((root/"AudioDetections").rglob("*.csv"))
result=[];checks=6;maxdist=0.0
for x in events:
 a=dict(x);reason=None
 if not x["date_valid"]:reason="date_mismatch"
 elif vc[x["video"]]!=1 or ac[(x["night"],x["audio"])]!=1:reason="duplicate_key"
 elif x["label"] not in {"none","micro","regular","normal"}:reason="unadmitted_label"
 candidates=[p for p in tracks if p.stem in {x["video"]+"AutoXYZ",x["video"]+"AutoXYZ2"}]
 a["track_candidates"]=[p.name for p in candidates]
 night=datetime.date.fromisoformat(x["night"]) if x["date_valid"] else None
 if night:
  key=f"{night.month}-{night.day}"
  af=[p for p in audios if p.stem.lower()==pathlib.Path(x["audio"]).stem.lower() and f"{night.month}-{night.day}-{night.year}" in p.parts]
  a["audio_matches"]=len(af)
  if len(af)==1:
   a["audio_finite_cells"]=sum(1 for v in re.split(r"[,\s]+",af[0].read_text(errors="replace").strip()) if v and v.lower()!="nan" and re.fullmatch(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?",v))
 else:key=""
 if not reason and len(candidates)!=1:reason="no_unique_track"
 if not reason and (not frame_documented or key not in scenes):reason="scene_or_coordinate_support"
 if not reason:
  try:arr=np.genfromtxt(candidates[0],delimiter=",",ndmin=2)
  except Exception:arr=np.empty((0,0))
  if arr.shape[1]!=4:reason="track_schema"
  else:
   arr=arr[np.isfinite(arr).all(axis=1)];dt=np.diff(arr[:,0]);xyz=arr[:,1:]
   if len(arr)<4 or np.any(dt<=0) or arr[-1,0]<=arr[0,0]:reason="time_support"
   else:
    delta=np.linalg.norm(np.diff(xyz,axis=0),axis=1);good=dt<=.2
    if sum(good)<3:reason="segment_support"
    else:
     speed=float(np.median(delta[good]/dt[good]));d=np.linalg.norm(xyz[:,None,:]-scenes[key][None,:,:],axis=2);mind=float(np.min(d))
     ref=min(math.dist(tuple(p),tuple(m)) for p in xyz for m in scenes[key]);maxdist=max(maxdist,abs(ref-mind));assert abs(ref-mind)<1e-10;checks+=1
     if speed<=0 or mind<=0:reason="nonpositive_log_predictor"
     else:a.update(n_points=len(arr),span=float(arr[-1,0]-arr[0,0]),range_m=mind,z=float(np.median(xyz[:,2])),speed=speed,segments=int(sum(good)),y=int(x["label"]!="none"),normal=int(x["label"] in {"regular","normal"}))
 a["excluded"]=reason;result.append(a)
eligible=[x for x in result if x["excluded"] is None]
print("SUPPORT",json.dumps({"labels":labels,"excluded":collections.Counter(x["excluded"] or "eligible" for x in result),"night_counts":collections.Counter(x["night"] for x in eligible),"audio_presence":collections.Counter(x.get("audio_matches",-1) for x in result),"frame_documented":frame_documented}))
def summarize(a):
 return {"n":len(a),"detected":sum(x["y"] for x in a),"normal":sum(x["normal"] for x in a),**{k:{"median":float(np.median([x[k] for x in a])),"min":min(x[k] for x in a),"max":max(x[k] for x in a)} for k in ["span","range_m","z","speed"]}} if a else {"n":0}
desc={"all":summarize(eligible),"by_label":{k:summarize([x for x in eligible if x["label"]==k]) for k in sorted({x["label"] for x in eligible})},"by_night":{k:summarize([x for x in eligible if x["night"]==k]) for k in sorted({x["night"] for x in eligible})}}
features={"N":[],"R":["range_m"],"RT":["range_m","span"],"RTH":["range_m","span","z"],"RTHV":["range_m","span","z","speed"]}
def design(rows,ks):
 return np.array([[1.]+[x[k] if k=="z" else math.log(x[k]) for k in ks] for x in rows],dtype=float)
def weight(rows,eq):
 c=collections.Counter(x["night"] for x in rows);return np.array([1/(len(c)*c[x["night"]]) if eq else 1/len(rows) for x in rows])
def score(outcome,eq,pen):
 global checks
 nights=sorted({x["night"] for x in eligible})
 if len(nights)<5:return {"gate":"fewer_than_5_nights","nights":len(nights)}
 folds=[]
 for n in nights:
  tr=[x for x in eligible if x["night"]!=n];te=[x for x in eligible if x["night"]==n];y=np.array([x[outcome] for x in tr]);yt=np.array([x[outcome] for x in te]);w=weight(tr,eq)
  if len(set(y))<2:return {"gate":"one_class_training","night":n}
  fold={"night":n,"n":len(te),"detected":int(sum(yt))}
  for mod,ks in features.items():
   X=design(tr,ks);T=design(te,ks)
   if ks:
    mu=w@X[:,1:];sd=np.sqrt(w@((X[:,1:]-mu)**2))
    if np.any(sd<1e-12):return {"gate":"constant_training_predictor","night":n,"model":mod}
    X[:,1:]=(X[:,1:]-mu)/sd;T[:,1:]=(T[:,1:]-mu)/sd
   def fg(b):
    z=X@b;return float(w@(np.logaddexp(0,z)-y*z)+pen/2*np.dot(b[1:],b[1:])), X.T@(w*(expit(z)-y))+np.r_[0,pen*b[1:]]
   b=np.zeros(X.shape[1]);p=float(w@y);b[0]=math.log(p/(1-p))
   opt=minimize(fg,b,jac=True,method="BFGS",options={"gtol":1e-10,"maxiter":1000})
   g=float(np.max(np.abs(fg(opt.x)[1])));assert g<1e-7,(n,mod,g);checks+=1
   z=T@opt.x;ce=float(np.mean(np.logaddexp(0,z)-yt*z))
   fold[mod]={"loss":ce,"slope":opt.x[1:].tolist(),"gradient":g}
  folds.append(fold)
 means={k:float(np.mean([f[k]["loss"] for f in folds])) for k in features}
 contrasts={}
 for a,b in [("N","R"),("R","RT"),("RT","RTH"),("RTH","RTHV")]:
  g=[f[a]["loss"]-f[b]["loss"] for f in folds];contrasts[a+"_"+b]={"gain":float(np.mean(g)),"positive":sum(x>0 for x in g),"n":len(g)}
 return {"gate":"eligible","means":means,"contrasts":contrasts,"folds":folds}
scores={name:score(y,eq,pen) for name,y,eq,pen in [("primary","y",True,.05),("event_weighted","y",False,.05),("ridge20","y",True,.2),("regular_only","normal",True,.05)]} if eligible else {}
report={"source":"10.5061/dryad.pc1q122, exact six archived files","frame_documented":frame_documented,"source_labels":dict(labels),"excluded":dict(collections.Counter(x["excluded"] or "eligible" for x in result)),"scene_audit":scene_audit,"descriptive":desc,"scores":scores,"audit":{"checks":checks,"max_distance_discrepancy":maxdist},"note":"Selected source-classified events, no calibrated height AGL or instrument/emission separation; no B30 K."}
(out/"events.json").write_text(json.dumps(result,indent=2));(out/"result.json").write_text(json.dumps(report,indent=2));print("B34C_RESULT",json.dumps(report))
