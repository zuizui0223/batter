"""FG10L: paired local ripe-fruit count and estimated crop mass."""
import csv,io,zipfile,hashlib,json,sys,math,statistics as st
from pathlib import Path
from collections import defaultdict
import openpyxl
src,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
def req(v,m):
    if not v:raise ValueError(m)
def sha(b):return hashlib.sha256(b).hexdigest()
raw=src.read_bytes();req(sha(raw)=="aba21f85752a8fd3a9395cceaab262157870d66379062d8f07078fee7ffc3018","pinned source")
z=zipfile.ZipFile(io.BytesIO(raw));req(z.testzip() is None,"CRC")
n=[n for n in z.namelist() if Path(n).name=="6799010_ThielEtAl_VerticalStratification.xlsx"];req(len(n)==1,"source workbook")
b=z.read(n[0]);req(sha(b)=="5a653b7b119ef94dff96bdfc5a59c02a2b3b226ce80c6d892d8011bae89a54ff","source workbook hash")
w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
defs=list(w["Plant_charact_Expl"].values);print("FG10L_DEFS",json.dumps(defs,default=str,ensure_ascii=False),flush=True)
a=list(w["Plant_characteristics"].values);req(a[0]==("ML_ID","Stratum","Weight","Fruit_abundance","Crop_mass","Partner_diversity"),"exact schema")
def num(x):
    try:
        if x is None or str(x).strip().casefold() in {"","na","nan","n/a","none"}:return None
        v=float(x);return v if math.isfinite(v) else None
    except (ValueError,TypeError):return None
g=defaultdict(dict);audit=[];checks=[]
for v in a[1:]:
    if not any(x is not None for x in v):continue
    plant,layer,weight,count,mass,_=v
    req(plant is not None and layer is not None,"key present")
    plant=str(plant);layer=str(layer).strip().casefold();req(layer not in g[plant],"unique plant-stratum")
    weight,count,mass=map(num,(weight,count,mass))
    req(all(x is None or x>=0 for x in (weight,count,mass)),"nonnegative")
    g[plant][layer]=(weight,count,mass)
    if all(x is not None for x in (weight,count,mass)):
        predicted=weight*count;err=abs(mass-predicted);checks.append((err,max(abs(mass),abs(predicted))))
req(set(k for v in g.values() for k in v)=={"low","middle","high"},"author strata")
# check deterministic rounding at source precision; allow <=0.01 absolute or <=1% relative due to source rounding
print("FG10L_MASS_CHECK",json.dumps({"n":len(checks),"max_abs":max(x for x,y in checks),"max_relative":max(x/max(y,1e-15) for x,y in checks)}),flush=True)
req(all(x<=max(.01,.01*y) for x,y in checks),"crop mass identity not supported")
layers=["low","middle","high"];pairs=[];exclude=[]
for plant,v in sorted(g.items()):
    if set(v)!=set(layers) or any(v[k][j] is None for k in layers for j in [1,2]):
        exclude.append({"plant":plant,"reason":"missing stratum or count/mass"});continue
    c=[v[k][1] for k in layers];m=[v[k][2] for k in layers]
    if min(sum(c),sum(m))<=0:exclude.append({"plant":plant,"reason":"nonpositive total"});continue
    p=[x/sum(c) for x in c];q=[x/sum(m) for x in m]
    req(abs(sum(p)-1)<1e-12 and abs(sum(q)-1)<1e-12,"composition closure")
    pairs.append({"plant":plant,"count":dict(zip(layers,c)),"mass":dict(zip(layers,m)),"count_share":dict(zip(layers,p)),"mass_share":dict(zip(layers,q)),"delta":dict(zip(layers,[y-x for x,y in zip(p,q)])),"total_variation":.5*sum(abs(y-x) for x,y in zip(p,q)),"count_peak":[k for k,x in zip(layers,c) if x==max(c)],"mass_peak":[k for k,x in zip(layers,m) if x==max(m)]})
req(len(pairs)>=2,"complete pairs")
def stats(vals):
    v=list(vals);loo=[st.mean(v[:i]+v[i+1:]) for i in range(len(v))]
    return {"mean":st.mean(v),"median":st.median(v),"min":min(v),"max":max(v),"positive":sum(x>0 for x in v),"negative":sum(x<0 for x in v),"zero":sum(x==0 for x in v),"loo_min":min(loo),"loo_max":max(loo)}
s={k:{"count_mean":st.mean(p["count_share"][k] for p in pairs),"mass_mean":st.mean(p["mass_share"][k] for p in pairs),"delta":stats(p["delta"][k] for p in pairs),"pooled_count_share":sum(p["count"][k] for p in pairs)/sum(sum(p["count"].values()) for p in pairs),"pooled_mass_share":sum(p["mass"][k] for p in pairs)/sum(sum(p["mass"].values()) for p in pairs)} for k in layers}
res={"stage":"FG10L","n_source_plants":len(g),"n_complete":len(pairs),"exclusions":exclude,"mass_identity_checks":len(checks),"mass_max_abs_error":max(x for x,y in checks),"mass_max_relative_error":max(x/max(y,1e-15) for x,y in checks),"mean_profiles":s,"count_high_minus_low":stats(p["count_share"]["high"]-p["count_share"]["low"] for p in pairs),"mass_high_minus_low":stats(p["mass_share"]["high"]-p["mass_share"]["low"] for p in pairs),"tv":stats(p["total_variation"] for p in pairs),"peak_exact_same":sum(p["count_peak"]==p["mass_peak"] for p in pairs),"peak_disjoint":sum(not set(p["count_peak"])&set(p["mass_peak"]) for p in pairs),"tied_count_peaks":sum(len(p["count_peak"])>1 for p in pairs),"tied_mass_peaks":sum(len(p["mass_peak"])>1 for p in pairs),"definitions":defs,"local_only":True}
(out/"paired_plant_profiles.json").write_text(json.dumps(pairs,indent=2)+"\n")
(out/"result.json").write_text(json.dumps(res,indent=2,default=str,ensure_ascii=False)+"\n")
print("FG10L_RESULT",json.dumps(res,default=str,ensure_ascii=False),flush=True)
