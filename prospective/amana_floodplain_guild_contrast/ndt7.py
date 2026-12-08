"""NDT7 frozen conditional stress test, not a fitted or validated SDM."""
from pathlib import Path
import sys, json, hashlib, io, zipfile
import numpy as np
import pandas as pd
from scipy.special import expit, xlogy
from scipy.stats import spearmanr

ROOT,OUT=map(Path,sys.argv[1:3]);OUT.mkdir(exist_ok=True,parents=True)
PINS={"H.csv":"a6ea90ea7cad52eb83c233bbd9b41220f2217b1f","species.csv":"be1dbca89036a6d97804355fe274052a72928824","parents.csv":"2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe","summary.json":"e7fccbef9d4437509372a233d0ac8d29c1014668","env.gz":"97d0133b82bccb891dcffe4468f83765b949e7d3"}
for f,h in PINS.items():
 b=(ROOT/f).read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==h,f
H=pd.read_csv(ROOT/"H.csv");S=pd.read_csv(ROOT/"species.csv").set_index("species")
PM=pd.read_csv(ROOT/"parents.csv").set_index("parent");E=pd.read_csv(ROOT/"env.gz",compression="gzip")
summ=json.loads((ROOT/"summary.json").read_text());env=summ["refEnvironment"]
assert len(S)==25 and len(H)==10563 and not H.duplicated(["parent","species"]).any()
assert H.H.between(0,1,inclusive="right").all() and H.H.gt(0).all()
E["parent"]=E.parent_row.astype(int)*360+E.parent_col.astype(int)
hull=np.array(summ["hull"]);diff=np.roll(hull,-1,axis=0)-hull
v=E[["canopy","profile"]].to_numpy()[:,None,:]-hull[None,:,:]
inside=(diff[None,:,0]*v[:,:,1]-diff[None,:,1]*v[:,:,0]>=-1e-8).all(1)
E=E.loc[inside & E.parent.isin(H.groupby("parent").size().loc[lambda x:x>=2].index)].copy()
assert len(E)==18639 and E.parent.nunique()==491 and not E.duplicated(["row","col"]).any()
assert set(E.parent)==set(PM.index)
C={"artibeus_lituratus","artibeus_obscurus","artibeus_planirostris","uroderma_bilobatum"}
U={"carollia_perspicillata","rhinophylla_pumilio","sturnira_tildae"}
assert C|U<=set(S.index) and not C&U
D={"model_traits":pd.DataFrame(np.column_stack([np.log(S.AR),np.log(S.PF),S.plant_fraction]),index=S.index)}
D["model_traits"]=(D["model_traits"]-D["model_traits"].mean())/D["model_traits"].std(ddof=0)
raw=(ROOT/"b57.zip").read_bytes();assert hashlib.sha256(raw).hexdigest()=="8fe6ac6bf59b19ddb8deab97917ab113f99afd53068d8decfd2f7954274dd213"
with zipfile.ZipFile(io.BytesIO(raw)) as z:
 assert z.testzip() is None
 k=[n for n in z.namelist() if n.endswith("fine_trait_mapping.csv")];assert len(k)==1
 T=pd.read_csv(io.BytesIO(z.read(k[0])))
T["species"]=T.species.str.strip().str.lower().str.replace(" ","_",regex=False)
assert T.species.is_unique
T=T.set_index("species")
for tag,cols,n in [("physical",["AR","WL_N_m2"],264),("skeletal",["LD3_FL","LD5_FL"],76)]:
 x=T[cols].astype(float);x=x.loc[np.isfinite(x).all(axis=1)&(x>0).all(axis=1)]
 assert len(x)==n,(tag,len(x))
 x=np.log(x);D[tag]=((x-x.mean())/x.std(ddof=0)).reindex(S.index)
A={"checks":0,"mass_max":0.,"constrained_max":0.,"source_max":0.,"contrast_max":0.,"partition_max":0.,"zero_max":0.}
def ck(name,x,tol=1e-9):
 v=float(np.max(np.abs(x),initial=0));A[name]=max(A[name],v);A["checks"]+=int(np.size(x))
 assert v<tol,(name,v)
def div(x,y):
 return np.divide(x,y,out=np.full(np.broadcast_shapes(np.shape(x),np.shape(y)),np.nan),where=y>0)
def metrics(q,h,c,u,sp):
 W=h[None,:]*q;L=h[None,:]*(1-q);tot=h.sum()
 ck("mass_max",W+L-h)
 m=W.sum(1);l=L.sum(1);pu=W/m[:,None];pl=L/l[:,None];p0=h/tot
 ent=lambda p:-xlogy(p,p).sum(axis=-1)
 info=ent(p0)-(m/tot*ent(pu)+l/tot*ent(pl))
 cu=(W[:,c].sum(1)/h[c].sum());uu=W[:,u].sum(1)/h[u].sum()
 out={"upper_mass_fraction":m/tot,"upper_mass":m,"lower_mass":l,"upper_D1":np.exp(ent(pu)),"lower_D1":np.exp(ent(pl)),"upper_D2":1/(pu**2).sum(1),"lower_D2":1/(pl**2).sum(1),"species_layer_MI":info,"species_layer_beta":np.exp(info),"guild_overlap":1-np.abs(cu-uu),"guild_signed_gap":cu-uu}
 for tag,traits in D.items():
  x=traits.reindex(sp).to_numpy(float);valid=np.isfinite(x).all(1)
  if valid.sum()<3:continue
  x=x[valid];hw=h[valid];w=W[:,valid];ll=L[:,valid];p=hw/hw.sum()
  mu=p@x
  pooled=2*(p@(x*x).sum(1)-np.sum(mu*mu))
  if pooled<=1e-12:continue
  a=w.sum(1);b=ll.sum(1);pU=w/a[:,None];pL=ll/b[:,None]
  muU=pU@x;muL=pL@x
  fU=2*(pU@(x*x).sum(1)-(muU*muU).sum(1))
  fL=2*(pL@(x*x).sum(1)-(muL*muL).sum(1))
  within=(a*fU+b*fL)/(a+b)
  part=1-within/pooled
  check=2*a*b/(a+b)**2*((muU-muL)**2).sum(1)/pooled
  ck("partition_max",part-check)
  assert (part>=-1e-9).all() and (part<=1+1e-9).all()
  out.update({tag+"_upper_rao":fU,tag+"_lower_rao":fL,tag+"_within_rao":within,tag+"_between_fraction":part,tag+"_known_n":np.full(len(q),valid.sum()),tag+"_coverage":np.full(len(q),valid.sum()/len(sp))})
 return out
def solve_shift(z,h,mask,target):
 lo=np.full(len(z),-60.);hi=-lo
 for _ in range(55):
  mid=(lo+hi)/2
  val=expit(z[:,mask]+mid[:,None])@h[mask]
  lo=np.where(val<target,mid,lo);hi=np.where(val>=target,mid,hi)
 return (lo+hi)/2
dV=np.log(24.69047619047619/3.0475);dI=np.log(24.69047619047619/2.2698412698412698)
scenarios=[("zero",0.,"lower")]+[(f"{label}_{mode}",d,mode) for label,d in [("half",dV/2),("varzea",dV),("igapo",dI)] for mode in ["lower","canopy","symmetric","constrained","toward"]]
rows=[];nc=0;support=[];inc=0
for parent,e in E.groupby("parent",sort=True):
 hh=H.loc[H.parent==parent].set_index("species");sp=hh.index.to_list();h=hh.H.to_numpy();m=S.loc[sp];pm=PM.loc[parent]
 assert len(sp)==pm.n and len(e)==pm.fine_cells
 a=(e.canopy.to_numpy()-env["canopy"]["mean"])/env["canopy"]["sd"]
 b=(e.profile.to_numpy()-env["profile"]["mean"])/env["profile"]["sd"]
 z=m.alpha.to_numpy()[None,:]+a[:,None]*m[["ARreported_canopy","PFreported_canopy","plant_canopy"]].sum(axis=1).to_numpy()[None,:]+b[:,None]*m[["ARreported_profile","PFreported_profile","plant_profile"]].sum(axis=1).to_numpy()[None,:]
 q=expit(z);ck("source_max",np.mean(q@h/h.sum())-pm.upper_mass);inc+=len(e)*len(sp)
 c=np.array([s in C for s in sp]);u=np.array([s in U for s in sp])
 if not c.any() or not u.any():continue
 nc+=len(e);support.append((int(parent),len(e),len(sp),int(c.sum()),int(u.sum())))
 base=metrics(q,h,c,u,sp);co=c|u;cu=(q[:,c]@h[c])/h[c].sum();uu=(q[:,u]@h[u])/h[u].sum()
 def save(label,out):
  rr={"parent":int(parent),"lat":float(pm.lat),"lon":float(pm.lon),"cells":len(e),"species":len(sp),"nC":int(c.sum()),"nU":int(u.sum()),"scenario":label}
  for k,v in out.items():
   rr[k]=float(np.mean(v));rr["delta_"+k]=float(np.mean(v-base[k]));rr["pos_"+k]=float(np.mean(v-base[k]>1e-10));rr["neg_"+k]=float(np.mean(v-base[k]<-1e-10))
  rows.append(rr)
 save("baseline",base)
 for label,d,mode in scenarios:
  zz=z.copy()
  if mode=="lower":zz[:,u]+=d
  if mode=="canopy":zz[:,c]-=d
  if mode in ["symmetric","constrained"]:
   zz[:,c]-=d/2;zz[:,u]+=d/2
   if mode=="constrained":
    target=q[:,co]@h[co];shift=solve_shift(zz,h,co,target);zz[:,co]+=shift[:,None]
    ck("constrained_max",expit(zz[:,co])@h[co]-target)
  if mode=="toward":
   need=solve_shift(z,h,u,cu*h[u].sum())
   zz[:,u]+=np.minimum(d,np.maximum(0.,need))[:,None]
  else:
   # every C-U pair logit gap decreases by same amount
   ck("contrast_max",(zz[:,c]-z[:,c])[:,:,None]-(zz[:,u]-z[:,u])[:,None,:]+d)
  qq=expit(zz);ck("mass_max",qq[:,~co]-q[:,~co])
  out=metrics(qq,h,c,u,sp)
  if d==0:
   for k in base:ck("zero_max",out[k]-base[k])
  save(label,out)
assert inc==412987
df=pd.DataFrame(rows);df.to_csv(OUT/"parent_scenarios.csv.gz",index=False,compression={"method":"gzip","mtime":0})
keys=[k for k in df.columns if k not in ["parent","lat","lon","cells","species","nC","nU","scenario"] and not k.startswith(("delta_","pos_","neg_"))]
def stats(g,k):
 t=g.loc[g[k].notna()]
 if len(t)==0:return None
 x=t["delta_"+k];w=t.cells
 return {"parents":len(t),"cells":int(w.sum()),"mean":float(t[k].mean()),"delta":float(x.mean()),"fine_weighted_delta":float(np.average(x,weights=w)),"parent_positive":float((x>1e-10).mean()),"parent_negative":float((x< -1e-10).mean()),"fine_positive":float(np.average(t["pos_"+k],weights=w)),"fine_negative":float(np.average(t["neg_"+k],weights=w)),"delta_p05_p95":np.quantile(x,[.05,.95]).tolist()}
out={label:{k:stats(g,k) for k in keys} for label,g in df.groupby("scenario")}
baseline=df[df.scenario=="baseline"].set_index("parent")
ranks={}
for label,g in df.groupby("scenario"):
 if label in ("zero","baseline"):continue
 g=g.set_index("parent");ranks[label]={}
 for k in ["species_layer_MI","guild_overlap","model_traits_between_fraction","physical_between_fraction","skeletal_between_fraction"]:
  if k not in g:continue
  x=baseline[k];y=g["delta_"+k];ok=x.notna()&y.notna()
  val=spearmanr(x[ok],y[ok]).statistic if ok.sum()>2 else np.nan
  ranks[label][k]=float(val) if np.isfinite(val) else None
summary={"source":{"parents":491,"fine_cells":18639,"species":25,"incidences":inc},"eligible":{"parents":len(support),"fine_cells":nc,"guilds":{"C":sorted(C),"U":sorted(U)},"trait_roster":{k:int(np.isfinite(v.to_numpy()).all(1).sum()) for k,v in D.items()}},"magnitudes":{"varzea":dV,"igapo":dI},"audit":A,"scenarios":out,"ranks":ranks}
(OUT/"result.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("NDT7="+json.dumps({"eligible":summary["eligible"],"magnitudes":summary["magnitudes"],"audit":A,"selected":{k:{m:v for m,v in t.items() if m in ["upper_mass_fraction","upper_D1","lower_D1","upper_D2","lower_D2","species_layer_MI","species_layer_beta","guild_overlap","guild_signed_gap","model_traits_between_fraction","physical_between_fraction","skeletal_between_fraction"]} for k,t in out.items() if k in ["baseline","varzea_lower","varzea_constrained","varzea_toward","igapo_lower","igapo_constrained","igapo_toward"]}},separators=(",",":"),allow_nan=False),flush=True)
