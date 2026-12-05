import ast,sys,hashlib,io,zipfile,json,math,collections as C,subprocess
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from pyproj import CRS
from scipy import sparse
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(v):return "_".join(str(v).strip().casefold().replace("_"," ").split())
def member(file,zpin,name,pin):
 b=(root/file).read_bytes();assert sha(b)==zpin,file
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  assert z.testzip() is None
  n=[x for x in z.namelist() if x.endswith(name)];assert len(n)==1
  b=z.read(n[0]);assert sha(b)==pin,name
  return b
def npz(b):
 with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}
PIN="db6f0a5584ef5b0d899770d231476c6589cb16b8";META="Data/Ranges/Spatial_metadata.csv"
# Replay only the three verified full-range reader functions, not the earlier analysis.
b=(Path(__file__).parent.parent/"macro_community_fd"/"macro_fd_v4_global_ranges.py").read_bytes()
assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="f3dc5f6e72a0b962330a6d8d0d2a70901ca1ba1b"
a=ast.parse(b.decode());fn=[x for x in a.body if isinstance(x,ast.FunctionDef) and x.name in ["git","blob","read_ranges"]];assert len(fn)==3
exec(compile(ast.Module(body=fn,type_ignores=[]),"pinned_V4_reader","exec"))
rsrc={};names,M0,rs,crs,trans=read_ranges(rsrc);names=np.array([norm(n) for n in names]);assert len(names)==1141 and len(set(names))==1141 and rs==(142,360) and CRS.from_user_input(crs).to_epsg()==6933
assert rsrc["range_source"]["exact_count"]==1162 and not rsrc["range_source"]["count_mismatches"]
tr=np.array([trans.a,trans.b,trans.c,trans.d,trans.e,trans.f])
tax=pd.read_csv(Path("phylacine")/META);tax["key"]=tax["Binomial.1.2"].map(norm);assert tax.key.is_unique
tx=tax.set_index("key").loc[names];family=tx["Family.1.2"].to_numpy(str);genus=tx["Genus.1.2"].to_numpy(str)
assert all(len(set(family[genus==g]))==1 for g in set(genus))
# Original AfroBaT archive and complete cross-table audit.
raw=(root/"afro.zip").read_bytes();assert len(raw)==97758 and sha(raw)=="1635591523c08c3560bf5f2f81d0f7184c8ae7dcb54552601bbc709ae820e7d1" and hashlib.md5(raw).hexdigest()=="6e9870a4801695a53f4eb1fb130d8ee0"
keys=["Class","Order","Suborder","Family","Subfamily","Genus","Species","SpeciesEpithet"];tabs={}
with zipfile.ZipFile(io.BytesIO(raw)) as az:
 assert az.testzip() is None
 for n in az.namelist():
  if not n.endswith(".csv"):continue
  t=pd.read_csv(io.StringIO(az.read(n).decode("cp1252")),dtype=str,keep_default_na=False)
  assert len(t)==320 and t.Code.is_unique and t.SpeciesEpithet.is_unique
  tabs[Path(n).stem.removeprefix("AfroBaT_")]=t.set_index("Code").sort_index()
assert len(tabs)==11
ref=tabs["morphology"];strictbad=set();bad=set();conflicts=[]
def harmon(t):
 v=t[keys].copy();v["Subfamily"]=v.Subfamily.map(lambda x:"" if x.strip().casefold() in ("","na") else x)
 return v
for tab,t in tabs.items():
 assert t.index.equals(ref.index)
 mismatch=t.SpeciesEpithet.map(norm)!=(t.Genus+"_"+t.Species).map(norm)
 strictcross=(t[keys]!=ref[keys]).any(axis=1);cross=(harmon(t)!=harmon(ref)).any(axis=1)
 strictbad.update(t.index[mismatch|strictcross]);bad.update(t.index[mismatch|cross])
 for k in t.index[mismatch|strictcross]:
  conflicts.append({"table":tab,"code":k,"name":t.loc[k,"SpeciesEpithet"],"name_mismatch":bool(mismatch.loc[k]),"differences":{a:[ref.loc[k,a],t.loc[k,a]] for a in keys if ref.loc[k,a]!=t.loc[k,a]}})
assert bad=={"YIN040003002","YIN050003001","YAN070109001","YAN070301007"} and len(strictbad)==12
for t in tabs.values():
 keep=~t.index.isin(bad);assert harmon(t).loc[keep].equals(harmon(ref).loc[keep])
 assert (t.loc[keep,"SpeciesEpithet"].map(norm)==(t.loc[keep,"Genus"]+"_"+t.loc[keep,"Species"]).map(norm)).all()
an=ref.SpeciesEpithet.map(norm).to_numpy();assert len(set(an))==320
domains={"habitat":("foraging_habitat",["Clutter","Clutter_Edge","Open"]),"space":("feeding_space",["Ground","Aerial","Vegetation","Aquatic"]),"method":("feeding_strategy",["Flycatching","Gleaning","Hawking","Trawling","Hovering","Perching"]),"trophic":("trophic_guild",["Insectivorous","Frugivorous","Nectarivorous","Carnivorous"])}
labels={};census={}
for dom,(tab,cols) in domains.items():
 t=tabs[tab][cols];v=t.apply(pd.to_numeric,errors="coerce").to_numpy(float)
 ok=np.isfinite(v);assert np.isin(v[ok],[0,1,2]).all() and all(x in ("NA","") for x in t.to_numpy()[~ok])
 complete=ok.all(1)&(np.nansum(v,axis=1)>0);labels[dom]=(v/2,complete)
 census[dom]={"source_complete":int(complete.sum()),"primary_eligible":int((complete&~ref.index.isin(bad)).sum()),"strict_eligible":int((complete&~ref.index.isin(strictbad)).sum())}
lookup={s:i for i,s in enumerate(an)};ai=np.array([lookup.get(s,-1) for s in names]);matched=ai>=0
validname={k:matched&~ref.index.isin(q)[np.maximum(ai,0)] for k,q in [("primary",bad),("strict",strictbad)]}
# Source range and observed vegetation-profile alignment.
E=npz(member("gedi.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"))
V=npz(member("environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf"))
assert all(np.array_equal(V[k],E[k]) for k in ["row","col","region","regions"])
assert V["values"].shape==(167361,11) and np.isfinite(V["values"]).all() and int(E["epsg"])==6933
assert np.array_equal(E["height_edges_m"],np.arange(0,81,5)) and E["complete"].all() and E["valid"].all()
te=E["transform"];assert tr[1]==tr[3]==te[1]==te[3]==0
reg=list(E["regions"]).index("Africa");idx=np.flatnonzero(E["region"]==reg)
r=E["row"][idx];c=E["col"][idx];x=te[2]+(c+.5)*te[0];y=te[5]+(r+.5)*te[4]
rr=np.floor((y-tr[5])/tr[4]).astype(int);cc=np.floor((x-tr[2])/tr[0]).astype(int)
assert ((rr>=0)&(rr<rs[0])&(cc>=0)&(cc<rs[1])).all()
u,iv,native=np.unique(rr*rs[1]+cc,return_inverse=True,return_counts=True)
M=sparse.csr_matrix(M0[:,u].T.astype(float));n=np.asarray(M.sum(1)).ravel()
A=np.asarray(E["mean_PAVD"][idx],float);assert np.isfinite(A).all() and (A>=0).all() and (A.sum(1)>0).all()
P=A/A.sum(1)[:,None]
def ent(p):
 l=np.zeros_like(p);np.log(p,out=l,where=p>0);return -(p*l).sum(-1)
def av(v):return np.bincount(iv,weights=v,minlength=len(u))/native
pb=np.column_stack([av(P[:,i]) for i in range(16)]);h=av(ent(P));js=ent(pb)-h;upper=av(P[:,4:].sum(1));assert js.min()>-1e-12
F=np.column_stack([av(V["values"][idx,i]) for i in range(11)])
D=pd.DataFrame({"row":u//rs[1],"col":u%rs[1],"native":native,"n":n,"within":h,"between":np.maximum(js,0),"upper20":upper})
D["x"]=tr[2]+(D.col+.5)*tr[0];D["y"]=tr[5]+(D.row+.5)*tr[4]
audit={"checks":0,"maxerr":{}}
def ck(k,x,tol=1e-9):
 er=float(np.max(abs(x))) if np.size(x) else 0.;audit["checks"]+=1;audit["maxerr"][k]=max(audit["maxerr"].get(k,0.),er);assert er<tol,(k,er)
for j in np.linspace(0,len(u)-1,100,dtype=int):
 q=P[iv==j];ck("profile_direct",pb[j]-q.mean(0));ck("entropy_direct",np.array([h[j],js[j]])-np.array([ent(q).mean(),ent(q.mean(0))-ent(q).mean()]));ck("environment_direct",F[j]-V["values"][idx[iv==j]].mean(0),1e-8)
 ck("membership_direct",M.getrow(j).toarray().ravel()-M0[:,u[j]])
np.savez_compressed(out/"all_bat_range_cache.npz",names=names,packed=np.packbits(M0,axis=1),shape=rs,transform=tr,epsg=6933,family=family,genus=genus)
def weights(d,g=5):
 ids=(d.row.to_numpy()//g)*1000+d.col.to_numpy()//g
 _,i,k=np.unique(ids,return_inverse=True,return_counts=True)
 w=1/(len(k)*k[i]);ck("weights",w.sum()-1.)
 return w,ids
def prep(dom,arm):
 v,complete=labels[dom];known=validname[arm]&complete[np.maximum(ai,0)]
 K=M[:,known];W=v[ai[known]];k=np.asarray(K.sum(1)).ravel();den=np.maximum(k,1)
 CWM=K@W/den[:,None];Q=2*((K@(W*W))/den[:,None]-CWM*CWM).mean(1)
 assert Q.min()>-1e-10;Q=np.maximum(Q,0)
 cov=k/np.maximum(n,1);lo=cov*cov*Q;hi=lo+1-cov*cov
 assert ((hi>=lo-1e-12)&(hi<=1+1e-12)).all()
 typ=K@(W==1).astype(float);anyuse=K@(W>0).astype(float)
 return {"known":known,"K":K,"W":W,"k":k,"coverage":cov,"CWM":CWM,"Q":Q,"Qlower":lo,"Qupper":hi,"typical":typ,"any":anyuse}
def decomp(p,keep,group):
 K=p["K"][keep];W=p["W"];k=p["k"][keep];act=np.asarray(K.sum(0)).ravel()>0;group=group[p["known"]];v=W[:,2]-W[:,0];f=np.zeros_like(v)
 for g in set(group[act]):
  j=(group==g)&act;f[j]=v[j].mean()
 a=K@v/k;fb=K@f/k;res=K@(v-f)/k;ck("CWM_decomposition",a-fb-res)
 return a,fb,res,act,f
def stat(d,p,keep,grain):
 dd=d.loc[keep].reset_index(drop=True);w,ids=weights(dd,grain)
 v=p["W"];K=p["K"][keep];k=p["k"][keep];c=p["coverage"][keep]
 act=np.asarray(K.sum(0)).ravel()>0
 for j in np.linspace(0,len(dd)-1,min(40,len(dd)),dtype=int):
  ix=K.getrow(j).indices;vv=v[ix];ck("direct_Q",((vv[:,None,:]-vv[None,:,:])**2).mean()-p["Q"][keep][j])
 s={"cells":len(dd),"native":int(dd.native.sum()),"blocks":len(set(ids)),"full_richness":float(w@n[keep]),"known_richness":float(w@k),"coverage":float(w@c),"known_species":int(act.sum()),"families":len(set(family[p["known"]][act])),"CWM":(w@p["CWM"][keep]).tolist(),"typical_mean_counts":(w@p["typical"][keep]).tolist(),"any_mean_counts":(w@p["any"][keep]).tolist(),"Q":float(w@p["Q"][keep]),"Q_bounds":[float(w@p["Qlower"][keep]),float(w@p["Qupper"][keep])],"CWM_bounds":[(w@(c[:,None]*p["CWM"][keep])).tolist(),(w@(c[:,None]*p["CWM"][keep]+(1-c[:,None]))).tolist()]}
 return s
def ridge_matrix(X,w,pen=.05):
 mu=w@X;sd=np.sqrt(w@((X-mu)**2));use=sd>1e-12
 Z=np.c_[np.ones(len(X)),(X[:,use]-mu[use])/sd[use]]
 reg=np.r_[0.,np.full(int(use.sum()),pen)];L=np.linalg.solve(Z.T@(w[:,None]*Z)+np.diag(reg),Z.T*w)
 return Z,L,mu,sd,use,reg
def slopefit(X,Y,w,sc):
 Z,L,mu,sd,use,reg=ridge_matrix(X,w)
 B=L@Y/sc
 ref=np.linalg.lstsq(np.vstack([Z*np.sqrt(w)[:,None],np.diag(np.sqrt(reg))]),np.vstack([Y/sc*np.sqrt(w)[:,None],np.zeros((len(reg),Y.shape[1]))]),rcond=None)[0];ck("ridge_direct",B-ref)
 result=np.zeros((X.shape[1],Y.shape[1]));result[use]=B[1:];assert use[-3:].all()
 return result,L[-3:]
def cv(X,Y,dd,grain):
 w,ids=weights(dd,grain);rows=[]
 for bid in sorted(set(ids)):
  tr=ids!=bid;te=~tr;wt,_=weights(dd.loc[tr],grain);assert not set(ids[tr])&set(ids[te]);audit["checks"]+=1
  ym=wt@Y[tr];ys=np.sqrt(wt@((Y[tr]-ym)**2))
  if (ys<=1e-12).any():return {"gate":"constant_train_outcome"}
  yy=(Y[tr]-ym)/ys;target=(Y[te]-ym)/ys;loss=[]
  for cols in [np.arange(X.shape[1]-3),np.arange(X.shape[1])]:
   a=X[tr][:,cols];b=X[te][:,cols];Z,L,mu,sd,use,reg=ridge_matrix(a,wt);coef=L@yy
   ref=np.linalg.lstsq(np.vstack([Z*np.sqrt(wt)[:,None],np.diag(np.sqrt(reg))]),np.vstack([yy*np.sqrt(wt)[:,None],np.zeros((len(reg),yy.shape[1]))]),rcond=None)[0];ck("CV_ridge",coef-ref)
   pr=np.c_[np.ones(int(te.sum())),(b[:,use]-mu[use])/sd[use]]@coef;loss.append(((target-pr)**2).mean(0))
  rows.append({"block":int(bid),"n":int(te.sum()),"baseline":loss[0].tolist(),"full":loss[1].tolist(),"gain":(loss[0]-loss[1]).tolist()})
 a=np.array([r["gain"] for r in rows])
 return {"gate":"eligible","blocks":len(rows),"gain":a.mean(0).tolist(),"positive_blocks":(a>0).sum(0).tolist(),"baseline":np.mean([r["baseline"] for r in rows],0).tolist(),"full":np.mean([r["full"] for r in rows],0).tolist(),"folds":rows}
def test(p,keep,grain,perms=False):
 dd=D.loc[keep].reset_index(drop=True);w,ids=weights(dd,grain)
 if len(dd)<100 or len(set(ids))<10:return {"gate":"support_stop"}
 a,fb,res,act,f=decomp(p,keep,family);_,gb,gres,_,_=decomp(p,keep,genus)
 Q=p["Q"][keep];Y=np.c_[a,fb,res,gb,gres,Q]
 sc=np.sqrt(w@((Y-w@Y)**2));sc[1:5]=sc[0]
 if min(sc)<=1e-12:return {"gate":"constant_outcome"}
 X=np.c_[np.log(n[keep]),np.log(p["k"][keep]),np.log(native[keep]),D.x[keep],D.y[keep],abs(D.y[keep]),F[keep,2:8],F[keep][:,[0,8,9]],D.loc[keep,["within","between","upper20"]].to_numpy()]
 sl,L=slopefit(X,Y,w,sc);ck("slope_additivity_family",sl[:,0]-sl[:,1]-sl[:,2]);ck("slope_additivity_genus",sl[:,0]-sl[:,3]-sl[:,4])
 c=p["coverage"][keep];lo=c*a-(1-c);hi=c*a+(1-c)
 ans={"gate":"eligible","outcomes":["openness","family_reference","family_residual","genus_reference","genus_residual","habitat_Q"],"structure":["within_entropy","between_JS","upper20"],"slopes":sl[-3:].T.tolist(),"openness_mean":float(w@a),"family_reference_mean":float(w@fb),"family_residual_mean":float(w@res),"unknown_bounds":[float(w@lo),float(w@hi)],"strict_positive_mass":float(w@(lo>0)),"strict_negative_mass":float(w@(hi<0)),"cv":cv(X,Y[:,[0,2,5]],dd,grain),"null":{}}
 if perms:
  K=p["K"][keep];W=p["W"];k=p["k"][keep];fam=family[p["known"]];g0=genus[p["known"]]
  def get(W0):
   v=W0[:,2]-W0[:,0];a0=K@v/k;f0=np.zeros_like(v)
   for g in set(fam[act]):
    j=(fam==g)&act;f0[j]=v[j].mean()
   r0=K@(v-f0)/k;cm=K@W0/k[:,None];q=2*((K@(W0*W0))/k[:,None]-cm*cm).mean(1)
   yy=np.c_[r0,q];s0=np.sqrt(w@((a0-w@a0)**2));s1=np.sqrt(w@((q-w@q)**2))
   if min(s0,s1)<=1e-12:return None
   return (L@yy/np.array([s0,s1])).T
  obs=get(W);ck("null_replay",obs-sl[-3:,[2,5]].T)
  for tag,classes in [("family",fam),("genus",g0)]:
   groups=[np.flatnonzero((classes==g)&act) for g in sorted(set(classes[act]))]
   groups=[j for j in groups if len({tuple(v) for v in W[j]})>1]
   choices=math.prod(math.factorial(len(j))//math.prod(math.factorial(n) for n in C.Counter(tuple(v) for v in W[j]).values()) for j in groups)
   nr={"groups":len(groups),"movable_species":sum(map(len,groups)),"assignments":str(choices),"observed":obs.tolist()}
   if choices>=20:
    rng=np.random.default_rng(20261205);vals=[];seen=set()
    for rep in range(999):
     zz=W.copy()
     for j in groups:
      zz[j]=W[rng.permutation(j)];assert C.Counter(map(tuple,zz[j]))==C.Counter(map(tuple,W[j]))
     seen.add(zz.tobytes());v=get(zz)
     if v is not None:vals.append(v)
    vv=np.asarray(vals);mu=vv.mean(0);sd=vv.std(0);good=sd>1e-12
    if len(vals)==999 and good.any():
     st=np.abs((obs[good]-mu[good])/sd[good]);mx=np.max(abs((vv[:,good]-mu[good])/sd[good]),axis=1);pv=np.full(obs.shape,np.nan);pv[good]=(1+(mx[:,None]>=st).sum(0))/1000
     nr.update(gate="eligible",draws=len(vals),distinct=len(seen),mean=mu.tolist(),q025=np.quantile(vv,.025,axis=0).tolist(),q975=np.quantile(vv,.975,axis=0).tolist(),p_maxT=[[float(x) if np.isfinite(x) else None for x in r] for r in pv])
    else:nr["gate"]="degenerate"
   else:nr["gate"]="insufficient_assignments"
   ans["null"][tag]=nr
 return ans
source={**rsrc,"Afro_species":320,"normalized_exact_all":int(matched.sum()),"primary_exact":int(validname["primary"].sum()),"strict_exact":int(validname["strict"].sum()),"quarantine":sorted(bad),"strict_quarantine":sorted(strictbad),"source_domains":census,"African_native":len(idx),"African_parents":len(u),"all_mapped_Africa_species":int((np.asarray(M.sum(0)).ravel()>0).sum()),"source_sha256":sha(raw)}
report={"source":source,"domains":{},"settings":{}}
print("B54_SOURCE",json.dumps(source),flush=True)
pd.DataFrame([{"species":s,"code":ref.index[ai[i]] if matched[i] else "","primary_match":bool(validname["primary"][i]),"strict_match":bool(validname["strict"][i]),"family":family[i],"genus":genus[i]} for i,s in enumerate(names)]).to_csv(out/"source_mapping.csv",index=False)
(out/"source_conflicts.json").write_text(json.dumps(conflicts,indent=2))
base=(native>=10)&(n>=5);rows=[]
for dom in domains:
 p=prep(dom,"primary");keep=base&(p["k"]>=3)
 knownactive=np.asarray(p["K"][base].sum(0)).ravel()>0
 report["domains"][dom]={"mapped_known_taxa":int(knownactive.sum()),"all_parent_coverage":float(weights(D.loc[base])[0]@p["coverage"][base]),"known_ge3":stat(D,p,keep,5) if keep.any() else {}}
 for j in np.flatnonzero(base):
  rows.append({"domain":dom,"row":int(D.row[j]),"col":int(D.col[j]),"native":int(native[j]),"full_n":int(n[j]),"known_n":int(p["k"][j]),"coverage":float(p["coverage"][j]),"Q":float(p["Q"][j]) if p["k"][j]>0 else None,"Qlower":float(p["Qlower"][j]),"Qupper":float(p["Qupper"][j]),"within_entropy":float(h[j]),"between_JS":float(js[j]),"upper20":float(upper[j]),**{col:float(p["CWM"][j,i]) if p["k"][j]>0 else None for i,col in enumerate(domains[dom][1])}})
for tag,arm,cvmin,kn,nn,grain in [("primary","primary",.25,3,10,5),("no_coverage","primary",0,3,10,5),("coverage50","primary",.5,3,10,5),("known5","primary",.25,5,10,5),("native20","primary",.25,3,20,5),("strict12","strict",.25,3,10,5),("block10","primary",.25,3,10,10)]:
 p=prep("habitat",arm);keep=(n>=5)&(native>=nn)&(p["k"]>=kn)&(p["coverage"]>=cvmin);s={"cells":int(keep.sum()),"native":int(native[keep].sum())}
 if keep.any():s["summary"]=stat(D,p,keep,grain);s["models"]=test(p,keep,grain,tag=="primary")
 report["settings"][tag]=s
 m=s.get("models",{});print("B54_SETTING",tag,json.dumps({"summary":s.get("summary"),"slopes":m.get("slopes"),"cv":{k:v for k,v in m.get("cv",{}).items() if k!="folds"},"null":m.get("null"),"gate":m.get("gate"),"cells":s["cells"]},allow_nan=False),flush=True)
pd.DataFrame(rows).to_csv(out/"parent_strategy_atlas.csv.gz",index=False,compression={"method":"gzip","mtime":0})
report["audit"]=audit;report["rows"]=len(rows);report["limits"]="Full mapped potential species pool on sampled African GEDI support, ordinal reported scores and incomplete labels; no actual height occupancy, not calibrated 3D SDM. Restricted label permutations and block held-out reconstruction only."
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
compact={**report,"settings":{k:{**v,**({"models":{**v["models"],"cv":{a:b for a,b in v["models"].get("cv",{}).items() if a!="folds"}}} if "models" in v else {})} for k,v in report["settings"].items()}}
print("B54_RESULT",json.dumps(compact,allow_nan=False),flush=True)
