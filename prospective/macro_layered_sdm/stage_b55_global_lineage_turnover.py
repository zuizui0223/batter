import sys,pathlib,hashlib,zipfile,io,json,math,collections as C
import numpy as np
import pandas as pd
from scipy import sparse
from pyproj import Transformer
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(v):return "_".join(str(v).strip().casefold().replace("_"," ").split())
def member(file,zpin,name,pin=None):
 b=(root/file).read_bytes();assert sha(b)==zpin,file
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  assert z.testzip() is None
  n=[x for x in z.namelist() if x.endswith(name)];assert len(n)==1,n
  b=z.read(n[0]);assert pin is None or sha(b)==pin,name
  return b
def npz(b):
 with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}
raw=member("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f","all_bat_range_cache.npz")
R=npz(raw);names=R["names"];fam=R["family"];gen=R["genus"];rs=tuple(R["shape"]);tr=R["transform"]
assert len(names)==len(set(names))==1141 and rs==(142,360) and int(R["epsg"])==6933
M0=np.unpackbits(R["packed"],axis=1,count=51120).astype(bool)
assert M0.shape==(1141,51120) and M0.any(1).all()
b=(root/"taxonomy.csv").read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="f2538374945f602f7c148d1a534be491895cd6e1"
t=pd.read_csv(io.BytesIO(b));assert len(t)==5831 and t["Binomial.1.2"].is_unique
t["key"]=t["Binomial.1.2"].map(norm);assert t.key.is_unique
tt=t.set_index("key").loc[names];assert (tt["Order.1.2"]=="Chiroptera").all()
assert np.array_equal(tt["Number.Cells.Current.Range"].to_numpy(),M0.sum(1)) and np.array_equal(tt["Family.1.2"].to_numpy(),fam) and np.array_equal(tt["Genus.1.2"].to_numpy(),gen)
assert all(len(set(fam[gen==g]))==1 for g in set(gen))
KEY=["iucn2020_binomial","phylacine_binomial","order"];fields=["foraging_stratum","dphy_plant","dphy_vertebrate","dphy_invertebrate"]
pins={"combine_reported.csv":(1612538,"14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92","d894586c3858620723b1182d8b491d3e"),"combine_sources.csv":(3552819,"f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200","f883e787cfed1a27342db4711eedaabd")}
tables=[]
for p,(size,h,md) in pins.items():
 b=(root/p).read_bytes();assert len(b)==size and sha(b)==h and hashlib.md5(b).hexdigest()==md
 t=pd.read_csv(io.BytesIO(b),dtype=str,keep_default_na=False);assert len(t)==6263 and not t.duplicated(KEY).any();tables.append(t.set_index(KEY).sort_index())
assert tables[0].index.equals(tables[1].index)
a,b=[x.reset_index() for x in tables]
def present(x):return ~x.str.strip().str.casefold().isin({"","na","n/a","nan","none","null","unknown","not recognised","not recognized","not available","-"})
key=a.phylacine_binomial.map(norm);valid=a.order.str.strip().str.casefold().eq("chiroptera")&present(a.phylacine_binomial)&key.isin(names)
freq=key[valid].value_counts();amb=set(freq[freq!=1].index);uni=valid&~key.isin(amb)
assert int(valid.sum())==1256 and len(amb)==72 and int(uni.sum())==1069
good=uni.copy();nosplit=uni.copy()
for k in fields:
 flag=b[k].str.strip();good&=present(a[k])&present(flag)&~flag.str.contains("imput",case=False,regex=False);nosplit&=~flag.str.contains("split from",case=False,regex=False)
diet=a[fields[1:]].apply(pd.to_numeric,errors="coerce");S=["A","Ar","G","S"]
good&=a.foraging_stratum.isin(S)&np.isfinite(diet).all(1)&diet.ge(0).all(1)&diet.le(100).all(1)&np.isclose(diet.sum(1),100)
iucn=a.iucn2020_binomial.map(norm);pos={n:i for i,n in enumerate(names)}
Z0=np.full((len(names),12),np.nan);nos=np.zeros(len(names),bool);exact=nos.copy();rows=[]
for i in np.flatnonzero(good.to_numpy()):
 j=pos[key.iloc[i]];ss=S.index(a.foraging_stratum.iloc[i]);d=diet.iloc[i].to_numpy(float)/100;d=d/d.sum();z=np.zeros((4,3));z[ss]=d
 Z0[j]=z.ravel();nos[j]=bool(nosplit.iloc[i]);exact[j]=iucn.iloc[i]==key.iloc[i]
 rows.append({"species":names[j],"iucn":iucn.iloc[i],"stratum":S[ss],"diet":d.tolist(),"family":fam[j],"genus":gen[j],"no_split":bool(nos[j]),"exact_iucn":bool(exact[j]),"flags":{k:b[k].iloc[i] for k in fields}})
known=np.isfinite(Z0).all(1);assert int(known.sum())==int(good.sum()) and known.sum()>=1034 and np.allclose(Z0[known].sum(1),1)
(out/"strategy_source_mapping.json").write_text(json.dumps(rows,indent=2,allow_nan=False))
# all native coarse range cells; region labels are frozen V4 windows, not continents.
u=np.flatnonzero(M0.any(0));rr=u//rs[1];cc=u%rs[1];xx=tr[2]+(cc+.5)*tr[0];yy=tr[5]+(rr+.5)*tr[4]
lon,lat=Transformer.from_crs(6933,4326,always_xy=True).transform(xx,yy);assert np.isfinite(lon).all() and np.isfinite(lat).all()
REGIONS={"Europe":(-12,40,35,72),"North_America":(-170,-50,15,70),"East_Asia":(73,146,15,60),"South_America":(-90,-30,-60,15),"Africa":(-20,52,-35,35),"Australasia":(110,180,-50,-10)}
rg=np.full(len(u),"other",dtype="U24")
for g,(x0,x1,y0,y1) in REGIONS.items():
 j=(lon>=x0)&(lon<x1)&(lat>=y0)&(lat<y1);assert (rg[j]=="other").all();rg[j]=g
M=sparse.csr_matrix(M0[:,u].T.astype(float));n=np.asarray(M.sum(1)).ravel()
E=npz(member("gedi.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"))
assert int(E["epsg"])==6933 and E["complete"].all() and E["valid"].all() and len(E["row"])==167361
te=E["transform"];xr=te[2]+(E["col"]+.5)*te[0];yr=te[5]+(E["row"]+.5)*te[4];er=np.floor((yr-tr[5])/tr[4]).astype(int);ec=np.floor((xr-tr[2])/tr[0]).astype(int)
ins=(er>=0)&(er<rs[0])&(ec>=0)&(ec<rs[1]);ngedi=np.bincount(er[ins]*rs[1]+ec[ins],minlength=51120)[u]
D=pd.DataFrame({"row":rr,"col":cc,"lon":lon,"lat":lat,"region":rg,"richness":n,"native_profiles":ngedi})
audit={"checks":0,"maxerr":{}}
def ck(k,x,tol=1e-9):
 e=float(np.max(np.abs(x))) if np.size(x) else 0.;audit["checks"]+=1;audit["maxerr"][k]=max(audit["maxerr"].get(k,0.),e);assert e<tol,(k,e)
def weights(d,mode="block"):
 if mode=="global_cells":return np.full(len(d),1/len(d))
 w=np.zeros(len(d));regs=sorted(set(d.region))
 for g in regs:
  j=np.flatnonzero(d.region.to_numpy()==g)
  if mode=="region_cells":w[j]=1/(len(regs)*len(j))
  else:
   keys=d.row.to_numpy()[j]//8*1000+d.col.to_numpy()[j]//8
   _,inv,k=np.unique(keys,return_inverse=True,return_counts=True);w[j]=1/(len(regs)*len(k)*k[inv])
 ck("weight",w.sum()-1);return w
def prep(mask):
 ix=np.flatnonzero(mask);K=M[:,ix];k=np.asarray(K.sum(1)).ravel();P=K.multiply(1/np.maximum(k,1)[:,None]).tocsr();z=Z0[ix];f=fam[ix];g=gen[ix]
 def ref(group):
  mu=np.zeros_like(z)
  for a in set(group):mu[group==a]=z[group==a].mean(0)
  return mu
 F=ref(f);G=ref(g);ck("profile_sum",z.sum(1)-1)
 return {"ix":ix,"k":k,"coverage":k/n,"P":P,"z":z,"F":F,"G":G,"f":f,"g":g}
def support(p,cv,global_all=False,gedi=False):
 ok=(p["k"]>=5)&(p["coverage"]>=cv)
 if gedi:ok&=ngedi>=10
 sel=np.zeros(len(D),bool);info={}
 for g in sorted(set(rg)):
  a=rg==g;j=ok&a
  blocks=len(set(zip(rr[j]//8,cc[j]//8)));admit=(global_all or (g!="other" and j.sum()>=100 and blocks>=10))
  if admit:sel|=j
  info[g]={"all_positive_cells":int(a.sum()),"eligible":int(j.sum()),"blocks":blocks,"admitted":bool(admit)}
 return sel,info
def grouped(d,X,w,grain):
 if grain==1:return X,w
 labs=sorted(set(d.region));r=np.array([labs.index(g) for g in d.region])
 if grain==0:key=r
 else:key=r*1000000+d.row.to_numpy()//grain*1000+d.col.to_numpy()//grain
 _,inv=np.unique(key,return_inverse=True);mass=np.bincount(inv,weights=w)
 A=X.reshape(len(X),-1);U=np.column_stack([np.bincount(inv,weights=w*A[:,j])/mass for j in range(A.shape[1])])
 return U.reshape((len(mass),)+X.shape[1:]),mass
def covar(X,w):
 Z=X-np.einsum("i,ijk->jk",w,X)
 return np.einsum("i,ijd,ikd->jk",w,Z,Z)
def pack(V):
 tot=float(V.sum());alloc=V.sum(1)
 return {"total":tot,"self":V.diagonal().tolist(),"cross_2":[float(2*V[0,1]),float(2*V[0,2]),float(2*V[1,2])],"allocation":alloc.tolist(),"share":(alloc/tot).tolist() if tot>1e-12 else None}
def hierarchy(d,A,w):
 mats=[];prev=np.zeros((3,3));ans={}
 for grain in [0,16,8,4,2,1]:
  X,m=grouped(d,A,w,grain);V=covar(X,m);delta=V-prev;assert min(delta.diagonal())>=-1e-10 and delta.sum()>=-1e-10
  ans["region" if grain==0 else str(grain)]={"groups":len(m),"cumulative":pack(V),"increment":pack(delta)};mats.append(delta);prev=V
 ck("hierarchy_identity",sum(mats)-covar(A,w))
 return ans
def marg(A,axis):
 if axis=="joint":return A
 return A.reshape(len(A),3,4,3).sum(3 if axis=="stratum" else 2)
def summary(p,keep,mode):
 d=D.loc[keep].reset_index(drop=True);P=p["P"][keep];w=weights(d,mode);Z=p["z"];F=p["F"];G=p["G"]
 Y=P@Z;A=np.stack([P@F,P@(G-F),P@(Z-G)],1);ck("composition_decomp",A.sum(1)-Y)
 for i in np.linspace(0,len(d)-1,min(50,len(d)),dtype=int):
  j=P.getrow(i).indices;ck("direct_profile",Y[i]-Z[j].mean(0))
 H={a:hierarchy(d,marg(A,a),w) for a in ["joint","stratum","diet"]}
 def single(A,w):
  V=covar(A,w);Y=A.sum(1);tot=V.sum();mse=np.array([w@((Y-A[:,0])**2).sum(1),w@((Y-A[:,:2].sum(1))**2).sum(1)])
  return {**pack(V),"direct_skill":(1-mse/tot).tolist() if tot>1e-12 else None,"direct_MSE":mse.tolist()}
 ans={"cells":len(d),"regions":sorted(set(d.region)),"coverage":float(w@p["coverage"][keep]),"native_profiles":int(d.native_profiles.sum()),"active_taxa":int((np.asarray(P.sum(0)).ravel()>0).sum()),"hierarchy":H,"total":single(A,w),"regional":{}}
 for g in sorted(set(d.region)):
  j=d.region.to_numpy()==g;wg=w[j]/w[j].sum();ans["regional"][g]={"cells":int(j.sum()),"coverage":float(wg@p["coverage"][keep][j]),**single(A[j],wg)}
 return ans,d,P,A,w
def nulltest(p,d,P,A,w):
 # Centered Gram matrices of species incidence probabilities, exact at regional and within-region scales.
 mw=np.asarray(P.T@w).ravel();Q=(P.T@P.multiply(w[:,None])).toarray()-np.outer(mw,mw)
 groups=sorted(set(d.region));B=np.zeros_like(Q)
 for r in groups:
  j=d.region.to_numpy()==r;mass=w[j].sum();v=np.asarray(P[j].T@(w[j]/mass)).ravel()-mw;B+=mass*np.outer(v,v)
 W=Q-B;act=np.asarray(P.sum(0)).ravel()>0;result={}
 def stat(z,ref):
  v=z-ref;return np.array([np.sum(v*(B@v)),np.sum(v*(W@v))])
 for label,group,ref in [("family",p["f"],p["F"]),("genus",p["g"],p["G"])]:
  z=p["z"];obs=stat(z,ref);v=P@(z-ref);va=v-w@v
  direct=float(w@((va)**2).sum(1));ck("gram_direct_total",obs.sum()-direct)
  b0=sum(w[d.region.to_numpy()==g].sum()*np.sum((np.average(v[d.region.to_numpy()==g],axis=0,weights=w[d.region.to_numpy()==g])-w@v)**2) for g in groups);ck("gram_direct_between",obs[0]-b0)
  perm=[np.flatnonzero((group==g)&act) for g in sorted(set(group[act]))];perm=[j for j in perm if len({tuple(x) for x in z[j]})>1]
  choices=math.prod(math.factorial(len(j))//math.prod(math.factorial(k) for k in C.Counter(map(tuple,z[j])).values()) for j in perm)
  ans={"groups":len(perm),"movable_taxa":sum(map(len,perm)),"assignments":str(choices),"observed":obs.tolist()}
  if choices>=20:
   rng=np.random.default_rng(20261205);vals=[];seen=set()
   for rep in range(999):
    zz=z.copy()
    for j in perm:zz[j]=z[rng.permutation(j)];assert C.Counter(map(tuple,z[j]))==C.Counter(map(tuple,zz[j]))
    seen.add(hashlib.sha256(zz.tobytes()).digest());vals.append(stat(zz,ref))
   vv=np.array(vals);mu=vv.mean(0);sd=vv.std(0);good=sd>1e-12;pv=np.full(2,np.nan)
   if good.any():
    mx=np.max(np.abs((vv[:,good]-mu[good])/sd[good]),1);pv[good]=(1+(mx[:,None]>=abs((obs[good]-mu[good])/sd[good])).sum(0))/1000
   ans.update(gate="eligible" if good.any() else "degenerate",distinct=len(seen),mean=mu.tolist(),q025=np.quantile(vv,.025,axis=0).tolist(),q975=np.quantile(vv,.975,axis=0).tolist(),p_maxT=[float(x) if np.isfinite(x) else None for x in pv])
   pd.DataFrame(vv,columns=["between_region","within_region"]).to_csv(out/("null_"+label+".csv"),index=False)
  else:ans["gate"]="insufficient_assignments"
  result[label]=ans
 return result
def transfer(p,keep,d,P,w,exclusive):
 z=p["z"];f=p["f"];g=p["g"];regions=sorted(set(d.region));result={}
 for r in regions:
  te=d.region.to_numpy()==r;target=np.asarray(p["P"][rg==r].sum(0)).ravel()>0;donor=np.asarray(p["P"][np.isin(rg,[x for x in regions if x!=r])].sum(0)).ravel()>0
  if exclusive:donor&=~target;assert not (donor&target).any()
  if donor.sum()<5:result[r]={"gate":"donor_stop","donors":int(donor.sum())};continue
  X=P[te];wt=w[te]/w[te].sum();obs=X@z;N=z[donor].mean(0)
  F=np.tile(N,(len(z),1));G=F.copy();knownf=np.zeros(len(z),bool);knowng=knownf.copy()
  for k in set(f[donor]):
   j=f==k;F[j]=z[j&donor].mean(0);knownf[j]=True
  G=F.copy()
  for k in set(g[donor]):
   j=g==k;G[j]=z[j&donor].mean(0);knowng[j]=True
  pred=[np.tile(N,(len(obs),1)),X@F,X@G];fm=X@knownf.astype(float);gm=X@knowng.astype(float)
  ck("pred_sum",np.array([v.sum(1) for v in pred])-1)
  def score(mask):
   ww=wt[mask]/wt[mask].sum();y=obs[mask];var=float(ww@((y-ww@y)**2).sum(1));loss=[float(ww@((p0[mask]-y)**2).sum(1)) for p0 in pred]
   for i in np.linspace(0,len(y)-1,min(10,len(y)),dtype=int):ck("direct_loss",np.array([sum((a-b)**2 for a,b in zip(p0[mask][i],y[i])) for p0 in pred])-np.array([((p0[mask][i]-y[i])**2).sum() for p0 in pred]))
   return {"cells":int(mask.sum()),"variance":var,"MSE":dict(zip(["N","F","FG"],loss)),"normalized_MSE":dict(zip(["N","F","FG"],(np.array(loss)/var).tolist())) if var>1e-12 else None,"family_mass":float(ww@fm[mask]),"genus_mass":float(ww@gm[mask]),"gain_F_over_N":loss[0]-loss[1],"gain_FG_over_F":loss[1]-loss[2]}
  support=fm>=.8
  result[r]={"gate":"eligible","donors":int(donor.sum()),"target_taxa_all":int(target.sum()),"donor_overlap":int((donor&target).sum()),"all":score(np.ones(len(obs),bool)),"family80":score(support) if support.sum()>=100 else {"gate":"support_stop","cells":int(support.sum())}}
 good=[v["all"] for v in result.values() if v["gate"]=="eligible" and v["all"]["normalized_MSE"] is not None]
 return {"regions":result,"mean_normalized_MSE":{k:float(np.mean([v["normalized_MSE"][k] for v in good])) for k in ["N","F","FG"]} if good else {}}
src={"range_cache_sha256":sha(raw),"range_taxa":len(names),"positive_range_cells":len(u),"range_incidences":int(M0.sum()),"exact_unique_source_match":int(uni.sum()),"ambiguous_names":len(amb),"reported_strategy_taxa":int(known.sum()),"no_split":int(nos.sum()),"exact_iucn":int(exact.sum()),"strata_counts":dict(C.Counter(x["stratum"] for x in rows)),"source_pins":pins}
report={"source":src,"settings":{},"null":{},"transfer":{}}
print("B55_SOURCE",json.dumps(src),flush=True)
for tag,mask,cut,mode,gl,gd in [("primary",known,.8,"block",False,False),("coverage90",known,.9,"block",False,False),("coverage50",known,.5,"block",False,False),("exact_iucn",known&exact,.8,"block",False,False),("no_split",known&nos,.8,"block",False,False),("region_cells",known,.8,"region_cells",False,False),("global_cells",known,.8,"global_cells",True,False),("GEDI",known,.8,"block",False,True)]:
 p=prep(mask);keep,info=support(p,cut,gl,gd);ans={"support":info,"cells":int(keep.sum()),"known_taxa":int(mask.sum())}
 if keep.sum()>=100 and len(set(rg[keep]))>=2:
  q,d,P,A,w=summary(p,keep,mode);ans.update(q);ans["gate"]="eligible"
  if tag=="primary":
   report["null"]=nulltest(p,d,P,A,w)
   report["transfer"]={"exclusive":transfer(p,keep,d,P,w,True),"overlap_allowed":transfer(p,keep,d,P,w,False)}
   Y=A.sum(1);atlas=d.copy();atlas["known_richness"]=p["k"][keep];atlas["coverage"]=p["coverage"][keep]
   for i,s in enumerate(S):
    for j,t in enumerate(["plant","vertebrate","invertebrate"]):
     col=s+"_"+t;atlas[col]=Y[:,i*3+j];atlas["family_"+col]=A[:,0,i*3+j];atlas["within_family_genus_"+col]=A[:,1,i*3+j];atlas["within_genus_species_"+col]=A[:,2,i*3+j]
   atlas.to_csv(out/"primary_strategy_atlas.csv.gz",index=False,compression={"method":"gzip","mtime":0})
 else:ans["gate"]="support_stop"
 report["settings"][tag]=ans
 print("B55_SETTING",tag,json.dumps({"cells":ans["cells"],"gate":ans["gate"],"total":ans.get("total"),"regional":ans.get("regional"),"scale":{k:v["increment"] for k,v in ans.get("hierarchy",{}).get("joint",{}).items()}}),flush=True)
report["audit"]=audit;report["limits"]="Potential range-map assemblages with source-backed coarse strategy composition; regional windows are not continental borders. Fixed-reference decomposition is descriptive, not variance explained causally. Strict donor transfer requires observed target taxonomic composition, not a species distribution prediction. No actual vertical use or altitude calibration."
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B55_HEAD",json.dumps({"source":src,"null":report["null"],"transfer":report["transfer"],"audit":audit},allow_nan=False),flush=True)
for tag,v in report["settings"].items():print("B55_RESULT",tag,json.dumps(v,allow_nan=False),flush=True)
