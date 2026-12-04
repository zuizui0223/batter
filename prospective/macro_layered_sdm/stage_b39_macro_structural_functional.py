import sys,pathlib,hashlib,zipfile,io,json,collections,math
import numpy as np
import pandas as pd
from scipy import sparse
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def member(file,zpin,name,pin):
 b=(root/file).read_bytes();assert sha(b)==zpin,file
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  assert z.testzip() is None
  n=[x for x in z.namelist() if x.endswith(name)];assert len(n)==1,n
  b=z.read(n[0]);assert sha(b)==pin,name
  return b
def npz(b):
 with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}
R=npz(member("range.zip","2840ee598d8436baa010829bf639498928d01675d2925daf72fbeb2a0a8be60e","source_ranges.npz","71c9b92f4058dd4fb89486d57bb7c5d4a109ceff267898ed3ff637dce6f2b0f8"))
E=npz(member("gedi.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77"))
T=pd.read_csv(io.BytesIO(member("trait.zip","fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b")))
def key(x):return str(x).strip().lower().replace(" ","_")
T["key"]=T["scientificName.iucn"].map(key)
assert len(T)==280 and T.key.is_unique
T=T.set_index("key")
names=np.array([key(x) for x in R["names"]])
assert len(names)==274 and len(set(names))==274
rs=tuple(R["shape"].tolist());assert rs==(142,360)
M0=np.unpackbits(R["packed"],axis=1,count=int(np.prod(rs))).astype(bool)
assert M0.shape==(274,51120) and M0.sum()==170745
take=np.array([n in T.index for n in names]);names=names[take];M0=M0[take]
raw=T.loc[names,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float)
assert np.isfinite(raw).all() and (raw>0).all()
Z=np.log(raw);Z=(Z-Z.mean(0))/Z.std(0)
genus=np.array([x.split("_")[0] for x in names])
family=None;tax_note="unavailable"
tp=root/"taxonomy.csv"
if tp.exists():
 b=tp.read_bytes();blob=hashlib.sha1(("blob "+str(len(b))+"\0").encode()+b).hexdigest()
 if blob=="f2538374945f602f7c148d1a534be491895cd6e1":
  tx=pd.read_csv(io.BytesIO(b));cols=[x for x in tx.columns if x.lower()=="family.1.2"]
  tax_note="pinned metadata family field or match unavailable: "+str(list(tx.columns))
  if len(tx)==5831 and len(cols)==1:
   tx["key"]=tx["Binomial.1.2"].map(key)
   if tx.key.is_unique and set(names)<=set(tx.key):
    f=tx.set_index("key").loc[names,cols[0]]
    if f.notna().all() and f.astype(str).str.strip().ne("").all():
     family=f.astype(str).to_numpy();tax_note="exact verified Family.1.2"
 else:tax_note="metadata git blob mismatch "+blob
assert int(R["epsg"])==int(E["epsg"])==6933
assert tuple(E["shape"])==(965,2881)
r,c,region=E["row"],E["col"],E["region"];regions=[str(x) for x in E["regions"]]
n=len(r);assert n==167361 and len(np.unique(np.c_[r,c],axis=0))==n
assert np.array_equal(E["height_edges_m"],np.arange(0,81,5))
A=np.asarray(E["mean_PAVD"],float);assert A.shape==(n,16) and np.isfinite(A).all() and (A>=0).all() and (A.sum(1)>0).all()
assert np.asarray(E["complete"]).all() and np.asarray(E["valid"]).all()
P=A/A.sum(1)[:,None];integral=5*A.sum(1);height=P@np.arange(2.5,80,5)
assert np.max(np.abs(integral-E["integrated_density_index"]))<1e-8 and np.max(np.abs(height-E["foliage_center_m"]))<1e-8
def ent(p):
 l=np.zeros_like(p);np.log(p,out=l,where=p>0);return -(p*l).sum(-1)
assert np.max(np.abs(P.sum(1)-1))<1e-12
# Exact interval overlap for a translation on equal-width bins.
PC=np.zeros((n,32));ix=np.arange(n)
for k in range(16):
 u=(5*k-height+80)/5;j=np.floor(u).astype(int);f=u-j
 assert j.min()>=0 and j.max()+1<32
 PC[ix,j]+=P[:,k]*(1-f);PC[ix,j+1]+=P[:,k]*f
mass_error=float(np.max(np.abs(PC.sum(1)-1)));assert mass_error<1e-12
# Centroid after rebinning is exactly preserved by the equal-width linear split.
center_error=float(np.max(np.abs(PC@np.arange(-77.5,80,5))));assert center_error<1e-10
tr,te=np.asarray(R["transform"],float),np.asarray(E["transform"],float)
assert tr[1]==tr[3]==te[1]==te[3]==0 and tr[0]>0 and tr[4]<0 and te[0]>0 and te[4]<0
x=te[2]+(c+.5)*te[0];y=te[5]+(r+.5)*te[4]
cc=np.floor((x-tr[2])/tr[0]).astype(int);rr=np.floor((y-tr[5])/tr[4]).astype(int)
inside=(cc>=0)&(cc<rs[1])&(rr>=0)&(rr<rs[0])
cx=tr[2]+(cc+.5)*tr[0];cy=tr[5]+(rr+.5)*tr[4]
contained=inside&(np.abs(x-cx)+te[0]/2<=tr[0]/2+1e-8)&(np.abs(y-cy)+abs(te[4])/2<=abs(tr[4])/2+1e-8)
assert np.all((region>=0)&(region<len(regions)))
source={"native_cells":n,"range_taxa":274,"strict_traits":280,"exact_join_taxa":len(names),"range_positive_incidences_join":int(M0.sum()),"native_inside":int(inside.sum()),"native_contained":int(contained.sum()),"taxonomy":tax_note,"families":int(len(set(family))) if family is not None else None,"genera":len(set(genus))}
print("B39_SOURCE",json.dumps(source),flush=True)
audit={"centered_mass_error":mass_error,"centered_centroid_error":center_error,"max_js_identity":0.,"max_pair_error":0.,"max_wls_error":0.,"pair_checks":0,"null_checks":0}
def aggregate(mask,p,min_native):
 idx=np.flatnonzero(mask);codes=region[idx].astype(np.int64)*np.prod(rs)+rr[idx]*rs[1]+cc[idx]
 u,g,k=np.unique(codes,return_inverse=True,return_counts=True);j=u%np.prod(rs);reg=u//np.prod(rs);row=j//rs[1];col=j%rs[1]
 def avg(v):return np.bincount(g,weights=v[idx],minlength=len(u))/k
 pb=np.column_stack([avg(p[:,i]) for i in range(p.shape[1])])
 w=avg(ent(p));between=ent(pb)-w
 assert between.min()>-1e-12 and np.max(np.abs(pb.sum(1)-1))<1e-12
 # Direct group-average check on deterministic parents.
 for z in np.linspace(0,len(u)-1,min(60,len(u)),dtype=int):
  a=p[idx[g==z]];v=ent(a.mean(0))-ent(a).mean()
  err=max(abs(v-between[z]),abs(ent(a).mean()-w[z]));audit["max_js_identity"]=max(audit["max_js_identity"],float(err));assert err<1e-10
 mm=M0[:,j].T;rich=mm.sum(1)
 ok=(k>=min_native)&(rich>=5)
 good=[v for v in range(len(regions)) if np.sum(ok&(reg==v))>=100];ok&=np.isin(reg,good)
 df=pd.DataFrame({"region":[regions[int(v)] for v in reg[ok]],"row":row[ok],"col":col[ok],"native_n":k[ok],"richness":rich[ok],"within":w[ok],"between":np.maximum(between[ok],0),"height":avg(height)[ok],"integral":avg(integral)[ok],"abs_y":np.abs(tr[5]+(row[ok]+.5)*tr[4]),"x":tr[2]+(col[ok]+.5)*tr[0]})
 return df,sparse.csr_matrix(mm[ok].astype(float))
def fd(M,z):
 k=np.asarray(M.sum(1)).ravel();s=M@z;s2=M@(z*z)
 return 2*(s2-s*s/k[:,None])/(k[:,None]-1)
def block_weights(df,b):
 ids=np.array([str(r//b)+":"+str(c//b) for r,c in zip(df.row,df.col)])
 _,inv,n=np.unique(ids,return_inverse=True,return_counts=True)
 return 1/(len(n)*n[inv]),ids
controls=["log_richness","log_native_n","height","log_integral","abs_y","x"];features=controls+["within","between"]
def matrix(df):
 a=df.copy()
 for k in ["richness","native_n","integral"]:a["log_"+k]=np.log(a[k])
 return a[features].to_numpy(float)
def prep(df,b):
 X=matrix(df); groups={}
 for region_name in sorted(df.region.unique()):
  idx=np.flatnonzero(df.region.to_numpy()==region_name);w,ids=block_weights(df.iloc[idx],b)
  xx=X[idx];mu=w@xx;sd=np.sqrt(w@((xx-mu)**2));assert np.all(sd>0)
  d=np.c_[np.ones(len(idx)),(xx-mu)/sd];sw=np.sqrt(w);dw=d*sw[:,None]
  L=np.linalg.pinv(dw)[-2:,:]*sw[None,:]
  groups[region_name]=(idx,w,d,L,ids)
 return groups
def slopes(y,groups,verify=False):
 if y.ndim==1:y=y[:,None]
 ans=[]
 for reg,(idx,w,d,L,ids) in groups.items():
  yy=y[idx];mu=w@yy;sd=np.sqrt(w@((yy-mu)**2));assert np.all(sd>0)
  a=(L@yy)/sd[None,:]
  if verify:
   direct=np.linalg.lstsq(d*np.sqrt(w)[:,None],((yy[:,0]-mu[0])/sd[0])*np.sqrt(w),rcond=None)[0][-2:]
   er=float(np.max(np.abs(direct-a[:,0])));audit["max_wls_error"]=max(audit["max_wls_error"],er);assert er<1e-9
  ans.append(a)
 return np.array(ans)
def summary(df,M,b,zdim):
 a=fd(M,Z[:,:zdim]);f=a.sum(1)
 groups=prep(df,b);s=slopes(f,groups,True)[:,:,0]
 axes={k:slopes(a[:,i],groups)[:,:,0].mean(0).tolist() for i,k in enumerate(["AR","WL","mass"][:zdim])}
 for j in np.linspace(0,len(df)-1,min(80,len(df)),dtype=int):
  v=Z[M.getrow(j).indices,:zdim];ii,jj=np.triu_indices(len(v),1);v2=((v[ii]-v[jj])**2).sum(1).mean()
  err=abs(v2-f[j]);audit["max_pair_error"]=max(audit["max_pair_error"],float(err));assert err<1e-10;audit["pair_checks"]+=1
 regional={k:{"cells":len(v[0]),"blocks":len(set(v[4])),"slopes":s[i].tolist(),"mean_FD":float(v[1]@f[v[0]])} for i,(k,v) in enumerate(groups.items())}
 return {"cells":len(df),"native_cells":int(df.native_n.sum()),"mapped_taxa":int((np.asarray(M.sum(0)).ravel()>0).sum()),"incidences":int(M.sum()),"regional":regional,"equal_region_slopes":s.mean(0).tolist(),"omit_region":{k:np.delete(s,i,axis=0).mean(0).tolist() for i,k in enumerate(groups)},"axis_slopes":axes},f,groups
def held(df,y,groups):
 X=matrix(df);mods={"C":list(range(6)),"CW":list(range(7)),"CB":list(range(6))+[7],"CWB":list(range(8))}
 folds=[]
 for reg,(idx,w,d,L,ids) in groups.items():
  for b in sorted(set(ids)):
   test=ids==b;train=~test;it=idx[train];ie=idx[test]
   tw,_=block_weights(df.iloc[it],5);mu=tw@X[it];sd=np.sqrt(tw@((X[it]-mu)**2));ym=tw@y[it];ys=np.sqrt(tw@((y[it]-ym)**2))
   if np.any(sd<=1e-12) or ys<=1e-12:raise ValueError("constant held training column "+reg+" "+b)
   z=(X[it]-mu)/sd;q=(X[ie]-mu)/sd;yt=(y[it]-ym)/ys;ye=(y[ie]-ym)/ys
   f={"region":reg,"block":b,"n":len(ie)}
   for m,fs in mods.items():
    a=np.c_[np.ones(len(it)),z[:,fs]];bb=np.c_[np.ones(len(ie)),q[:,fs]]
    regu=np.r_[0,np.full(len(fs),.05)];coef=np.linalg.solve(a.T@(tw[:,None]*a)+np.diag(regu),a.T@(tw*yt))
    ref=np.linalg.lstsq(np.vstack([a*np.sqrt(tw)[:,None],np.diag(np.sqrt(regu))]),np.r_[yt*np.sqrt(tw),np.zeros(len(regu))],rcond=None)[0];assert np.max(np.abs(ref-coef))<1e-9
    f[m]=float(np.mean((ye-bb@coef)**2))
   folds.append(f)
 pairs=[("C","CW"),("C","CB"),("C","CWB"),("CW","CWB"),("CB","CWB")];ans={}
 for a,b in pairs:
  per={}
  for reg in groups:
   g=np.array([f[a]-f[b] for f in folds if f["region"]==reg]);per[reg]={"gain":float(g.mean()),"positive":int((g>0).sum()),"blocks":len(g)}
  ans[a+"_"+b]={"gain":float(np.mean([v["gain"] for v in per.values()])),"regional":per,"positive_blocks":sum(v["positive"] for v in per.values()),"blocks":len(folds)}
 return ans,folds
settings=[("primary",inside,P,10,5,2),("min5",inside,P,5,5,2),("min20",inside,P,20,5,2),("contained",contained,P,10,5,2),("block10",inside,P,10,10,2),("three_traits",inside,P,10,5,3),("centered",inside,PC,10,5,2)]
results={}
for name,mask,p,minn,block,d in settings:
 df,M=aggregate(mask,p,minn);s,y,g=summary(df,M,block,d);results[name]=s
 print("B39_SETTING",name,json.dumps(s),flush=True)
 if name=="primary":
  df["FD"]=y
  for i,k in enumerate(["AR","WL"]):df["FD_"+k]=fd(M,Z[:,:2])[:,i]
  df.to_csv(out/"parent_metrics.csv",index=False)
  primary=(df,M,y,g)
df,M,y,g=primary
cv,folds=held(df,y,g);pd.DataFrame(folds).to_csv(out/"held_block_scores.csv",index=False)
obs=slopes(y,g)[:,:,0].mean(0);rng=np.random.default_rng(20261204);null={};null_rows=[]
for label,classes in [("global",np.zeros(len(names),int)),("genus",genus),("family",family)]:
 if classes is None:null[label]={"gate":"unverified_family"};continue
 groups=[np.flatnonzero(classes==k) for k in sorted(set(classes))]
 exchange=sum(len(a) for a in groups if len(a)>1);perms=[]
 for i in range(1999):
  p=np.arange(len(names))
  for ix in groups:
   if len(ix)>1:p[ix]=rng.permutation(ix)
  perms.append(p)
 ar=np.array(perms);vals=[]
 k=np.asarray(M.sum(1)).ravel()
 for start in range(0,len(ar),32):
  idx=ar[start:start+32];z=Z[idx,:2].transpose(1,0,2).reshape(len(names),-1)
  s=M@z;s2=M@(z*z)
  f=2*(s2-s*s/k[:,None])/(k[:,None]-1);f=f.reshape(len(k),len(idx),2).sum(2)
  v=slopes(f,g).mean(0).T;vals.extend(v.tolist())
  if start==0:
   direct=slopes(fd(M,Z[idx[0],:2]).sum(1),g,True)[:,:,0].mean(0)
   assert np.max(np.abs(direct-v[0]))<1e-10;audit["null_checks"]+=2
 v=np.array(vals)
 null[label]={"draws":len(v),"exchangeable_taxa":exchange,"groups":len(groups),"distinct_permutations":len({tuple(x) for x in perms}),"observed":obs.tolist(),"q025":np.quantile(v,.025,axis=0).tolist(),"median":np.median(v,axis=0).tolist(),"q975":np.quantile(v,.975,axis=0).tolist(),"lower_tail":((1+(v<=obs).sum(0))/(len(v)+1)).tolist(),"upper_tail":((1+(v>=obs).sum(0))/(len(v)+1)).tolist()}
 null_rows.extend({"scheme":label,"draw":i,"within":a,"between":b} for i,(a,b) in enumerate(v))
 print("B39_NULL",label,json.dumps(null[label]),flush=True)
pd.DataFrame(null_rows).to_csv(out/"null_slopes.csv",index=False)
report={"source":source,"settings":results,"held_block":cv,"null":null,"audit":audit,"limits":"Mapped traits and measured mean PAVD distributions, not realized bat vertical allocation or calibrated detection. Fixed map and trait support."}
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B39_RESULT",json.dumps(report,allow_nan=False),flush=True)
