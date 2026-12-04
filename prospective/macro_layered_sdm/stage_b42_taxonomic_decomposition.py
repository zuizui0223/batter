import pathlib,hashlib
base=pathlib.Path(__file__).with_name("stage_b39_macro_structural_functional.py")
b=base.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="f9a9f6fbd77150ccc9bd91c9895280c1d1539778"
prefix=b.decode().split("\nsettings=[",1);assert len(prefix)==2
exec(compile(prefix[0],str(base),"exec"),globals())
assert len(names)==264 and family is not None
traits=["AR","WL"];terms=["family","genus_within_family","species_within_genus"]
axes=["within","between"];spatial=["within2","between2_within4","between4_within8","between8"]
A42={"checks":0,"errors":{}}
def check(key,a,tol=1e-9):
 e=float(np.max(np.abs(a)));A42["errors"][key]=max(e,A42["errors"].get(key,0.));A42["checks"]+=1
 assert e<tol,(key,e)
z=Z[:,:2]
gnames=sorted(set(genus));fnames=sorted(set(family))
gi=[np.flatnonzero(genus==g) for g in gnames]
fi=[np.flatnonzero(family==f) for f in fnames]
assert all(len(set(family[ix]))==1 for ix in gi)
def reference(active,equal_genus=False):
 F=np.zeros_like(z);G=np.zeros_like(z)
 for ix in gi:
  q=ix[active[ix]]
  if len(q):G[ix]=z[q].mean(0)
 for ix in fi:
  q=ix[active[ix]]
  if len(q):
   if equal_genus:
    v=np.unique(genus[q],return_index=True)[1];F[ix]=G[q[v]].mean(0)
   else:F[ix]=z[q].mean(0)
 H=np.stack([F,G-F,z-G],axis=1)
 check("species_identity",H.sum(1)-z)
 for ix in gi:
  q=ix[active[ix]]
  if len(q):check("genus_centering",H[q,2].mean(0))
 if not equal_genus:
  for ix in fi:
   q=ix[active[ix]]
   if len(q):check("family_centering",H[q,1].mean(0))
 return H
def community(M,H):
 k=np.asarray(M.sum(1)).ravel()
 return (M@H.reshape(len(names),6)).reshape(len(k),3,2)/k[:,None,None]
def base_summary(df,M,H,block):
 Y=community(M,H);total=Y.sum(1);groups=prep(df,block);res={};design={}
 direct=(M@z)/np.asarray(M.sum(1)).ravel()[:,None]
 check("cell_total",total-direct)
 for j in np.linspace(0,len(df)-1,min(80,len(df)),dtype=int):
  check("direct_membership",Y[j]-H[M.getrow(j).indices].mean(0))
 for reg,(i,w,X,L,ids) in groups.items():
  y=total[i];sd=np.sqrt(w@((y-w@y)**2));assert (sd>1e-12).all()
  v=np.einsum("pi,ikt->tkp",L,Y[i])/sd[:,None,None]
  d=L@y/sd[None,:]
  check("slope_identity",v.sum(1)-d.T)
  b=np.linalg.lstsq(X*np.sqrt(w)[:,None],(y-w@y)/sd*np.sqrt(w)[:,None],rcond=None)[0][-2:]
  check("wls_direct",d-b)
  res[reg]={"cells":len(i),"blocks":len(set(ids)),"total":d.T.tolist(),"contributions":v.tolist()}
  design[reg]=(i,w,L,sd)
 a=np.array([v["contributions"] for v in res.values()])
 return {"cells":len(df),"native_cells":int(df.native_n.sum()),"species":int((np.asarray(M.sum(0)).ravel()>0).sum()),"regional":res,"mean":a.mean(0).tolist(),"total":a.mean(0).sum(1).tolist(),"omit":{k:np.delete(a,i,0).mean(0).tolist() for i,k in enumerate(res)}},Y,design,groups
df,M=aggregate(inside,P,10);active=np.asarray(M.sum(0)).ravel()>0
assert len(df)==3282 and int(df.native_n.sum())==142370 and active.sum()==213
H=reference(np.ones(len(names),bool))
settings={};settings["primary"],Y,design,groups=base_summary(df,M,H,5)
check("B40_total_replay",np.array(settings["primary"]["total"])-np.array([[-.6699735439485213,.023785722137018826],[-.5046408812605654,-.01057661862301727]]))
settings["mapped_reference"],_,_,_=base_summary(df,M,reference(active),5)
settings["equal_genus_family"],_,_,_=base_summary(df,M,reference(np.ones(len(names),bool),True),5)
for label,mask,p,minn,bs in [("centered",inside,PC,10,5),("contained",contained,P,10,5),("min5",inside,P,5,5),("min20",inside,P,20,5),("block10",inside,P,10,10)]:
 d,m=aggregate(mask,p,minn);settings[label],_,_,_=base_summary(d,m,H,bs)
for k,v in settings.items():print("B42_TAXON",k,json.dumps({"mean":v["mean"],"total":v["total"]}),flush=True)
# Crossed taxonomic x nested geographic decomposition. Fixed total outcome scaling.
def proj(a,w,ids):
 u,inv=np.unique(ids,return_inverse=True);mass=np.bincount(inv,weights=w)
 return np.bincount(inv,weights=w*a)/mass[inv] if False else (np.bincount(inv,weights=w*a)/mass)[inv]
cross={}
for reg,(i,w,L,sd) in design.items():
 sub=df.iloc[i];X=matrix(sub);X=X[:,[0,1,2,3,4,5,7]]
 mu=w@X;ss=np.sqrt(w@((X-mu)**2));C=np.c_[np.ones(len(i)),(X-mu)/ss]
 sw=np.sqrt(w);inv=np.linalg.pinv(C*sw[:,None])*sw[None,:]
 resid=lambda a:a-C@(inv@a)
 x=sub.within.to_numpy();x=(x-w@x)/np.sqrt(w@((x-w@x)**2));xr=resid(x)
 av=[proj(xr,w,np.array([str(r//b)+":"+str(c//b) for r,c in zip(sub.row,sub.col)])) for b in [2,4,8]]
 xp=np.column_stack([xr-av[0],av[0]-av[1],av[1]-av[2],av[2]])
 den=w@(xr*xr);Q=(w[:,None]*resid(xp)).T/den
 v=np.einsum("pi,ikt->tkp",Q,Y[i])/sd[:,None,None]
 check("cross_taxon_margin",v.sum(2)-np.array(settings["primary"]["regional"][reg]["contributions"])[:,:,0])
 check("cross_spatial_direct",v.sum(1)-(Q@Y[i].sum(1)/sd[None,:]).T)
 cross[reg]=v.tolist()
cross_mean=np.mean(list(cross.values()),axis=0)
b41=np.array([[-.1272323816832726,-.05178648966639615,-.24932989378205073,-.24162477881680192],[-.029405555179730147,-.06764882706866834,-.1467255973627449,-.26086090164942144]])
check("B41_spatial_margin",cross_mean.sum(1)-b41)
check("B42_taxon_margin",cross_mean.sum(2)-np.array(settings["primary"]["mean"])[:,:,0])
# Conditional permutation of component only, fixed observed total SD.
rng=np.random.default_rng(20261204);null={};nullrows=[];k=np.asarray(M.sum(1)).ravel();nn=len(names)
def estimate(V):
 # V is species x (batch*2)
 y=(M@V)/k[:,None]
 vals=[]
 for i,w,L,sd in design.values():
  b=(L@y[i]).T.reshape(-1,2,2)/sd[None,:,None]
  vals.append(b)
 return np.mean(vals,axis=0)
for term,which in [("species",2),("genus",1)]:
 if which==2:
  eligible=[ix for ix in gi if len(ix)>1]
  exg=len(eligible);ext=sum(len(ix) for ix in eligible)
  permgroups=eligible
 else:
  by=collections.defaultdict(list)
  for j,ix in enumerate(gi):by[(family[ix[0]],len(ix))].append(j)
  permgroups=[np.array(v) for v in by.values() if len(v)>1]
  exg=sum(len(a) for a in permgroups);ext=sum(len(gi[j]) for a in permgroups for j in a)
  if exg<10 or ext<20:
   null[term]={"gate":"insufficient_exchangeable_genera_or_taxa","genera":exg,"taxa":ext};continue
 obs=np.array(settings["primary"]["mean"])[:,which,:]
 check("null_observed_replay",estimate(H[:,which])[0]-obs)
 vals=[]
 for start in range(0,1999,32):
  n=min(32,1999-start);arr=[]
  for j in range(n):
   V=H[:,which].copy()
   if which==2:
    for ix in permgroups:V[ix]=H[rng.permutation(ix),which]
    for ix in gi:check("species_null_genus_sum",V[ix].sum(0)-H[ix,which].sum(0))
   else:
    for a in permgroups:
     for dest,src in zip(a,rng.permutation(a)):V[gi[dest]]=H[gi[src][0],which]
    for ix in fi:check("genus_null_family_sum",V[ix].sum(0)-H[ix,which].sum(0))
   arr.append(V)
  v=estimate(np.stack(arr,axis=1).reshape(nn,-1))
  if start==0:
   v0=arr[0];y0=(M@v0)/k[:,None]
   direct=[]
   for i,w,L,sd in design.values():direct.append((L@y0[i]).T/sd[:,None])
   check("null_batch_replay",v[0]-np.mean(direct,axis=0))
  vals.extend(v.tolist())
 a=np.array(vals);assert a.shape==(1999,2,2)
 mu=a.mean(0);ss=a.std(0);assert (ss>1e-12).all()
 t=(obs-mu)/ss;mt=np.max(abs((a-mu)/ss),axis=(1,2));pa=(1+(mt[:,None,None]>=abs(t)[None,:,:]).sum(0))/2000
 null[term]={"draws":len(a),"exchangeable_genera":exg,"exchangeable_taxa":ext,"observed":obs.tolist(),"mean":mu.tolist(),"sd":ss.tolist(),"q025":np.quantile(a,.025,axis=0).tolist(),"q975":np.quantile(a,.975,axis=0).tolist(),"p_maxT":pa.tolist(),"deviation":t.tolist()}
 for j,v in enumerate(a):
  for t0,tr0 in enumerate(traits):nullrows.append({"term":term,"draw":j,"trait":tr0,"within":v[t0,0],"between":v[t0,1]})
 print("B42_NULL",term,json.dumps(null[term]),flush=True)
pd.DataFrame(nullrows).to_csv(out/"null_taxonomic_slopes.csv",index=False)
# Same held-model comparison, separately scaled component responses. No additive loss claim.
cv={};foldrows=[]
for ti,t in enumerate(traits):
 for ci,c0 in enumerate(terms+["total"]):
  yy=Y[:,ci,ti] if ci<3 else Y.sum(1)[:,ti]
  try:
   ans,folds=held(df,yy,groups);cv[t+"_"+c0]=ans
   foldrows.extend({"trait":t,"component":c0,**f} for f in folds)
  except ValueError as e:cv[t+"_"+c0]={"gate":"constant_support","detail":str(e)}
check("B40_CV_replay_AR",cv["AR_total"]["CB_CWB"]["gain"]-.02065029390609193)
check("B40_CV_replay_WL",cv["WL_total"]["CB_CWB"]["gain"]-.01078190767774036)
pd.DataFrame(foldrows).to_csv(out/"held_taxonomic_scores.csv",index=False)
for ti,t in enumerate(traits):
 for ci,c0 in enumerate(terms):df[t+"_"+c0]=Y[:,ci,ti]
df.to_csv(out/"parent_components.csv",index=False)
pd.DataFrame({"name":names,"genus":genus,"family":family,"primary_mapped":active,**{t+"_"+c:H[:,i,j] for j,t in enumerate(traits) for i,c in enumerate(terms)}}).to_csv(out/"species_components.csv",index=False)
report={"source":source,"reference":{"taxa":nn,"families":len(fnames),"genera":len(gnames),"primary_taxa":int(active.sum()),"primary_families":len(set(family[active])),"primary_genera":len(set(genus[active]))},"traits":traits,"components":terms,"predictors":axes,"spatial_components":spatial,"settings":settings,"cross":{"regional":cross,"mean":cross_mean.tolist()},"null":null,"cv":cv,"audit":A42,"limits":"Same-source arithmetic decomposition of mapped equal-species means. Signed contributions not causal fractions or observed height use."}
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B42_RESULT",json.dumps(report,allow_nan=False),flush=True)
