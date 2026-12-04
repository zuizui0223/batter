import pathlib,hashlib
base42=pathlib.Path(__file__).with_name("stage_b42_taxonomic_decomposition.py")
bb=base42.read_bytes()
assert hashlib.sha1(b"blob "+str(len(bb)).encode()+b"\0"+bb).hexdigest()=="9807bc18cce43477e61e01bfdaf551ebfe8c7299"
pre=bb.decode().split('\nsettings={};settings["primary"]',1);assert len(pre)==2
exec(compile(pre[0],str(base42),"exec"),globals())
# Schema independently confirmed in pinned V83 protocol and source consumer
# prospective/macro_structural_scale/run.py, 510a03e3963b7b611778934120d59940af93aea5.
schema=["log1p_RH98","lower_PAVD_fraction","bio1","bio4","bio5","bio6","bio12","bio15","cover","log1p_PAI","abs_lat"]
V=npz(member("environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf"))
assert all(np.array_equal(V[k],E[k]) for k in ["row","col","region","regions"])
assert V["values"].shape==(167361,11) and np.isfinite(V["values"]).all()
idx=np.flatnonzero(inside);codes=region[idx].astype(np.int64)*np.prod(rs)+rr[idx]*rs[1]+cc[idx]
u,iv,native_n=np.unique(codes,return_inverse=True,return_counts=True)
means=np.column_stack([np.bincount(iv,weights=V["values"][idx,k])/native_n for k in range(11)])
target=np.array([regions.index(reg)*np.prod(rs)+r0*rs[1]+c0 for reg,r0,c0 in zip(df.region,df.row,df.col)])
p=np.searchsorted(u,target);assert np.array_equal(u[p],target) and np.array_equal(native_n[p],df.native_n)
F=means[p]
for j in np.linspace(0,len(df)-1,100,dtype=int):
 check("environment_direct_mean",F[j]-V["values"][idx[iv==p[j]]].mean(0),1e-8)
assert len(df)==3282 and int(df.native_n.sum())==142370
for k,name in enumerate(schema):df[name]=F[:,k]
X0=matrix(df);climate=F[:,2:8];quantity=F[:,[0,8,9]]
# Last two columns always within/between for coefficient extraction.
models={"B":X0,"K":np.c_[X0[:,:6],climate,X0[:,-2:]],"Q":np.c_[X0[:,:6],climate,quantity,X0[:,-2:]]}
Y=community(M,H);total=Y.sum(1);k=np.asarray(M.sum(1)).ravel();nn=len(names)
old=json.loads(pathlib.Path(__file__).with_name("STAGE_B42_TAXONOMIC_DECOMPOSITION_RESULT.json").read_text())
report={"source":source,"cache_schema":schema,"source_cache_commit":"510a03e3963b7b611778934120d59940af93aea5","parents":len(df),"native":int(df.native_n.sum()),"species":int(active.sum()),"traits":traits,"terms":terms,"predictors":axes,"adjustments":{},"null":{},"cv":{}}
designs={}
for label,X in models.items():
 regout={};des={};stop=[]
 for reg in sorted(df.region.unique()):
  i=np.flatnonzero(df.region.to_numpy()==reg);w,ids=block_weights(df.iloc[i],5)
  a=X[i];mu=w@a;sd=np.sqrt(w@((a-mu)**2))
  if np.any(sd<1e-12):stop.append([reg,"constant"]);continue
  A=np.c_[np.ones(len(i)),(a-mu)/sd];Aw=A*np.sqrt(w)[:,None]
  sing=np.linalg.svd(Aw,compute_uv=False);rank=int(np.linalg.matrix_rank(Aw))
  if rank!=A.shape[1]:stop.append([reg,"rank",rank,A.shape[1]]);continue
  L=np.linalg.pinv(Aw)[-2:]*np.sqrt(w)[None,:]
  yy=total[i];ys=np.sqrt(w@((yy-w@yy)**2));assert (ys>1e-12).all()
  v=np.einsum("pi,ikt->tkp",L,Y[i])/ys[:,None,None]
  ref=np.linalg.lstsq(Aw,(yy-w@yy)/ys*np.sqrt(w)[:,None],rcond=None)[0][-2:].T
  check("component_sum",v.sum(1)-ref)
  regout[reg]={"contributions":v.tolist(),"total":v.sum(1).tolist(),"rank":rank,"columns":A.shape[1],"condition":float(sing[0]/sing[-1]),"parents":len(i),"blocks":len(set(ids))}
  des[reg]=(i,w,L,ys)
 if stop:
  report["adjustments"][label]={"gate":"rank_or_constant_stop","details":stop};continue
 a=np.array([v["contributions"] for v in regout.values()])
 report["adjustments"][label]={"regional":regout,"mean":a.mean(0).tolist(),"total":a.mean(0).sum(1).tolist(),"omit":{r:np.delete(a,j,0).mean(0).tolist() for j,r in enumerate(regout)}}
 designs[label]=des
 print("B43_ADJUSTMENT",label,json.dumps(report["adjustments"][label]["mean"]),flush=True)
assert "B" in designs
check("B42_baseline_replay",np.array(report["adjustments"]["B"]["mean"])-np.array(old["settings"]["primary"]["mean"]))
# Preserve the original B42 permutation stream: species then genus.
rng=np.random.default_rng(20261204);nullrows=[]
def estimate(V,des):
 y=(M@V)/k[:,None]
 return np.mean([(L@y[i]).T.reshape(-1,2,2)/ys[None,:,None] for i,w,L,ys in des.values()],axis=0)
for term,which in [("species",2),("genus",1)]:
 if which==2:
  pg=[ix for ix in gi if len(ix)>1]
 else:
  by=collections.defaultdict(list)
  for j,ix in enumerate(gi):by[(family[ix[0]],len(ix))].append(j)
  pg=[np.array(v) for v in by.values() if len(v)>1]
 vals={label:[] for label in designs}
 for start in range(0,1999,32):
  m=min(32,1999-start);arr=[]
  for j in range(m):
   v=H[:,which].copy()
   if which==2:
    for ix in pg:v[ix]=H[rng.permutation(ix),which]
   else:
    for a in pg:
     for dest,src in zip(a,rng.permutation(a)):v[gi[dest]]=H[gi[src][0],which]
   arr.append(v)
  A=np.stack(arr,axis=1).reshape(nn,-1)
  for label,des in designs.items():
   v=estimate(A,des)
   if start==0:check("null_batch_replay",v[0]-estimate(arr[0],des)[0])
   vals[label].extend(v.tolist())
 for label,vl in vals.items():
  a=np.asarray(vl);obs=np.array(report["adjustments"][label]["mean"])[:,which,:]
  check("null_observed_replay",estimate(H[:,which],designs[label])[0]-obs)
  mu=a.mean(0);sd=a.std(0);assert (sd>1e-12).all()
  t=(obs-mu)/sd;mt=np.max(abs((a-mu)/sd),axis=(1,2));pa=(1+(mt[:,None,None]>=abs(t)[None,:,:]).sum(0))/2000
  if label=="B":
   check("B42_null_mean_replay",mu-np.array(old["null"][term]["mean"]))
   check("B42_null_p_replay",pa-np.array(old["null"][term]["p_maxT"]))
  report["null"].setdefault(label,{})[term]={"observed":obs.tolist(),"null_mean":mu.tolist(),"q025":np.quantile(a,.025,axis=0).tolist(),"q975":np.quantile(a,.975,axis=0).tolist(),"p_maxT":pa.tolist(),"deviation":t.tolist()}
  for i,v in enumerate(a):
   for j,t0 in enumerate(traits):nullrows.append({"adjustment":label,"term":term,"draw":i,"trait":t0,"within":v[j,0],"between":v[j,1]})
  print("B43_NULL",label,term,json.dumps(pa.tolist()),flush=True)
pd.DataFrame(nullrows).to_csv(out/"null_context.csv",index=False)
# Multivariate solves with independent outcome-wise standardization, identical
# ridge solutions to separate fits; held blocks train only.
YY=np.concatenate([Y.transpose(0,2,1).reshape(len(df),6),total],axis=1)
onames=[t+"_"+c0 for t in traits for c0 in terms]+["AR_total","WL_total"]
foldrows=[]
for label,block in [(m,5) for m in designs]+([("Q",8)] if "Q" in designs else []):
 X=models[label];p=X.shape[1];Ccols=list(range(p-2))+[p-1];Wcols=list(range(p));folds=[];failed=[]
 for reg in sorted(df.region.unique()):
  i=np.flatnonzero(df.region.to_numpy()==reg);w,ids=block_weights(df.iloc[i],block)
  if len(set(ids))<5:failed.append([reg,"blocks"]);continue
  for bid in sorted(set(ids)):
   it=i[ids!=bid];ie=i[ids==bid];tw,_=block_weights(df.iloc[it],block)
   a=X[it];q=X[ie];mu=tw@a;sd=np.sqrt(tw@((a-mu)**2))
   y=YY[it];ym=tw@y;ys=np.sqrt(tw@((y-ym)**2))
   if np.any(sd<1e-12) or np.any(ys<1e-12):failed.append([reg,bid,"constant"]);continue
   a=(a-mu)/sd;q=(q-mu)/sd;y=(y-ym)/ys;test=(YY[ie]-ym)/ys
   loss=[]
   for cols in [Ccols,Wcols]:
    D=np.c_[np.ones(len(it)),a[:,cols]];Q=np.c_[np.ones(len(ie)),q[:,cols]];regu=np.r_[0,np.full(len(cols),.05)]
    beta=np.linalg.solve(D.T@(tw[:,None]*D)+np.diag(regu),D.T@(tw[:,None]*y))
    ref=np.linalg.lstsq(np.vstack([D*np.sqrt(tw)[:,None],np.diag(np.sqrt(regu))]),np.vstack([y*np.sqrt(tw)[:,None],np.zeros((len(regu),len(onames)))]),rcond=None)[0]
    check("ridge_direct",beta-ref)
    loss.append(np.mean((test-Q@beta)**2,axis=0))
   for j,nm in enumerate(onames):folds.append({"region":reg,"block":bid,"outcome":nm,"baseline":loss[0][j],"full":loss[1][j],"gain":loss[0][j]-loss[1][j],"cells":len(ie)})
 key0=label+"_"+str(block)
 if failed:report["cv"][key0]={"gate":"support_stop","details":failed};continue
 f=pd.DataFrame(folds);reg=f.groupby(["outcome","region"]).gain.mean()
 result={}
 for nm in onames:
  q=f[f.outcome==nm];r=reg.loc[nm]
  result[nm]={"gain":float(r.mean()),"positive_regions":int((r>0).sum()),"positive_blocks":int((q.gain>0).sum()),"blocks":len(q),"regional":r.to_dict()}
 if label=="B" and block==5:
  check("B42_cv_AR",result["AR_total"]["gain"]-old["cv"]["AR_total"]["CB_CWB"]["gain"])
  check("B42_cv_WL",result["WL_total"]["gain"]-old["cv"]["WL_total"]["CB_CWB"]["gain"])
 report["cv"][key0]=result
 foldrows.extend({"adjustment":key0,**v} for v in folds)
 print("B43_CV",key0,json.dumps(result["WL_genus_within_family"]),flush=True)
pd.DataFrame(foldrows).to_csv(out/"held_context.csv",index=False)
df.to_csv(out/"parent_climate_context.csv",index=False)
if "Q" in designs and "gate" not in report["cv"].get("Q_5",{"gate":"missing"}):
 q=report["adjustments"]["Q"];n=report["null"]["Q"]["genus"];c=report["cv"]["Q_5"]["WL_genus_within_family"]
 cond={"all_regions_negative":all(v["contributions"][1][1][0]<0 for v in q["regional"].values()),"maxT_pass":n["p_maxT"][1][0]<=.05,"cv_four_regions":c["positive_regions"]>=4}
 report["gate"]={"conditions":cond,"passed":all(cond.values())}
else:report["gate"]={"passed":False,"reason":"Q support stop"}
report["audit"]=A42
report["limits"]="Same mapped response and native sources. Climate-context adjustment not causal, independent replication, or flight-height calibration."
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B43_RESULT",json.dumps(report,allow_nan=False),flush=True)
