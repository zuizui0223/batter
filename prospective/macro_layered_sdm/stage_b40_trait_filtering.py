import pathlib,hashlib
base=pathlib.Path(__file__).with_name("stage_b39_macro_structural_functional.py")
b=base.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="f9a9f6fbd77150ccc9bd91c9895280c1d1539778"
prefix=b.decode().split("\nsettings=[",1);assert len(prefix)==2
exec(compile(prefix[0],str(base),"exec"),globals())
assert len(names)==264 and family is not None
outcomes=["mean_AR","mean_WL","disp_AR","disp_WL","cov_AR_WL"];preds=["within","between"]
def responses(M,z):
 k=np.asarray(M.sum(1)).ravel()
 s=M@z;ss=M@(z*z);mu=s/k[:,None];d=2*(ss-s*s/k[:,None])/(k[:,None]-1)
 cov=2*(M@(z[:,0]*z[:,1])-s[:,0]*s[:,1]/k)/(k-1)
 return np.column_stack([mu,d,cov])
settings=[("primary",inside,P,10,5),("min5",inside,P,5,5),("min20",inside,P,20,5),("contained",contained,P,10,5),("block10",inside,P,10,10),("centered",inside,PC,10,5)]
summaries={};cv={};cv_rows=[];direct_error=0.;checks=0
for label,mask,p,minn,bl in settings:
 df,M=aggregate(mask,p,minn);g=prep(df,bl);F=responses(M,Z[:,:2]);s=slopes(F,g)
 assert np.isfinite(s).all()
 summaries[label]={"cells":len(df),"native":int(df.native_n.sum()),"taxa":int((np.asarray(M.sum(0)).ravel()>0).sum()),"regions":list(g),"regional":{k:s[i].T.tolist() for i,k in enumerate(g)},"mean":s.mean(0).T.tolist(),"omit":{k:np.delete(s,i,axis=0).mean(0).T.tolist() for i,k in enumerate(g)}}
 for i in np.linspace(0,len(df)-1,80,dtype=int):
  zz=Z[M.getrow(i).indices,:2];a,b=np.triu_indices(len(zz),1);diff=zz[a]-zz[b]
  v=np.r_[zz.mean(0),(diff*diff).mean(0),(diff[:,0]*diff[:,1]).mean()]
  err=float(np.max(abs(v-F[i])));direct_error=max(direct_error,err);checks+=5;assert err<1e-10
 if label=="primary":
  assert len(df)==3282 and int(df.native_n.sum())==142370 and len(g)==5 and int((np.asarray(M.sum(0)).ravel()>0).sum())==213
  expected=np.array([[-.41666368586314595,.0071820336062078435],[.20704272664811665,.05476855604178327]])
  assert np.max(abs(s.mean(0).T[2:4]-expected))<1e-10
  primary=(df,M,g,F)
  for j,name in enumerate(outcomes):
   cs,folds=held(df,F[:,j],g);cv[name]=cs
   cv_rows.extend({"outcome":name,**f} for f in folds)
  for j,name in enumerate(outcomes):df[name]=F[:,j]
  df.to_csv(out/"parent_trait_metrics.csv",index=False)
 print("B40_SETTING",label,json.dumps(summaries[label]["mean"]),flush=True)
df,M,g,F=primary
obs=np.array(summaries["primary"]["mean"])
k=np.asarray(M.sum(1)).ravel();nn=len(names);rng=np.random.default_rng(20261204);null={};null_rows=[]
for label,cls in [("global",np.zeros(nn,int)),("genus",genus),("family",family)]:
 groups=[np.flatnonzero(cls==a) for a in sorted(set(cls))];perms=[]
 for i in range(1999):
  pp=np.arange(nn)
  for a in groups:
   if len(a)>1:pp[a]=rng.permutation(a)
  perms.append(pp)
 pp=np.array(perms);assert np.all(np.sort(pp,axis=1)==np.arange(nn))
 for a in groups:assert np.isin(pp[:,a],a).all()
 vals=[]
 for start in range(0,len(pp),32):
  p=pp[start:start+32];batch=len(p);z=Z[p,:2].transpose(1,0,2)
  sums=(M@z.reshape(nn,-1)).reshape(len(k),batch,2)
  ss=(M@(z*z).reshape(nn,-1)).reshape(len(k),batch,2)
  mu=sums/k[:,None,None];dv=2*(ss-sums*sums/k[:,None,None])/(k[:,None,None]-1)
  cov=2*(M@(z[:,:,0]*z[:,:,1])-sums[:,:,0]*sums[:,:,1]/k[:,None])/(k[:,None]-1)
  y=np.concatenate([mu,dv,cov[:,:,None]],axis=2)
  v=slopes(y.reshape(len(k),batch*5),g).mean(0).T.reshape(batch,5,2)
  if start==0:
   direct=slopes(responses(M,Z[p[0],:2]),g,True).mean(0).T
   assert np.max(abs(direct-v[0]))<1e-10;checks+=10
  vals.extend(v.tolist())
 a=np.array(vals);assert a.shape==(1999,5,2)
 mn=a.mean(0);sd=a.std(0);assert (sd>0).all()
 maxT=np.max(abs((a-mn)/sd),axis=(1,2));T=(obs-mn)/sd
 adjusted=(1+(maxT[:,None,None]>=abs(T)[None,:,:]).sum(0))/2000
 lo=(1+(a<=obs).sum(0))/2000;hi=(1+(a>=obs).sum(0))/2000
 null[label]={"draws":1999,"exchangeable":sum(len(x) for x in groups if len(x)>1),"mean":mn.tolist(),"sd":sd.tolist(),"q025":np.quantile(a,.025,axis=0).tolist(),"q975":np.quantile(a,.975,axis=0).tolist(),"deviation":T.tolist(),"p_equal_tail":np.minimum(1,2*np.minimum(lo,hi)).tolist(),"p_maxT":adjusted.tolist()}
 for i,v in enumerate(a):
  for j,name in enumerate(outcomes):null_rows.append({"scheme":label,"draw":i,"outcome":name,"within":v[j,0],"between":v[j,1]})
 print("B40_NULL",label,json.dumps(null[label]["p_maxT"]),flush=True)
tests=[]
for i,name in enumerate(outcomes):
 for j,pr in enumerate(preds):
  sign=np.sign(obs[i,j]);reg=np.array([x[i][j] for x in summaries["primary"]["regional"].values()])
  sens={key:val["mean"][i][j] for key,val in summaries.items() if key!="primary"}
  c=cv[name]["CB_CWB" if j==0 else "CW_CWB"]
  p={a:null[a]["p_maxT"][i][j] for a in ["global","genus","family"]}
  conditions={"restricted_nulls":all(p[x]<=.05 for x in ["genus","family"]),"same_null_deviation_sign":all(np.sign(null[x]["deviation"][i][j])==sign for x in ["genus","family"]),"regions":int((np.sign(reg)==sign).sum())>=4,"sensitivity":all(np.sign(v)==sign for v in sens.values()),"spatial":c["gain"]>0 and sum(v["gain"]>0 for v in c["regional"].values())>=3}
  tests.append({"outcome":name,"predictor":pr,"slope":float(obs[i,j]),"regional_same_sign":int((np.sign(reg)==sign).sum()),"sensitivity":sens,"p_maxT":p,"conditional_gain":c["gain"],"positive_regions":sum(v["gain"]>0 for v in c["regional"].values()),"conditions":conditions,"eligible":all(conditions.values())})
pd.DataFrame(cv_rows).to_csv(out/"held_trait_scores.csv",index=False)
pd.DataFrame(null_rows).to_csv(out/"null_trait_slopes.csv",index=False)
report={"source":source,"outcomes":outcomes,"predictors":preds,"settings":summaries,"cv":cv,"null":null,"tests":tests,"audit":{"direct_checks":checks,"max_pair_error":direct_error,**audit},"limits":"Exploratory follow-up, mapped trait location and dispersion, not realized use, causal filtering, or calibrated SDM."}
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B40_RESULT",json.dumps(report,allow_nan=False),flush=True)
