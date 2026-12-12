import io,zipfile,hashlib,requests,pathlib,csv,json,math
import numpy as np
from scipy.special import logsumexp
from scipy.optimize import minimize
from collections import Counter
O=pathlib.Path("independent_prey_test");O.mkdir(exist_ok=True)
raw=requests.get("https://ndownloader.figshare.com/files/51560564",timeout=30).content
assert hashlib.sha256(raw).hexdigest()=="8c55f9a35867678095def4b151c5757b965795aa661dc43ea16143d839a91077"
assert hashlib.md5(raw).hexdigest()=="7b32c71d7774bb02526148a1d63f83e6"
with zipfile.ZipFile(io.BytesIO(raw)) as z:
 assert z.testzip() is None
 R=list(csv.DictReader(io.StringIO(z.read("bat_data.csv").decode("utf-8-sig")),delimiter=";"))
assert len(R)==572 and len({r["plot_session"] for r in R})==572
def num(r,k):
 s=r[k].strip()
 return float(s.replace(",",".")) if s not in ("NA","","NaN") else None
fields=["edge","open","closed","mix","all","Bbar","Ppip","NCDI","biom_lepi","biom_col","biom_rest","biom_total"]
audit={"source_rows":len(R),"missing":Counter(),"fits":0,"max_gradient":0.,"probability_max_error":0.,"leakage_checks":0,"max_biomass_sum_diff":0.,"all_vs_guild_sum_max_diff":0.,"max_iter":0}
D=[]
density=sorted(set(r["density"] for r in R));treatment=sorted(set(r["treatment"] for r in R));categories=sorted(set(r["category"] for r in R))
assert len(density)==2 and len(treatment)==2
months={m:i+1 for i,m in enumerate(["January","February","March","April","May","June","July","August","September","October","November","December"])}
for r in R:
 if num(r,"function_general")!=1 or num(r,"all") is None:
  audit["missing"]["recorder_or_all"]+=1;continue
 v={k:num(r,k) for k in fields}
 if any(v[k] is None for k in ["edge","open","closed","mix","all","NCDI","biom_lepi","biom_col","biom_rest","biom_total"]):
  audit["missing"]["incomplete_matched"]+=1;continue
 for k in ["edge","open","closed","mix","all"]:
  assert v[k]>=0 and v[k]==int(v[k])
 for k in ["biom_lepi","biom_col","biom_rest","biom_total"]:assert v[k]>=0
 assert all(math.isfinite(x) for x in v.values() if x is not None)
 total=v["biom_lepi"]+v["biom_col"]+v["biom_rest"]
 audit["max_biomass_sum_diff"]=max(audit["max_biomass_sum_diff"],abs(total-v["biom_total"]))
 audit["all_vs_guild_sum_max_diff"]=max(audit["all_vs_guild_sum_max_diff"],abs(v["all"]-sum(v[k] for k in ["edge","open","closed","mix"])))
 mo=months[r["month"]];year=int(r["year"]);post=int(not(year==2019 and mo==4))
 t=int(r["treatment"]!=("C" if "C" in treatment else treatment[0]))*post
 h=int(r["density"]==("H" if "H" in density else density[1]))
 D.append({"plot":r["plot"],"block":r["block"],"session":r["session"],"year":year,"month":mo,"category":r["category"],"x":[math.sin(2*math.pi*mo/12),math.cos(2*math.pi*mo/12),year-2019,h,t,t*h,v["NCDI"]],"prey":[v["biom_lepi"],v["biom_col"],v["biom_rest"]],"total":total,"guild":[v[k] for k in ["edge","open","closed"]],"pair":[v[k] for k in ["Ppip","Bbar"]]})
def cohort(kind):
 Q=[]
 for d in D:
  y=d[kind]
  if any(v is None for v in y) or sum(y)<=0:continue
  assert all(v>=0 and v==int(v) for v in y)
  Q.append(d)
 return Q
def support(Q,kind):
 return {"n":len(Q),"blocks":len(set(r["block"] for r in Q)),"sessions":len(set(r["session"] for r in Q)),"years":len(set(r["year"] for r in Q)),"plots":len(set(r["plot"] for r in Q)),"category_minutes":np.array([r[kind] for r in Q]).sum(0).tolist(),"blocks_both":sum(all(v>0 for v in np.array([r[kind] for r in Q if r["block"]==b]).sum(0)) for b in set(r["block"] for r in Q)),"sessions_both":sum(all(v>0 for v in np.array([r[kind] for r in Q if r["session"]==s]).sum(0)) for s in set(r["session"] for r in Q))}
def fit_scores(Q,kind,lam,h,mode):
 X=np.array([r["x"]+[math.log1p(r["total"]),math.log((r["prey"][0]+h)/(r["prey"][2]+h)),math.log((r["prey"][1]+h)/(r["prey"][2]+h))] for r in Q])
 Y=np.array([r[kind] for r in Q],float);Y/=Y.sum(1,keepdims=True)
 B=np.array([r["block"] for r in Q]);S=np.array([r["session"] for r in Q]);YR=np.array([r["year"] for r in Q])
 if mode=="block":folds=[(B==b,B!=b,str(b)) for b in sorted(set(B))]
 elif mode=="session":folds=[(S==s,S!=s,str(s)) for s in sorted(set(S))]
 elif mode=="year":folds=[(YR==y,YR!=y,str(y)) for y in sorted(set(YR))]
 else:folds=[((B==b)&(S==s),(B!=b)&(S!=s),str(b)+"|"+str(s)) for b in sorted(set(B)) for s in sorted(set(S)) if np.any((B==b)&(S==s))]
 led=[];K=Y.shape[1]
 for test,train,fold in folds:
  assert train.sum()>=30 and test.sum()>0 and not np.any(train&test)
  if mode in ["block","double"]:assert not set(B[test])&set(B[train])
  if mode in ["session","double"]:assert not set(S[test])&set(S[train])
  if mode=="year":assert not set(YR[test])&set(YR[train])
  audit["leakage_checks"]+=int(test.sum()*train.sum())
  center=X[train].mean(0);scale=X[train].std(0);scale[scale<1e-12]=1.
  Z=(X-center)/scale
  models={"B":Z[:,:7],"A":Z[:,:8],"C":Z,"I":np.column_stack([Z,Z[:,6,None]*Z[:,7:10]])}
  pred={}
  for name,Z1 in models.items():
   Z1=np.column_stack([np.ones(len(Q)),Z1])
   a=Z1[train];y=Y[train];p=a.shape[1];pen=np.r_[.001,np.repeat(lam,p-1)]
   def fun(theta):
    beta=theta.reshape(p,K-1);L=np.column_stack([np.zeros(len(a)),a@beta]);logp=L-logsumexp(L,axis=1)[:,None];P=np.exp(logp)
    loss=-np.mean(np.sum(y*logp,axis=1))+.5*np.sum(pen[:,None]*beta*beta)
    grad=a.T@(P[:,1:]-y[:,1:])/len(a)+pen[:,None]*beta
    return float(loss),grad.ravel()
   o=minimize(fun,np.zeros(p*(K-1)),jac=True,method="L-BFGS-B",options={"gtol":1e-9,"ftol":1e-13,"maxiter":300})
   grad=float(np.max(np.abs(fun(o.x)[1])));audit["max_gradient"]=max(audit["max_gradient"],grad);audit["max_iter"]=max(audit["max_iter"],int(o.nit));audit["fits"]+=1
   assert grad<2e-6,("gradient",grad,mode,fold,name)
   L=np.column_stack([np.zeros(test.sum()),Z1[test]@o.x.reshape(p,K-1)]);lp=L-logsumexp(L,axis=1)[:,None];pr=np.exp(lp)
   audit["probability_max_error"]=max(audit["probability_max_error"],float(np.max(np.abs(pr.sum(1)-1))))
   pred[name]={"ce":-np.sum(Y[test]*lp,axis=1),"tv":.5*np.sum(np.abs(Y[test]-pr),axis=1),"p":pr}
  for i,j in enumerate(np.flatnonzero(test)):
   led.append({"fold":fold,"plot":Q[j]["plot"],"block":str(B[j]),"session":str(S[j]),"year":int(YR[j]),"y":Y[j].tolist(),"scores":{n:{"ce":float(d["ce"][i]),"tv":float(d["tv"][i]),"p":d["p"][i].tolist()} for n,d in pred.items()}})
 assert len(led)==len(Q) and len({(r["plot"],r["session"]) for r in led})==len(Q)
 def groups(rows,axis):
  return {k:[r for r in rows if r[axis]==k] for k in sorted(set(r[axis] for r in rows))}
 def agg(rows,func):
  if mode=="double":
   return float(np.mean([np.mean([np.mean([func(r) for r in rr]) for rr in groups(q,"session").values()]) for q in groups(rows,"block").values()]))
  return float(np.mean([np.mean([func(r) for r in q]) for q in groups(rows,"fold").values()]))
 scores={n:{m:agg(led,lambda r:r["scores"][n][m]) for m in ["ce","tv"]} for n in models}
 comparisons={}
 for a,b in [("B","A"),("A","C"),("C","I")]:
  fun=lambda r:r["scores"][a]["ce"]-r["scores"][b]["ce"]
  axis="block" if mode=="double" else "fold"
  gg=groups(led,axis);gain={k:agg(q,fun) for k,q in gg.items()}
  ds=[agg([r for r in led if r[axis]!=k],fun) for k in gg]
  co={"gain":agg(led,fun),"relative_pct":100*(scores[a]["ce"]-scores[b]["ce"])/scores[a]["ce"],"wins":sum(x>1e-12 for x in gain.values()),"groups":len(gg),"min_delete":min(ds),"max_delete":max(ds),"group_gains":gain,"tv_gain":scores[a]["tv"]-scores[b]["tv"]}
  if mode=="double":
   ss=groups(led,"session");co["session_wins"]=sum(agg(q,fun)>1e-12 for q in ss.values());co["sessions"]=len(ss);co["min_delete_session"]=min(agg([r for r in led if r["session"]!=s],fun) for s in ss)
  comparisons[a+"_"+b]=co
 return {"n":len(led),"folds":len(folds),"scores":scores,"comparisons":comparisons,"ledger":led}
settings={"primary":(1,1),"ridge025":(.25,1),"ridge4":(4,1),"h01":(1,.1),"h10":(1,10)}
result={}
for kind in ["guild","pair"]:
 Q=cohort(kind);sup=support(Q,kind)
 if kind=="pair" and not(sup["blocks_both"]>=10 and sup["sessions_both"]>=10 and sup["n"]>=50):
  result[kind]={"support":sup,"status":"support_stop"};continue
 result[kind]={"support":sup,"status":"scored","arms":{}}
 for name,(lam,h) in settings.items():
  modes=["block","session","double"]+(["year"] if name=="primary" else [])
  result[kind]["arms"][name]={mode:fit_scores(Q,kind,lam,h,mode) for mode in modes}
census={"matched_complete":len(D),"guild_zero":sum(sum(d["guild"])==0 for d in D),"pair_missing":sum(any(v is None for v in d["pair"]) for d in D),"density":density,"treatment":treatment,"categories":categories,"sessions":Counter(r["session"] for r in R),"plots":len(set(r["plot"] for r in R)),"blocks":len(set(r["block"] for r in R))}
out={"census":census,"audit":audit,"results":result}
(O/"RESULT.json").write_text(json.dumps(out,allow_nan=False))
summary={"census":census,"audit":audit,"results":{k:{**{a:b for a,b in z.items() if a!="arms"},**({"arms":{a:{m:{p:q for p,q in v.items() if p!="ledger"} for m,v in w.items()} for a,w in z["arms"].items()}} if "arms" in z else {})} for k,z in result.items()}}
(O/"SUMMARY.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
print("SUMMARY="+json.dumps(summary,allow_nan=False),flush=True)
