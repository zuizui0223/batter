import io,json,hashlib,pathlib,math,requests,openpyxl,numpy as np
from scipy.special import gammaln,logsumexp
from scipy.optimize import minimize
from scipy.stats import spearmanr,pearsonr
O=pathlib.Path("cistrone_test");O.mkdir(exist_ok=True)
pins=[("mmc1","7220410f012954b82ae12d33a06d0a6ff70abb66aaa7e17a5aaaf874242f9259"),("mmc2","adcfc18635b5f7d804dad496f3f5108f642a86ba4aaec6d90a932c724148531d")]
audit={"checks":0,"max_grad":0.,"max_identity_error":0.,"fits":0}
def check(v,m):
 audit["checks"]+=1
 if not v:raise ValueError(m)
def close(a,b,m,tol=1e-9):
 e=abs(a-b);audit["max_identity_error"]=max(audit["max_identity_error"],e)
 check(e<tol,m)
def get(pin):
 url="https://ars.els-cdn.com/content/image/1-s2.0-S0378112726008807-"+pin[0]+".xlsx"
 r=requests.get(url,timeout=(8,25));r.raise_for_status();raw=r.content
 check(hashlib.sha256(raw).hexdigest()==pin[1],"source hash "+pin[0])
 (O/(pin[0]+".xlsx")).write_bytes(raw)
 w=openpyxl.load_workbook(io.BytesIO(raw),data_only=True,read_only=True)
 return list(w["Data"].values),list(w["Legend"].values)
i,il=get(pins[0]);b,bl=get(pins[1])
ih=list(i[0]);bh=list(b[0])
moths=["Agrotis ipsilon","Alcis bastelbergi","Amata phegea","Arctornis l-nigrum","Biston betularia","Lymantria monacha","Crambus pascuella","Tuta absoluta","Eilema caniola","Orgyia antiqua","Catocala ilia","Pscoparia basistrigalis","Eudonia lacustrata","Tineola bisselliella"]
flies=["Scathophaga stercoraria","Brevicornu foliatum","Pseudolynchia canariensis","Cylindromyia rufipes"]
it=ih[6:ih.index("Total_individuals")];bt=bh[3:bh.index("Total_bat_passes")]
check(len(it)==23 and len(bt)==17 and set(moths+flies)<=set(it),"taxa")
I={};B={}
def cnt(v):
 check(isinstance(v,(int,float)) and math.isfinite(v) and v>=0 and int(v)==v,"invalid count")
 return int(v)
for row in i[2:]:
 d=dict(zip(ih,row));k=(str(d["Plot"]).strip(),str(d["Stratum"]).lower().strip())
 check(k not in I and k[1] in ["ground","canopy"],"insect key")
 values={j:cnt(d[j]) for j in it}
 check(sum(values.values())==cnt(d["Total_individuals"]),"insect row sum")
 check(d["n_traps"]==1,"one trap")
 close(float(d["Clear_canopy_%"])+float(d["Canopy_cover_%"]),100,"cover closure",.021)
 I[k]={"moth":sum(values[j] for j in moths),"diptera":sum(values[j] for j in flies),"all":sum(values.values()),"open":float(d["Clear_canopy_%"]),"trap_height":float(d["Height_m"]),"taxa":values}
for row in b[1:]:
 d=dict(zip(bh,row));k=(str(d["Plot"]).strip(),str(d["Stratum"]).lower().strip(),cnt(d["Night"]))
 check(k not in B and k[1] in ["ground","canopy"] and k[2] in [1,2],"bat key")
 values={j:cnt(d[j]) for j in bt}
 check(sum(values.values())==cnt(d["Total_bat_passes"]),"bat row sum")
 B[k]={"taxa":values,"all":sum(values.values()),"temperature":float(d["Temp_min"]),"stand":[float(d[k]) for k in ["Mean_basal_area_m2_ha","Mean_DBH_cm","Mean_tree_height_m"]]}
plots=sorted({k[0] for k in I},key=lambda s:int(s.split()[-1]))
check(len(I)==40 and len(B)==80 and len(plots)==20,"census")
check(set(I)=={(p,z) for p in plots for z in ["ground","canopy"]},"insect join")
check(set(B)=={(p,z,n) for p in plots for z in ["ground","canopy"] for n in [1,2]},"bat join")
ledger=[]
for p in plots:
 row={"plot":p,"insect":{},"bat":{}}
 for z in ["ground","canopy"]:
  row["insect"][z]=I[p,z]
  row["bat"][z]={j:sum(B[p,z,n]["taxa"][j] for n in [1,2]) for j in bt}
 for n in [1,2]:close(B[p,"ground",n]["temperature"],B[p,"canopy",n]["temperature"],"same plot night temperature")
 check(all(B[p,z,n]["stand"]==B[p,"ground",1]["stand"] for z in ["ground","canopy"] for n in [1,2]),"stand invariance")
 row["stand"]=B[p,"ground",1]["stand"]
 ledger.append(row)
margins={z:{"insect":{k:sum(v["insect"][z][k] for v in ledger) for k in ["moth","diptera","all"]},"bat":{k:sum(v["bat"][z][k] for v in ledger) for k in bt}} for z in ["ground","canopy"]}
def logcomb(n,k):return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)
def feat(row,h,other,minimum):
 u=row["insect"]["canopy"];l=row["insect"]["ground"];a=row["bat"]["canopy"];b=row["bat"]["ground"]
 bu,bl=a["Barbastella barbastellus"],b["Barbastella barbastellus"];pu,pl=a[other],b[other]
 nb,np_=bu+bl,pu+pl;T=bu+pu;lo=max(0,T-np_);hi=min(nb,T)
 if nb<minimum or np_<minimum or lo==hi:return None
 k=np.arange(lo,hi+1,dtype=float);w=logcomb(nb,k)+logcomb(np_,T-k)
 check(lo<=bu<=hi,"conditional support")
 return {"plot":row["plot"],"x":bu,"nB":nb,"nP":np_,"T":T,"k":k,"w":w,"observed_logOR":math.log((bu+.5)/(bl+.5))-math.log((pu+.5)/(pl+.5)),"X":{"S1":u["open"]-l["open"],"S2":(u["open"]+l["open"])/2,"A":math.log(u["all"]+l["all"]+2*h),"L":math.log((u["all"]+h)/(l["all"]+h)),"C":math.log((u["moth"]+h)/(l["moth"]+h))-math.log((u["diptera"]+h)/(l["diptera"]+h))}}
def moments(row,eta):
 k=row["k"];z=row["w"]+k*eta;norm=logsumexp(z);p=np.exp(z-norm);mu=float(np.dot(p,k));v=float(np.dot(p,(k-mu)**2))
 close(float(p.sum()),1.,"probability")
 obs=int(row["x"]-k[0]);return float(norm-z[obs]),mu,v
models={"N":[],"S":["S1","S2"],"A":["S1","S2","A","L"],"T":["S1","S2","A","L","C"],"P":["C"],"Q":["S1","S2","C"]}
def fit(train,test,features,lam):
 X=np.array([[row["X"][f] for f in features] for row in train],float).reshape(len(train),len(features))
 x=np.array([test["X"][f] for f in features],float)
 mu=X.mean(axis=0);sd=X.std(axis=0);scale=np.where(sd>1e-12,sd,1)
 X=(X-mu)/scale;x=(x-mu)/scale
 X=np.column_stack((np.ones(len(train)),X));x=np.r_[1.,x]
 penalty=np.r_[.001,np.repeat(lam,len(features))]
 def objective(beta):
  a=[moments(row,float(eta)) for row,eta in zip(train,X@beta)]
  loss=np.mean([v[0] for v in a])+.5*np.dot(penalty,beta**2)
  d=np.array([v[1]-row["x"] for row,v in zip(train,a)])
  grad=X.T@d/len(train)+penalty*beta
  return float(loss),grad
 def hessian(beta):
  var=np.array([moments(row,float(eta))[2] for row,eta in zip(train,X@beta)])
  return X.T@(X*var[:,None])/len(train)+np.diag(penalty)
 opt=minimize(objective,np.zeros(X.shape[1]),jac=True,hess=hessian,method="trust-exact",options={"gtol":1e-9,"maxiter":150})
 beta=opt.x;grad=float(np.max(np.abs(objective(beta)[1])));audit["max_grad"]=max(audit["max_grad"],grad);audit["fits"]+=1
 check(grad<1e-6,"optimizer residual "+str(grad))
 eta=float(x@beta);loss,pred,_=moments(test,eta)
 return {"nll":loss,"predicted_count":pred,"abs_count_error":abs(pred-test["x"]),"eta":eta,"coef":dict(zip(["intercept"]+features,beta.tolist()))}
def corr(a,b):
 return {"pearson":float(pearsonr(a,b).statistic),"spearman":float(spearmanr(a,b).statistic)}
def run(other,h=.5,lam=1.,minimum=1,omit_max=False):
 omit=max(ledger,key=lambda z:sum(z["insect"][s]["all"] for s in ["ground","canopy"]))["plot"] if omit_max else None
 R=[f for z in ledger if z["plot"]!=omit and (f:=feat(z,h,other,minimum)) is not None]
 if len(R)<10:return {"status":"support_stop","n":len(R),"plots":[z["plot"] for z in R]}
 out=[]
 for row in R:
  train=[v for v in R if v["plot"]!=row["plot"]];check(len(train)==len(R)-1,"held plot")
  out.append({"plot":row["plot"],"observed":row["x"],"nB":row["nB"],"nP":row["nP"],"T":row["T"],"X":row["X"],"observed_logOR":row["observed_logOR"],"models":{k:fit(train,row,v,lam) for k,v in models.items()}})
 def comparison(a,b):
  d=np.array([v["models"][a]["nll"]-v["models"][b]["nll"] for v in out]);c=np.array([v["models"][a]["abs_count_error"]-v["models"][b]["abs_count_error"] for v in out])
  return {"base":a,"test":b,"mean_gain":float(d.mean()),"wins":int(sum(d>1e-12)),"min_delete":float(min(np.delete(d,i).mean() for i in range(len(d)))),"max_delete":float(max(np.delete(d,i).mean() for i in range(len(d)))),"count_MAE_gain":float(c.mean()),"positive_C_coef":sum(v["models"][b]["coef"].get("C",0)>0 for v in out)}
 return {"status":"scored","n":len(R),"plots":[v["plot"] for v in R],"omit":omit,"mean_scores":{k:{"nll":float(np.mean([v["models"][k]["nll"] for v in out])),"count_mae":float(np.mean([v["models"][k]["abs_count_error"] for v in out]))} for k in models},"comparisons":{a+"_"+b:comparison(a,b) for a,b in [("A","T"),("N","P"),("S","Q"),("N","S"),("S","A")]},"correlations":{"prey_vs_bat":corr([v["X"]["C"] for v in R],[v["observed_logOR"] for v in R]),"prey_vs_total_layer":corr([v["X"]["C"] for v in R],[v["X"]["L"] for v in R])},"ledgers":out}
a="Pipistrellus pipistrellus";bb="Myotis cf mystacinus"
settings=[("primary",{}),("h025",{"h":.25}),("h1",{"h":1.}),("lambda025",{"lam":.25}),("lambda4",{"lam":4.}),("min3",{"minimum":3}),("omit_high_insect",{"omit_max":True})]
results={k:run(a,**v) for k,v in settings};secondary=run(bb)
res={"pins":pins,"census":{"plots":len(plots),"insect_rows":len(I),"bat_rows":len(B),"recorder_height_in_data": "Recorder_height_m" in bh,"insect_total":sum(v["insect"]["all"] for v in margins.values()),"bat_total":sum(sum(v["bat"].values()) for v in margins.values())},"margins":margins,"ledger":ledger,"results":results,"secondary":secondary,"audit":audit}
(O/"RESULT.json").write_text(json.dumps(res,indent=2,allow_nan=False))
small={**res,"ledger":None,"results":{k:{j:v for j,v in z.items() if j!="ledgers"} for k,z in results.items()},"secondary":{j:v for j,v in secondary.items() if j!="ledgers"}}
(O/"SUMMARY.json").write_text(json.dumps(small,indent=2,allow_nan=False))
print("SUMMARY="+json.dumps(small,allow_nan=False),flush=True)
# independent transport of complete output via compressed logs if compact enough
import gzip,base64
print("RESULT_GZIP_B64="+base64.b64encode(gzip.compress(json.dumps(res,allow_nan=False).encode(),mtime=0)).decode(),flush=True)
