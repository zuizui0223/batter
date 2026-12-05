import sys,pathlib,hashlib,zipfile,csv,io,json,collections,math
import numpy as np
from scipy.linalg import helmert
from scipy.special import logsumexp
from scipy.optimize import minimize
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def parse(b):
 s=b.decode("utf-8-sig");d=csv.Sniffer().sniff(s[:4096],delimiters=",;\t")
 return list(csv.DictReader(io.StringIO(s),dialect=d))
def count(v):
 x=float(v);assert math.isfinite(x) and x>=0 and x==int(x);return int(x)
p=[p for p in (root/"b28").rglob("*") if p.is_file() and sha(p.read_bytes())=="25fc6d17a14af570a4c2ac908a945e98d0206e900fb5520aa2f7b02998c8b05e"];assert len(p)==1
with zipfile.ZipFile(p[0]) as f:
 assert f.testzip() is None
 b={}
 for n,h in [("guildact.csv","db11b3f442c5b192bcf02440b53df649f747de6e9296d3f3bec902cd9ccf40a3"),("species_act.csv","4c15238f71d03c29ea431cd1c213e5d1482c24af6c9452d46c37d6b9223668d7"),("README_verticalstrat_models.txt","7fd0476274201fe74490f0454888dd8a5f9c90a841a577e3e6f4c0a8b366f5b3")]:
  b[n]=f.read(n);assert sha(b[n])==h
a=parse(b["guildact.csv"]);sp=parse(b["species_act.csv"])
assert len(a)==1164 and len(sp)==388
keyfields=["plot","date","plot_def","habitat","structure","height"]
g1=["OSF","ESF","NSF"];c1=["closed canopy","gap"];l1=["low","mid","high"]
ss={tuple(r[k] for k in keyfields):r for r in sp};assert len(ss)==388
cells={};tempchecks=0
for r in a:
 k=tuple(r[k] for k in keyfields);assert k in ss and float(r["temp_mean.night"])==float(ss[k]["temp.mean"])
 assert r["guild"] in g1 and r["structure"] in c1 and r["height"] in l1
 kk=(*k,r["guild"]);assert kk not in cells;cells[kk]=count(r["mininter"]);tempchecks+=1
assert all((*k,g) in cells for k in ss for g in g1)
nights=collections.defaultdict(dict);types={}
for k in ss:
 plot,date,site,habitat,c,l=k
 if site in types:assert types[site]==habitat
 types[site]=habitat
 assert (c,l) not in nights[site,date];nights[site,date][c,l]=k
complete={k:v for k,v in nights.items() if set(v)==set((c,l) for c in c1 for l in l1)}
assert len(complete)==49 and len(types)==8
def makeA(nightly=False):
 d=collections.defaultdict(lambda:np.zeros(3,dtype=int))
 for (site,date),v in sorted(complete.items()):
  for g in g1:
   for c in c1:
    d[site,date if nightly else "pooled",g,c]+=np.array([cells[(*v[c,l],g)] for l in l1])
 rr=[{"site":s,"date":t,"group":g,"context":c,"counts":v.tolist(),"n":int(v.sum()),"type":types[s],"unit":t} for (s,t,g,c),v in sorted(d.items())]
 assert sum(r["n"] for r in rr)==sum(cells[(*k,g)] for v in complete.values() for k in v.values() for g in g1)
 return rr
A=makeA();An=makeA(True)
p=root/"b45"/"bat_activity_transects_EN.txt";q=root/"b45"/"analysis.R"
assert sha(p.read_bytes())=="b81b2dc89702947d9fed502f55855bef646bc3afd1ca09b7f0ead587a766aa3a" and sha(q.read_bytes())=="83686d7062d747caed3085f8f78137540f523cf2138a18a283021b7181dab231"
assert "zeros are kept, they are real" in q.read_text()
r=list(csv.DictReader(io.StringIO(p.read_text(encoding="utf-8-sig")),delimiter="\t"));assert len(r)==2436
keys=["study_site","survey_night","multicopter","habitat","transect_replicate"]
labels=sorted({x["species"] for x in r});g2=sorted({x["echolocation_group"] for x in r});c2=sorted({x["habitat"] for x in r});l2=["ground","104m"]
assert len(labels)==14 and len(g2)==len(c2)==3
mapping={s:{x["echolocation_group"] for x in r if x["species"]==s} for s in labels};assert all(len(g)==1 for g in mapping.values())
mapping={s:next(iter(g)) for s,g in mapping.items()}
sur=collections.defaultdict(dict)
for x in r:
 k=tuple(x[t] for t in keys);v=x["species"],x["recording_height"];assert v not in sur[k];sur[k][v]=count(x["bat_activity"])
assert len(sur)==87 and all(set(v)==set((s,l) for s in labels for l in l2) for v in sur.values())
B=[]
for k,v in sorted(sur.items()):
 for g in g2:
  y=[sum(v[s,l] for s in labels if mapping[s]==g) for l in l2]
  B.append({"site":k[0],"date":k[1],"unit":"|".join(k),"group":g,"context":k[3],"counts":y,"n":sum(y)})
assert np.array_equal(np.sum([x["counts"] for x in B],axis=0),[12921,1628])
assert len({x["site"] for x in B})==2 and len({x["date"] for x in B})==18
audit={"source_checks":tempchecks+len(r),"fits":0,"max_gradient":0.,"max_objective_difference":0.,"max_prediction_difference":0.,"max_CE_error":0.,"CE_checks":0,"leakage_checks":0}
models=["N","G","H","GH","I"]
def census(a):
 return {"rows":len(a),"sites":len({x["site"] for x in a}),"groups":sorted({x["group"] for x in a}),"total":sum(x["n"] for x in a),"by_group_context":{g:{c:np.sum([x["counts"] for x in a if x["group"]==g and x["context"]==c],axis=0).tolist() for c in sorted({x["context"] for x in a})} for g in sorted({x["group"] for x in a})}}
def weights(a,kind,count_weight=False):
 # A: site -> date(unit) -> group -> paired contexts; B: site -> date -> survey -> group.
 tree=collections.defaultdict(set);mass=collections.Counter();paths=[]
 for x in a:
  path=(x["site"],x["unit"],x["group"]) if kind=="A" else (x["site"],x["date"],x["unit"])
  paths.append(path)
  for i,v in enumerate(path):tree[path[:i]].add(v)
  mass[path]+=x["n"] if count_weight else 1
 w=np.array([(x["n"] if count_weight else 1)/math.prod(len(tree[p[:i]]) for i in range(len(p)))/mass[p] for x,p in zip(a,paths)])
 assert abs(w.sum()-1)<1e-12
 return w
def design(a,m,groups,contexts):
 G=helmert(len(groups),full=False).T*np.sqrt(len(groups));H=helmert(len(contexts),full=False).T*np.sqrt(len(contexts))
 assert np.allclose(G.mean(0),0) and np.allclose(G.T@G/len(groups),np.eye(len(groups)-1))
 assert np.allclose(H.mean(0),0) and np.allclose(H.T@H/len(contexts),np.eye(len(contexts)-1))
 X=[]
 for x in a:
  g=G[groups.index(x["group"])];h=H[contexts.index(x["context"])]
  X.append([1.]+(g.tolist() if m in ["G","GH","I"] else [])+(h.tolist() if m in ["H","GH","I"] else [])+(np.outer(g,h).ravel().tolist() if m=="I" else []))
 return np.array(X)
def fit(tr,te,m,groups,contexts,pen,ct,kind):
 X=design(tr,m,groups,contexts);T=design(te,m,groups,contexts);w=weights(tr,kind,ct)
 y=np.array([x["counts"] for x in tr],float);y/=y.sum(1)[:,None]
 yt=np.array([x["counts"] for x in te],float);yt/=yt.sum(1)[:,None]
 shape=(X.shape[1],y.shape[1]-1);reg=np.full(shape,pen);reg[0]=0
 assert np.all((w@y)>0),"empty training height"
 def logits(b,X):return np.c_[np.zeros(len(X)),X@b.reshape(shape)]
 def fg(b):
  M=b.reshape(shape);z=logits(b,X);logp=z-logsumexp(z,axis=1)[:,None];p=np.exp(logp)
  return float(-w@np.sum(y*logp,axis=1)+.5*np.sum(reg*M*M)),(X.T@(w[:,None]*(p[:,1:]-y[:,1:]))+reg*M).ravel()
 b0=np.zeros(shape);p=w@y;b0[0]=np.log(p[1:]/p[0]);b0=b0.ravel()
 a=minimize(fg,b0,jac=True,method="BFGS",options={"gtol":1e-9,"maxiter":1000})
 b=minimize(fg,b0,jac=True,method="L-BFGS-B",options={"gtol":1e-10,"ftol":1e-15,"maxiter":1500})
 fa,ga=fg(a.x);fb,gb=fg(b.x);err=max(float(np.max(abs(ga))),float(np.max(abs(gb))))
 assert err<1e-6 and abs(fa-fb)<1e-8,(m,err,fa-fb)
 z=logits(a.x,T);zz=logits(b.x,T);lp=z-logsumexp(z,axis=1)[:,None];lp2=zz-logsumexp(zz,axis=1)[:,None]
 pe=float(np.max(abs(np.exp(lp)-np.exp(lp2))));assert pe<1e-4
 loss=-np.sum(yt*lp,axis=1)
 direct=np.array([math.log(sum(math.exp(float(v)-max(row)) for v in row))+max(row)-sum(float(p)*float(v) for p,v in zip(yy,row)) for row,yy in zip(z,yt)])
 le=float(np.max(abs(direct-loss)));assert le<1e-10
 audit["fits"]+=1;audit["max_gradient"]=max(audit["max_gradient"],err);audit["max_objective_difference"]=max(audit["max_objective_difference"],abs(fa-fb));audit["max_prediction_difference"]=max(audit["max_prediction_difference"],pe);audit["max_CE_error"]=max(audit["max_CE_error"],le);audit["CE_checks"]+=len(loss)
 return loss
def support(a,cut,kind,omit):
 b=[x for x in a if x["n"]>=cut and x["site"] not in omit]
 if kind=="A":
  d=collections.defaultdict(set)
  for x in b:d[x["site"],x["unit"],x["group"]].add(x["context"])
  b=[x for x in b if d[x["site"],x["unit"],x["group"]]==set(c1)]
 return b
def score(a,groups,contexts,kind,hold,cut=1,pen=.05,ct=False,omit=()):
 aa=support(a,cut,kind,omit);scored=[];folds=[];excluded=0
 for k in sorted({x[hold] for x in aa}):
  tr=[x for x in aa if x[hold]!=k];tt=[x for x in aa if x[hold]==k]
  assert not set(x[hold] for x in tr)&set(x[hold] for x in tt);audit["leakage_checks"]+=1
  if kind=="A":
   donors=collections.defaultdict(set)
   for x in tr:donors[x["group"]].add(x["site"])
   te=[x for x in tt if len(donors[x["group"]])>=2]
  else:
   donor={(x["group"],x["context"]) for x in tr}
   te=[x for x in tt if (x["group"],x["context"]) in donor]
  excluded+=len(tt)-len(te)
  if not tr or not te:continue
  pred={m:fit(tr,te,m,groups,contexts,pen,ct,kind) for m in models}
  scored.extend({**x,**{m:float(pred[m][i]) for m in models}} for i,x in enumerate(te))
  folds.append({"held":k,"train":len(tr),"test":len(te),"excluded":len(tt)-len(te)})
 if len({x["site"] for x in scored})<(5 if kind=="A" else 2) or len({x["group"] for x in scored})<2:
  return {"gate":"support_stop","input":census(aa),"scored":census(scored),"excluded":excluded,"folds":folds},scored
 # Pooled scores weighted by sites then design hierarchy, including date-held secondary.
 def agg(d):
  w=weights(d,kind,ct);return {m:float(w@np.array([x[m] for x in d])) for m in models}
 means=agg(scored);per={s:agg([x for x in scored if x["site"]==s]) for s in sorted({x["site"] for x in scored})}
 pergroup={g:agg([x for x in scored if x["group"]==g]) for g in sorted({x["group"] for x in scored})}
 percontext={c:agg([x for x in scored if x["context"]==c]) for c in sorted({x["context"] for x in scored})}
 gains={a+"_"+b:{"mean":means[a]-means[b],"positive_sites":sum(v[a]>v[b] for v in per.values()),"sites":len(per),"by_site":{k:v[a]-v[b] for k,v in per.items()}} for a,b in [("N","G"),("G","GH"),("GH","I"),("H","GH")]}
 return {"gate":"eligible","input":census(aa),"scored":census(scored),"excluded":excluded,"folds":folds,"means":means,"per_site":per,"per_group":pergroup,"per_context":percontext,"gains":gains},scored
settings=[("primary",1,.05,False),("min5",5,.05,False),("min10",10,.05,False),("ridge01",1,.01,False),("ridge20",1,.2,False),("count_weight",1,.05,True)]
report={"source":{"A":{"sessions":388,"guild_rows":1164,"matched_plot_nights":49,"matched_sessions":294,"plots":8,"dates":72,"groups":g1,"contexts":c1,"heights":l1,"full_guild_activity":sum(cells.values()),"matched_guild_activity":sum(x["n"] for x in A),"raw_matched":census(A)},"B":{"label_rows":2436,"paired_surveys":87,"dates":18,"sites":2,"groups":g2,"contexts":c2,"heights":l2,"raw":census(B)}},"settings":{}}
allscored=[]
for name,base,gs,cs,kind in [("A",A,g1,c1,"A"),("B",B,g2,c2,"B")]:
 ans={}
 for s,cut,pen,ct in settings:
  v,rr=score(base,gs,cs,kind,"site",cut,pen,ct);ans[s]=v;allscored.extend({"campaign":name,"setting":s,**x} for x in rr)
 if name=="A":
  extras=[("omit_E1",A,"site",("E1",)),("matched_night",An,"site",()),("held_forest_type",A,"type",())]
 else:extras=[("held_date",B,"date",())]
 for s,bb,hold,omit in extras:
  v,rr=score(bb,gs,cs,kind,hold,omit=omit);ans[s]=v;allscored.extend({"campaign":name,"setting":s,**x} for x in rr)
 report["settings"][name]=ans
 for s,v in ans.items():print("B50_SETTING",name,s,json.dumps({k:v.get(k) for k in ["gate","scored","means","gains"]}),flush=True)
report["screens"]={}
for name,ans in report["settings"].items():
 main=[v for k,v in ans.items() if k not in ("held_date","held_forest_type") and v["gate"]=="eligible"]
 report["screens"][name]={k:bool(ans["primary"]["gate"]=="eligible" and ans["primary"]["gains"][k]["mean"]>=.01 and ans["primary"]["gains"][k]["positive_sites"]/ans["primary"]["gains"][k]["sites"]>=.75 and all(v["gains"][k]["mean"]>0 for v in main)) for k in ["N_G","G_GH","GH_I"]}
report["audit"]=audit
report["limits"]="Previously used independent campaigns, different author-defined groups and contexts. No cross-campaign parameter transfer, PAVD, actual exposure, biological abundance or altitude calibration. Positive-total conditional activity allocation only."
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False));(out/"scored_rows.json").write_text(json.dumps(allscored,allow_nan=False))
print("B50_RESULT",json.dumps(report,allow_nan=False),flush=True)
