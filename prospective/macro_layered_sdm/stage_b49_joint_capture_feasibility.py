import sys,pathlib,hashlib,csv,collections,re,math,json,itertools
import numpy as np
from scipy.optimize import linprog
from scipy.special import logit
from scipy.stats import beta,binom
from scipy.sparse import coo_matrix
root=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
pins={"inventory.csv":"e5a8e8e7ca22604c4d9805e2ab46a0655d397d3d","salto.csv":"a95e516c7bb4d636f90badce91aab150e71ffb05","southern.csv":"2bea0e78993fc2fefaf269cb7d14d02663ec6e2f"}
for n,h in pins.items():
 b=(root/n).read_bytes();assert hashlib.sha1(("blob "+str(len(b))+"\0").encode()+b).hexdigest()==h,n
def read(n):
 with (root/n).open(newline="",encoding="utf-8-sig") as f:return list(csv.DictReader(f))
def key(x):return re.sub(r"[\s_]+","_",str(x).strip().lower())
def count(x):
 try:
  v=float(x);return int(v) if math.isfinite(v) and v>=0 and v.is_integer() else None
 except (ValueError,TypeError):return None
raw=[];ex=collections.Counter()
def add(forest,panel,sp,lo,hi,er,source):
 assert lo is not None and hi is not None and lo>=0 and hi>=0
 raw.append({"landscape":forest,"panel":panel,"species":sp,"low":lo,"high":hi,"n":lo+hi,"effort_ratio":er,"source":source})
for r in read("inventory.csv"):
 if r["method"]!="capture":continue
 f=r["forest"];s=key(r["species"]);ss=key(r["source_species"])
 if f in ["SaltoMorato","Paranapiacaba","PedrasGrandes"]:ex["replacement_or_noncontemporaneous"]+=1;continue
 if s!=ss or not re.fullmatch(r"[a-z]+_[a-z]+",s):ex["nonexact_or_nonbinomial"]+=1;continue
 lo,hi,nn=map(count,[r["low"],r["high"],r["records"]])
 if lo is None or hi is None or nn!=lo+hi:ex["noninteger_or_total_mismatch"]+=1;continue
 er=float(r["effort_ratio"]);assert math.isfinite(er) and er>0
 add(f,f+"|"+r["condition"],s,lo,hi,er,r["source"])
for n,forest in [("salto.csv","SaltoMorato"),("southern.csv","Paranapiacaba")]:
 rr=[r for r in read(n) if n=="salto.csv" or r["forest"]==forest]
 assert sum(sum(count(r[x]) for x in ["low","middle","high"]) for r in rr)==(1200 if forest=="SaltoMorato" else 117)
 for r in rr:
  s=key(r["species"]);assert re.fullmatch(r"[a-z]+_[a-z]+",s)
  add(forest,forest+"|pooled",s,count(r["low"]),count(r["middle"])+count(r["high"]),2.,n)
assert len({(r["panel"],r["species"]) for r in raw})==len(raw)
historical={"sturnira_lilium","artibeus_jamaicensis","platyrrhinus_helleri","uroderma_bilobatum","tonatia_saurophila","artibeus_gnomus"}
audit={"checks":0,"max_graph_lp_logK_difference":0.,"max_CP_tail_error":0.,"max_constraint_violation":0.}
def census(a):
 return {"rows":len(a),"species":len({r["species"] for r in a}),"panels":len({r["panel"] for r in a}),"landscapes":len({r["landscape"] for r in a}),"low":sum(r["low"] for r in a),"high":sum(r["high"] for r in a)}
def support(cut=5,positive=False,omit=(),old=False,equal=False):
 a=[r for r in raw if r["n"]>=cut and (not positive or min(r["low"],r["high"])>0) and r["landscape"] not in omit and (not old or r["species"] not in historical) and (not equal or abs(r["effort_ratio"]-1)<1e-8)]
 first=census(a)
 while True:
  g=collections.defaultdict(set);h=collections.Counter()
  for r in a:g[r["species"]].add(r["landscape"]);h[r["panel"]]+=1
  b=[r for r in a if len(g[r["species"]])>=2 and h[r["panel"]]>=2]
  if len(b)==len(a):break
  a=b
 return sorted(a,key=lambda r:(r["panel"],r["species"])),first
def make_graph(a):
 names=sorted({"S:"+r["species"] for r in a}|{"P:"+r["panel"] for r in a})
 ix={s:i for i,s in enumerate(names)};pairs=[(ix["S:"+r["species"]],ix["P:"+r["panel"]]) for r in a]
 parent=list(range(len(names)))
 def find(i):
  while parent[i]!=i:i=parent[i]
  return i
 for s,p in pairs:parent[find(s)]=find(p)
 cc=len({find(i) for i in range(len(names))})
 return names,pairs,cc,len(pairs)-len(names)+cc
def intervals(a,mode,pc):
 if mode=="point":
  v=np.array([math.log((r["high"]+pc)/(r["low"]+pc)) for r in a]);return v,v.copy()
 al=.05/(len(a) if mode=="bonferroni95" else 1)
 L=[];U=[]
 for r in a:
  k,n=r["high"],r["n"]
  l=0. if k==0 else float(beta.ppf(al/2,k,n-k+1))
  u=1. if k==n else float(beta.ppf(1-al/2,k+1,n-k))
  assert l<=k/n<=u
  err=max(0. if k==0 else abs(binom.sf(k-1,n,l)-al/2),0. if k==n else abs(binom.cdf(k,n,u)-al/2))
  audit["max_CP_tail_error"]=max(audit["max_CP_tail_error"],float(err));assert err<1e-9
  audit["checks"]+=1
  L.append(float(logit(l)));U.append(float(logit(u)))
 return np.array(L),np.array(U)
def pair_bound(a,L,U,distinct):
 by=collections.defaultdict(list)
 for i,r in enumerate(a):by[r["panel"]].append(i)
 pp=collections.defaultdict(list)
 for p,ii in by.items():
  for i,j in itertools.combinations(ii,2):
   if a[i]["species"]>a[j]["species"]:i,j=j,i
   pp[a[i]["species"],a[j]["species"]].append((a[i]["landscape"],L[i]-U[j],U[i]-L[j],p))
 best=0.;n=0;example=None
 for k,vs in pp.items():
  used=False
  for x,y in itertools.combinations(vs,2):
   if distinct and x[0]==y[0]:continue
   used=True
   v=max(0.,float(x[1]-y[2]),float(y[1]-x[2]))/4
   if v>best:best=v;example={"species":list(k),"panels":[x[3],y[3]],"logK":v}
  n+=used
 return {"recurrent_pairs":n,"logK":best,"K":math.exp(best),"witness":example}
def solve(a,L,U,detail=False):
 names,pairs,cc,rank=make_graph(a);d=len(names)
 # Node values x_s=species log odds, x_p=-panel offset.
 # Difference constraints x_v<=x_u+c+t for every finite endpoint.
 edges=[]
 for i,(s,p) in enumerate(pairs):
  if math.isfinite(U[i]):edges.append((p,s,float(U[i]),i,"upper"))
  if math.isfinite(L[i]):edges.append((s,p,float(-L[i]),i,"lower"))
 I=[];J=[];V=[];b=[]
 for i,(u,v,c,ri,side) in enumerate(edges):
  I.extend([i,i,i]);J.extend([v,u,d]);V.extend([1.,-1.,-1.]);b.append(c)
 A=coo_matrix((V,(I,J)),shape=(len(edges),d+1)).tocsr()
 obj=np.zeros(d+1);obj[-1]=1
 opt=linprog(obj,A_ub=A,b_ub=b,bounds=[(None,None)]*d+[(0,None)],method="highs")
 assert opt.success,opt.message
 t=max(0.,float(opt.x[-1]));viol=max(0.,float(np.max(A@opt.x-np.array(b)))) if edges else 0.
 assert viol<1e-7;audit["max_constraint_violation"]=max(audit["max_constraint_violation"],viol)
 # Independent negative-cycle test with a super-source of distance zero.
 def feasible(t0,witness=False):
  dd=np.zeros(d);prev=np.full(d,-1,int);last=-1
  for _ in range(d):
   last=-1
   for j,(u,v,c,ri,side) in enumerate(edges):
    x=dd[u]+c+t0
    if x<dd[v]-1e-11:dd[v]=x;prev[v]=j;last=v
   if last<0:return True,None
  if not witness:return False,None
  v=last
  for _ in range(d):
   assert prev[v]>=0;v=edges[prev[v]][0]
  start=v;cycle=[]
  while True:
   j=int(prev[v]);assert j>=0
   cycle.append(j);v=edges[j][0]
   if v==start:break
   assert len(cycle)<=d
  ec=[edges[j] for j in reversed(cycle)]
  assert all(ec[i][1]==ec[(i+1)%len(ec)][0] for i in range(len(ec)))
  s=sum(e[2] for e in ec);assert s+len(ec)*t0<1e-8
  return False,{"edges":[{"from":names[u],"to":names[v],"constant":c,"row":ri,"side":side} for u,v,c,ri,side in ec],"cycle_bound_logK":-s/len(ec),"cycle_sum_at_test":s+len(ec)*t0}
 if feasible(0)[0]:g=0.
 else:
  l=0.;u=max(1.,t+1.)
  assert feasible(u)[0]
  for _ in range(45):
   m=(l+u)/2
   if feasible(m)[0]:u=m
   else:l=m
  g=(l+u)/2
 err=abs(g-t);assert err<1e-7,(t,g)
 audit["max_graph_lp_logK_difference"]=max(audit["max_graph_lp_logK_difference"],err)
 p=pair_bound(a,L,U,False);pd=pair_bound(a,L,U,True)
 assert pd["logK"]<=p["logK"]+1e-10 and p["logK"]<=t+1e-7
 wit=None
 if t>1e-6:
  ok,wit=feasible(t-1e-6,True);assert not ok
  assert wit["cycle_bound_logK"]<=t+1e-7 and wit["cycle_bound_logK"]>=t-1.1e-6
 res={"components":cc,"cycle_rank":rank,"logK":t,"K":math.exp(t),"graph_logK":g,"pairwise":p,"pairwise_distinct_landscapes":pd,"feasible":{str(k):bool(t<=math.log(k)+1e-9) for k in [1,1.25,1.5,2,3,4]},"cycle_witness":wit}
 if detail:
  fits=np.array([opt.x[s]-opt.x[p] for s,p in pairs])
  residual=np.maximum(np.maximum(L-fits,fits-U),0)
  assert max(residual)<=t+1e-7
  res["one_LP_solution_panel_residuals"]={p:float(max(residual[i] for i,r in enumerate(a) if r["panel"]==p)) for p in sorted({r["panel"] for r in a})}
  res["one_LP_solution_rows"]=[{**r,"fitted":float(fits[i]),"distance_to_observed_interval":float(residual[i]),"lower_logit":float(L[i]) if math.isfinite(L[i]) else None,"upper_logit":float(U[i]) if math.isfinite(U[i]) else None} for i,r in enumerate(a)]
 audit["checks"]+=5
 return res
settings=[("primary",{},.5),("min10",{"cut":10},.5),("min20",{"cut":20},.5),("pc025",{},.25),("pc1",{},1.),("raw_positive",{"positive":True},0.),("historical_excluded",{"old":True},.5),("equal_nominal_effort",{"equal":True},.5),("omit_gap_mixed",{"omit":("Makiling","Paracou")},.5)]
report={"source":{"pins":pins,"raw":census(raw),"excluded_before_support":dict(ex),"scope":"Archived exact inventory subset, not full B24; excludes Silva and B6 added local package counts"},"settings":{},"omit_landscape":{}}
primary=None
for name,opts,pc in settings:
 a,before=support(**opts);r={"before_recurrence":before,"support":census(a)}
 if not a:r["gate"]="empty";report["settings"][name]=r;continue
 _,_,_,rank=make_graph(a)
 if rank<=0:r["gate"]="no_cycle";report["settings"][name]=r;continue
 for mode in ["point","row95","bonferroni95"]:
  L,U=intervals(a,mode,pc);r[mode]=solve(a,L,U,detail=(name=="primary"))
 r["gate"]="eligible";report["settings"][name]=r
 if name=="primary":primary=a
 print("B49_SETTING",name,json.dumps({"support":r["support"],"point":r["point"]["K"],"row95":r["row95"]["K"],"bonferroni95":r["bonferroni95"]["K"],"cycle_rank":rank}),flush=True)
if primary:
 for f in sorted({r["landscape"] for r in primary}):
  a,_=support(omit=(f,))
  if not a or make_graph(a)[3]<=0:report["omit_landscape"][f]={"gate":"no_cycle"};continue
  L,U=intervals(a,"point",.5);r=solve(a,L,U);report["omit_landscape"][f]={"support":census(a),"K":r["K"],"pair_K":r["pairwise"]["K"],"cycle_rank":r["cycle_rank"]}
report["audit"]=audit
report["limits"]="Joint feasibility of fixed nominal capture log odds contrasts under hypothetical row distortion; not actual detection calibration or proof of niche plasticity. CP assumptions are idealized, not verified independent captures."
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
compact={**report,"settings":{k:{**v,**{m:{a:b for a,b in v[m].items() if a!="one_LP_solution_rows"} for m in ["point","row95","bonferroni95"] if m in v}} for k,v in report["settings"].items()}}
print("B49_RESULT",json.dumps(compact,allow_nan=False),flush=True)
