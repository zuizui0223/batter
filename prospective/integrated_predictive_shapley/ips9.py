"""IPS9: conditional resource-layer opportunity bounds; no ecological fit."""
import base64, csv, gzip, hashlib, io, itertools, json, math
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np

PINS={
 "H.csv":"a6ea90ea7cad52eb83c233bbd9b41220f2217b1f",
 "species.csv":"be1dbca89036a6d97804355fe274052a72928824",
 "parents.csv":"2f30a2b834d62ff4ae92b66b7622a79f38bcf6fe",
 "summary.json":"e7fccbef9d4437509372a233d0ac8d29c1014668",
 "env.gz":"97d0133b82bccb891dcffe4468f83765b949e7d3",
 "input.b64":"2ba5af4fc7c691174d872001e57234e5bc9d19da"
}
ROOT=Path("ips9_inputs")
OUT=Path("ips9_output")
OUT.mkdir(exist_ok=True)
TOL=1e-10
def read(name):
 b=(ROOT/name).read_bytes()
 assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()==PINS[name],name
 return b
def csvrows(b):
 return list(csv.DictReader(io.StringIO(b.decode())))
def group(rows,key):
 out=defaultdict(list)
 for r in rows: out[key(r)].append(r)
 return out
def sigmoid(x):
 return 1/(1+np.exp(-x))
def logit(x):
 return math.log(x/(1-x))
def average(a):
 return float(np.mean(a)) if len(a) else None

# A common resource label has the same unknown allocation in both diets.
# For the largest difference set A-only labels to b, B-only to a, and optimize
# their common shared-label mean u. Symmetry gives the negative lower bound.
bound_audit={"distinct":0,"dense_grid_checks":0,"random_feasible_checks":0,
             "max_grid_minus_exact":0.,"max_exact_minus_grid":0.,
             "max_random_minus_exact":0.,"identity_checks":0}
rng=np.random.default_rng(81709)
@lru_cache(None)
def bound(nA,nB,k,a):
 assert nA>0 and nB>0 and 0<=k<=min(nA,nB) and 0<a<=.5
 b=1-a
 upper=2*logit(b)
 c=k/nA; d=k/nB
 oa=(1-c)*b; ob=(1-d)*a
 def f(u):
  ma=c*u+oa; mb=d*u+ob
  return np.log(ma/(1-ma))-np.log(mb/(1-mb))
 # derivative numerator c*mB*(1-mB)-d*mA*(1-mA)
 coeff=np.array([c*d*(c-d),2*c*d*(oa-ob),
                 c*ob*(1-ob)-d*oa*(1-oa)])
 cand=[a,b]
 nz=np.flatnonzero(np.abs(coeff)>1e-14)
 if len(nz):
  for r in np.roots(coeff[nz[0]:]):
   if abs(r.imag)<1e-9 and a<=r.real<=b:
    cand.append(float(r.real))
 exact=max(0.,max(float(f(x)) for x in cand))
 assert exact<=upper+1e-8
 if k==0:
  assert abs(exact-upper)<1e-8
  bound_audit["identity_checks"]+=1
 if nA==nB==k or a==.5:
  assert exact<1e-8
  bound_audit["identity_checks"]+=1
 grid=np.linspace(a,b,1001)
 g=float(np.max(f(grid)))
 assert g<=exact+1e-8
 bound_audit["distinct"]+=1
 bound_audit["dense_grid_checks"]+=len(grid)
 bound_audit["max_grid_minus_exact"]=max(bound_audit["max_grid_minus_exact"],g-exact)
 bound_audit["max_exact_minus_grid"]=max(bound_audit["max_exact_minus_grid"],exact-g)
 u,v,w=rng.uniform(a,b,size=(3,32))
 ma=c*u+(1-c)*v; mb=d*u+(1-d)*w
 gap=np.abs(np.log(ma/(1-ma))-np.log(mb/(1-mb)))
 e=float(np.max(gap))-exact
 assert e<=1e-8
 bound_audit["random_feasible_checks"]+=len(gap)
 bound_audit["max_random_minus_exact"]=max(bound_audit["max_random_minus_exact"],e)
 return exact

def main():
 H=csvrows(read("H.csv")); S=csvrows(read("species.csv"))
 PM={int(r["parent"]):r for r in csvrows(read("parents.csv"))}
 summ=json.loads(read("summary.json"))
 raw=gzip.decompress(base64.b64decode(read("input.b64")))
 assert hashlib.sha256(raw).hexdigest()=="22f9d5a1b53bb8338198421a2f6d1b5071759f2a649c75e411ba467a57350541"
 D=json.loads(raw)
 M={r["species"]:r for r in S}
 parents=group(H,lambda r:int(r["parent"]))
 assert len(H)==10563 and len({(r["parent"],r["species"]) for r in H})==len(H)
 assert all(r["species"] in M and 0<float(r["H"])<=1 for r in H)
 AP=dict(D["parents"]); areas=D["areas"]; plants=D["plants"]
 assert len(AP)==491 and len(plants)==176 and all((p[1]&p[2])==p[1] for p in plants)
 hull=np.array(summ["hull"])
 def inside(r):
  p=np.array([float(r["canopy"]),float(r["profile"])])
  diff=np.roll(hull,-1,axis=0)-hull
  v=p-hull
  return np.all(diff[:,0]*v[:,1]-diff[:,1]*v[:,0]>=-1e-8)
 E=csvrows(gzip.decompress(read("env.gz")))
 cells=[r for r in E if inside(r) and int(r["parent_row"])*360+int(r["parent_col"]) in parents and len(parents[int(r["parent_row"])*360+int(r["parent_col"])])>=2]
 bp=group(cells,lambda r:int(r["parent_row"])*360+int(r["parent_col"]))
 assert len(cells)==18639 and len(bp)==491
 assert len({(r["row"],r["col"]) for r in cells})==len(cells)
 env=summ["refEnvironment"]
 def eta(rows,sp):
  p=np.array([(float(r["canopy"])-env["canopy"]["mean"])/env["canopy"]["sd"] for r in rows])
  v=np.array([(float(r["profile"])-env["profile"]["mean"])/env["profile"]["sd"] for r in rows])
  a=np.array([float(M[s]["alpha"]) for s in sp])
  bc=np.array([sum(float(M[s][k+"_canopy"]) for k in ["ARreported","PFreported","plant"]) for s in sp])
  bv=np.array([sum(float(M[s][k+"_profile"]) for k in ["ARreported","PFreported","plant"]) for s in sp])
  return a[None,:]+p[:,None]*bc[None,:]+v[:,None]*bv[None,:]
 replay=0.; inc=0; ref_replay=0.
 for p,rows in bp.items():
  h=parents[p]; m=PM[p]
  assert len(h)==int(m["n"]) and len(rows)==int(m["fine_cells"])
  sp=[r["species"] for r in h]
  hh=np.array([float(r["H"]) for r in h])
  z=eta(rows,sp)
  upper=float(np.mean(sigmoid(z)@hh/hh.sum()))
  replay=max(replay,abs(upper-float(m["upper_mass"])))
  ref_replay=max(ref_replay,max(abs(float(sigmoid(float(M[s]["alpha"])))-float(M[s]["q_ref"])) for s in sp))
  inc+=len(rows)*len(h)
 assert inc==412987 and replay<1e-9 and ref_replay<1e-9
 all_rows=[]; roster={}; audit={"monotonicity_checks":0,"uniform_identity_checks":0,"bound_order_checks":0}
 a_values=[.5,.25,.1,.01]; k_values=[1.,1.5,2.]
 primary_parents=None
 for arm,refs,current,fixed in [("native",1,False,False),("native_fixed_q",1,False,True),("current",1,True,False),("native_two_refs",2,False,False)]:
  diet={}
  for s,orig,matched,fs in D["species"]:
   if s in M and float(M[s]["plant_fraction"])>=.5 and orig and matched/orig+1e-12>=.8:
    ff={f for f,n in fs if n>=refs}
    if len(ff)>=3: diet[s]=ff
  attr={"unmatched_area":0,"low_species":0,"no_shared_food":0,"restricted_parent":0,
        "no_pair_after_empty_food":0,"pairs_excluded_empty_food":0}
  allowed=set()
  for p,rows in bp.items():
   ar=AP[p]
   if ar<0: attr["unmatched_area"]+=1;continue
   h=[r for r in parents[p] if r["species"] in diet]
   if len(h)<5: attr["low_species"]+=1;continue
   sp=[r["species"] for r in h]
   bit=1<<ar
   food=[{f for f in diet[s] if plants[f][2 if current else 1]&bit} for s in sp]
   shared_any=any(food[i]&food[j] for i,j in itertools.combinations(range(len(sp)),2))
   if not shared_any: attr["no_shared_food"]+=1;continue
   if primary_parents is not None and arm in ["current","native_fixed_q"] and p not in primary_parents:
    attr["restricted_parent"]+=1;continue
   pairs=list(itertools.combinations(range(len(sp)),2))
   good=[(i,j) for i,j in pairs if food[i] and food[j]]
   attr["pairs_excluded_empty_food"]+=(len(pairs)-len(good))*len(rows)
   if not good: attr["no_pair_after_empty_food"]+=1;continue
   allowed.add(p)
   z=eta(rows,sp)
   if fixed: z=np.broadcast_to(np.array([float(M[s]["alpha"]) for s in sp]),z.shape)
   ii=np.array([i for i,j in good]);jj=np.array([j for i,j in good])
   gap=np.abs(z[:,ii]-z[:,jj])
   lengths=[(len(food[i]),len(food[j]),len(food[i]&food[j])) for i,j in good]
   shared=np.array([k>0 for n,m,k in lengths])
   identical=np.array([n==m==k for n,m,k in lengths])
   present=np.array([bool(f) for f in food])
   previous_a={}; previous_k={}
   for a in a_values:
    bounds=np.array([bound(n,m,k,a) for n,m,k in lengths])
    unbound=2*logit(1-a)
    assert np.all(bounds<=unbound+1e-8)
    audit["bound_order_checks"]+=len(bounds)
    for k in k_values:
     sensing=2*math.log(k)
     robust=gap>bounds[None,:]+sensing+TOL
     uncoupled=gap>unbound+sensing+TOL
     assert np.all(~uncoupled|robust)
     if k in previous_a:
      assert np.all(~robust|previous_a[k])
      audit["monotonicity_checks"]+=robust.size
     if a in previous_k:
      assert np.all(~robust|previous_k[a])
      audit["monotonicity_checks"]+=robust.size
     previous_a[k]=robust.copy()
     previous_k[a]=robust.copy()
     if a==.5 and k==1:
      assert np.array_equal(robust,gap>TOL) and np.array_equal(robust,uncoupled)
      audit["uniform_identity_checks"]+=robust.size
     lower=sigmoid(z[:,present]+logit(a)-math.log(k))
     upper=sigmoid(z[:,present]+logit(1-a)+math.log(k))
     assert np.all(lower<=upper+1e-12)
     def mr(mask):
      return float(robust[:,mask].mean()) if mask.any() else None
     record={"arm":arm,"a":a,"k":k,"parent":p,"area":areas[ar],
       "lat":float(PM[p]["lat"]),"lon":float(PM[p]["lon"]),"cells":len(rows),
       "mapped_bats":len(sp),"nonempty_food_bats":int(present.sum()),"pairs_per_cell":len(good),
       "pair_cells":int(gap.size),"robust_pair_cells":int(robust.sum()),
       "ambiguous_pair_cells":int(gap.size-robust.sum()),
       "shared_pair_cells":int(shared.sum())*len(rows),"identical_pair_cells":int(identical.sum())*len(rows),
       "robust":float(robust.mean()),"uncoupled":float(uncoupled.mean()),
       "shared_robust":mr(shared),"disjoint_robust":mr(~shared),
       "identical_robust":mr(identical),
       "shared_fraction":float(shared.mean()),"mean_coupled_bound":float(bounds.mean()),
       "mean_gap":float(gap.mean()),"marginal_interval_width":float((upper-lower).mean()),
       "marginal_lower":float(lower.mean()),"marginal_upper":float(upper.mean())}
     all_rows.append(record)
  if arm=="native":
   primary_parents=allowed.copy()
   assert len(diet)==9 and len(allowed)==475 and sum(len(bp[p]) for p in allowed)==18337 and len({AP[p] for p in allowed})==12
  if arm in ["current","native_fixed_q"]: assert allowed==primary_parents
  roster[arm]={"species":sorted(diet),"parents":len(allowed),"cells":sum(len(bp[p]) for p in allowed),
    "areas":len({AP[p] for p in allowed}),"attrition":attr}
 # Group by parent then area; distinct scenarios reuse observations.
 metrics=["robust","uncoupled","shared_robust","disjoint_robust","identical_robust","shared_fraction",
          "mean_coupled_bound","mean_gap","marginal_interval_width","marginal_lower","marginal_upper"]
 def summarize(g):
  by=group(g,lambda r:r["area"])
  def m(k,rows): return average([r[k] for r in rows if r[k] is not None])
  mean={k:m(k,g) for k in metrics}
  area_equal={k:average([v for q in by.values() if (v:=m(k,q)) is not None]) for k in metrics}
  counts={k:sum(r[k] for r in g) for k in ["cells","pair_cells","robust_pair_cells","ambiguous_pair_cells","shared_pair_cells","identical_pair_cells"]}
  assert counts["pair_cells"]==counts["robust_pair_cells"]+counts["ambiguous_pair_cells"]
  return {"parents":len(g),"areas":len(by),**counts,"mean":mean,"equal_area":area_equal,
   "parents_with_shared":sum(r["shared_robust"] is not None for r in g),
   "parents_with_disjoint":sum(r["disjoint_robust"] is not None for r in g),
   "parents_with_identical":sum(r["identical_robust"] is not None for r in g),
   "parent_robust_quantiles":[float(x) for x in np.quantile([r["robust"] for r in g],[0,.25,.5,.75,1])]}
 results={}
 for (arm,a,k),g in group(all_rows,lambda r:(r["arm"],r["a"],r["k"])).items():
  v=summarize(g)
  if a==.25 and k==1:
   v["by_area"]={ar:{"parents":len(q),"cells":sum(r["cells"] for r in q),"robust":average([r["robust"] for r in q]),"uncoupled":average([r["uncoupled"] for r in q])} for ar,q in group(g,lambda r:r["area"]).items()}
  results[f"{arm}|{a}|{k}"]=v
 with (OUT/"parent_bounds.csv").open("w",newline="") as f:
  w=csv.DictWriter(f,fieldnames=list(all_rows[0]));w.writeheader();w.writerows(all_rows)
 report={"protocol":"6f3c667ab6d31e8d6e1bd365619a20081525da6b","status":"CONDITIONAL_SCENARIO_COMPLETE","source_pins":PINS,
  "source_replay":{"parents":len(bp),"fine_cells":len(cells),"incidences":inc,"upper_mass_error":replay,"q_ref_error":ref_replay},
  "roster":roster,"audit":{**bound_audit,**audit},"parent_scenario_rows":len(all_rows),"scenarios":results,
  "scope":"No fit; resource height and sensory modifiers are hypothetical; archived q is modeled capture propensity, not independent measured access."}
 (OUT/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
 print("IPS9_REPORT="+json.dumps(report,separators=(",",":"),allow_nan=False),flush=True)

if __name__=="__main__":
 main()
