"""Fixed wing-only guild gradient and independent-clade support audit. No acoustic outcomes."""
import collections as C
import hashlib,io,json,os,re,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from Bio import Phylo
from docx import Document
from scipy.linalg import cholesky,solve_triangular
from scipy.stats import t

OUT=Path("wing_guild_lineage_result.json")
CONTRACT="9eb108e6132c0c2199c497ea9b3b24b635f1bfa2"
PINS={
15463069010:("ec369e6aaaf4b6a75edf79ecab6e87018eed0ecd4f49ba981f5bdc0b2b725029","rspb20181222_si_002.docx","55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae"),
15069663941:("fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b"),
15438654466:("f89ed6e8ffad938109cf938d6babb3a76213f83d6fa89450b66a5c748a32bd3b","macro_fd_v55b_phylo.npz","d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69")}
CODES={"NG":0,"NF":0,"EA":1,"ET":1,"OA":2}
TRAITS=["AR","WL_N_m2"]
INDICES=[25+50*k for k in range(20)]
def sha(b):return hashlib.sha256(b).hexdigest()
def norm(s):return re.sub(r"\s+","_",str(s).strip().lower())
def save(o):
 OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
 print("WING_GUILD",o["status"],flush=True)
def artifact(i):
 h,name,mh=PINS[i]
 u=f"https://api.github.com/repos/zuizui0223/batter/actions/artifacts/{i}/zip"
 with requests.get(u,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
  r.raise_for_status();b=bytearray()
  for x in r.iter_content(65536):
   b.extend(x);assert len(b)<3*1024**2
 assert sha(b)==h
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  assert z.testzip() is None
  n=[x for x in z.namelist() if Path(x).name==name];assert len(n)==1
  raw=z.read(n[0]);assert sha(raw)==mh
 return raw
def labels(raw):
 d=Document(io.BytesIO(raw));assert len(d.tables)==1 and len(d.tables[0].rows)==185
 table=d.tables[0];assert [c.text.strip() for c in table.rows[0].cells][:5]==["Genus","species","Dataset","Guild","R"]
 rows=[];family=None;n=0
 for r in table.rows[1:]:
  c=[x.text.strip() for x in r.cells]
  if not any(c):continue
  if c[0]==c[1] and c[0].endswith("IDAE"):family=c[0].lower();continue
  assert family;n+=1
  if re.fullmatch("[A-Za-z-]+",c[0]) and re.fullmatch("[A-Za-z-]+",c[1]) and c[3] in CODES:
   rows.append({"species":norm(c[0]+" "+c[1]),"family":family,"guild":c[3],"state":CODES[c[3]]})
 d=pd.DataFrame(rows);assert n==174 and len(d)==166 and d.species.is_unique
 return d.sort_values("species").reset_index(drop=True)
def tree_source(o):
 url="https://github.com/MegaPast2Future/PHYLACINE_1.2/releases/download/v1.2.1/PHYLACINE_1.2.1.zip"
 p=Path("phylacine_release.zip");h=hashlib.sha256();n=0
 with requests.get(url,stream=True,timeout=(30,90)) as r:
  r.raise_for_status()
  with p.open("wb") as f:
   for b in r.iter_content(1024**2):
    n+=len(b);assert n<=110*1024**2;h.update(b);f.write(b)
 assert n==106362537
 with zipfile.ZipFile(p) as z:
  hits=[i for i in z.infolist() if Path(i.filename).name=="Complete_phylogeny.nex"]
  assert len(hits)==1 and hits[0].file_size==132041786
  b=z.read(hits[0]);assert sha(b)=="85fbb088e559c6b9d6b2db21b8830b4dd994bb81aa09e512d676b642b545d7c1"
 p.unlink()
 o["tree_source"]={"bytes":n,"sha256":h.hexdigest(),"member_sha256":sha(b),"indices":INDICES}
 s=b.decode("utf-8-sig");del b
 assert s.lstrip().upper().startswith("#NEXUS")
 stmts=s.split(";");del s
 records=[v for v in stmts if re.match(r"\s*(?:tree|utree)\s+",v,re.I)]
 trans=[v for v in stmts if re.match(r"\s*translate\b",v,re.I)]
 assert len(records)==1000 and len(trans)<=1
 selected="#NEXUS\nBegin trees;\n"+"".join(v+";\n" for v in trans)+"".join(records[i]+";\n" for i in INDICES)+"End;\n"
 trees=list(Phylo.parse(io.StringIO(selected),"nexus"));assert len(trees)==20
 return trees
def tipset(tree):
 names=[norm(str(v.name).strip("'"+chr(34))) for v in tree.get_terminals()]
 assert len(names)==len(set(names))==5831
 return set(names)
def cov(tree,names):
 ix={n:i for i,n in enumerate(names)};K=np.zeros((len(names),len(names)));depth=np.zeros(len(names))
 def visit(c,d=0.,root=False):
  if not root:
   assert c.branch_length is not None and c.branch_length>=0 and np.isfinite(c.branch_length)
   d+=c.branch_length
  if not c.clades:
   n=norm(str(c.name).strip("'"+chr(34)))
   v=[ix[n]] if n in ix else []
   if v:depth[v[0]]=d
  else:v=[i for child in c.clades for i in visit(child,d)]
  if v and not root:K[np.ix_(v,v)]+=c.branch_length
  return v
 assert sorted(visit(tree.root,root=True))==list(range(len(names)))
 assert depth.min()>40 and np.ptp(depth)<=.05 and np.allclose(np.diag(K),depth)
 K/=np.sqrt(np.outer(depth,depth))
 assert np.linalg.eigvalsh(K).min()>0 and np.allclose(np.diag(K),1)
 return K

def topology(tree,states):
 # Drop unlabelled leaves, collapse unary nodes; retained topology only.
 lev=sorted(set(states.values()));pos={x:i for i,x in enumerate(lev)}
 pairs=[]
 def visit(c):
  if not c.clades:
   n=norm(str(c.name).strip("'"+chr(34)))
   if n not in states:return None
   v=np.full(len(lev),np.inf);v[pos[states[n]]]=0.
   return ([n],{states[n]},v)
  ch=[v for child in c.clades if (v:=visit(child)) is not None]
  if not ch:return None
  if len(ch)==1:return ch[0]
  tips=[n for a,b,v in ch for n in a];s=set().union(*(b for a,b,v in ch))
  cost=np.zeros(len(lev))
  for a,b,v in ch:
   for j in range(len(lev)):cost[j]+=min(v[j],1+v.min())
  if len(ch)==2 and all(len(b)==1 for a,b,v in ch) and len(s)==2:
   lo,hi=sorted(ch,key=lambda v:next(iter(v[1])))
   pairs.append({"low":next(iter(lo[1])),"high":next(iter(hi[1])),"low_names":sorted(lo[0]),"high_names":sorted(hi[0])})
  return tips,s,cost
 tips,s,cost=visit(tree.root);assert set(tips)==set(states) and len(tips)==len(states)
 used=[n for p in pairs for k in ("low_names","high_names") for n in p[k]]
 assert len(used)==len(set(used)),"sister comparisons must be disjoint"
 types=C.Counter(str(p["low"])+"_"+str(p["high"]) for p in pairs)
 return {"min_state_changes":int(cost.min()),"n_pairs":len(pairs),"pair_types":dict(types),"pairs":pairs}
def holm(p):
 out={};prev=0
 for i,(v,k) in enumerate(sorted((v,k) for k,v in p.items())):
  prev=max(prev,min(1.,(len(p)-i)*v));out[k]=prev
 return out
def coefficient(y,X,V,contrasts):
 L=cholesky(V,lower=True);x=solve_triangular(L,X,lower=True);z=solve_triangular(L,y,lower=True)
 assert np.linalg.matrix_rank(x)==x.shape[1] and len(z)>x.shape[1]
 b=np.linalg.lstsq(x,z,rcond=None)[0];df=len(z)-x.shape[1]
 sig=np.sum((z-x@b)**2)/df;B=sig*np.linalg.inv(x.T@x)
 direct=np.linalg.solve(X.T@np.linalg.solve(V,X),X.T@np.linalg.solve(V,y))
 assert np.allclose(direct,b,atol=1e-8,rtol=1e-8)
 r={}
 for k,c in contrasts.items():
  v=float(c@b);se=float(np.sqrt(c@B@c));q=t.ppf(.975,df)
  r[k]={"log_ratio":v,"se":se,"df":df,"percent":float(100*np.expm1(v)),"lower95":float(100*np.expm1(v-q*se)),"upper95":float(100*np.expm1(v+q*se)),"p":float(2*t.sf(abs(v/se),df))}
 return r
def counts(d):
 return {str(s):{"species":len(q),"genera":q.species.str.split("_").str[0].nunique(),"published_families":q.family.nunique()} for s,q in d.groupby("state")}
def eligible(d):
 c=counts(d)
 return len(c)==3 and all(x["species"]>=10 and x["genera"]>=3 for x in c.values())
def fit(d,K,lam):
 X=np.column_stack([np.ones(len(d)),d.state.eq(1),d.state.eq(2),np.log(d.mass_g_physical)])
 V=lam*K+(1-lam)*np.eye(len(d))
 ctr={"open_edge":np.array([0.,-1,1,0]),"edge_narrow":np.array([0.,1,0,0]),"open_narrow":np.array([0.,0,1,0])}
 r={trait:coefficient(np.log(d[trait].to_numpy(float)),X,V,ctr) for trait in TRAITS}
 h=holm({f"{trait}:{k}":r[trait][k]["p"] for trait in TRAITS for k in ("open_edge","edge_narrow")})
 for trait in TRAITS:
  for k in ("open_edge","edge_narrow"):r[trait][k]["holm_p"]=h[f"{trait}:{k}"]
 return {"contrasts":r,"pass":all(r[tr][k]["percent"]>0 and r[tr][k]["holm_p"]<.05 for tr in TRAITS for k in ("open_edge","edge_narrow"))}
def sister_fit(d,K,pairs):
 ids={n:i for i,n in enumerate(d.species)};A=np.zeros((len(pairs),len(d)));step=[]
 for i,p in enumerate(pairs):
  lo=[ids[n] for n in p["low_names"]];hi=[ids[n] for n in p["high_names"]]
  A[i,lo]=-1/len(lo);A[i,hi]=1/len(hi);step.append(p["high"]-p["low"])
 V=A@K@A.T
 # With disjoint sister groups, Brownian contrasts are uncorrelated (to numerical precision).
 assert np.max(np.abs(V-np.diag(np.diag(V))))<1e-6
 X=np.column_stack([step,A@np.log(d.mass_g_physical)])
 r={tr:coefficient(A@np.log(d[tr].to_numpy(float)),X,np.diag(np.diag(V)),{"step":np.array([1.,0])})["step"] for tr in TRAITS}
 h=holm({k:v["p"] for k,v in r.items()})
 for tr in r:r[tr]["holm_p"]=h[tr]
 return {"contrasts":r,"pass":all(v["percent"]>0 and v["holm_p"]<.05 for v in r.values())}
def main():
 o={"status":"START","contract":CONTRACT,"scope":"ordered categorical guilds and topology audit; not physical clutter measurement or independent field replication"}
 save(o)
 try:
  lab=labels(artifact(15463069010))
  w=pd.read_csv(io.BytesIO(artifact(15069663941)));w["species"]=w["scientificName.iucn"].map(norm)
  assert len(w)==280 and w.species.is_unique
  d=lab.merge(w[["species","AR","WL_N_m2","mass_g_physical"]],on="species",validate="one_to_one").sort_values("species").reset_index(drop=True)
  assert len(d)==97 and d.guild.value_counts().to_dict()=={"EA":40,"OA":19,"NF":17,"NG":15,"ET":6}
  assert np.isfinite(d[TRAITS+["mass_g_physical"]]).all().all() and (d[TRAITS+["mass_g_physical"]]>0).all().all()
  with np.load(io.BytesIO(artifact(15438654466)),allow_pickle=False) as a:old=set(a["names"].tolist())
  assert len(old)==160 and len(d[~d.species.isin(old)])==24
  old42=lab[lab.species.isin(old)&lab.guild.isin(["OA","NG","NF"])]
  assert len(old42)==42
  o["pre_tree_counts"]=counts(d);o["old_roster_overlap"]=73;o["new_names"]=sorted(set(d.species)-old)
  o["status"]="TREE_SOURCE";save(o);trees=tree_source(o)
  tips=tipset(trees[0]);assert all(tipset(q)==tips for q in trees)
  o["unmatched_source_names"]=sorted(set(lab.species)-tips)
  o["unmatched_wing_names"]=sorted(set(d.species)-tips)
  d=d[d.species.isin(tips)].reset_index(drop=True);lab=lab[lab.species.isin(tips)];old42=old42[old42.species.isin(tips)]
  o["cohort_counts"]=counts(d)
  assert eligible(d)
  names=d.species.tolist();cs=[cov(tree,names) for tree in trees];K=np.mean(cs,axis=0)
  o["topology"]=[]
  cohorts={"published":lab,"wing_only":d,"old42":old42}
  for idx,tree in zip(INDICES,trees):
   row={"tree_index":idx}
   for tag,q in cohorts.items():
    a=topology(tree,dict(zip(q.species,q.state)))
    if tag!="old42":
     a["NF_vs_other_min_changes"]=topology(tree,dict(zip(q.species,q.guild.eq("NF").astype(int))))["min_state_changes"]
    row[tag]=a
   o["topology"].append(row)
  def sister_support(a):
   return a["n_pairs"]>=8 and all(a["pair_types"].get(k,0)>=3 for k in ("0_1","1_2"))
  passing=[sister_support(x["wing_only"]) for x in o["topology"]]
  o["sister_support_trees"]=sum(passing);o["status"]="TOPOLOGY_COMPLETE";save(o)
  # Fixed model and sensitivities. No effect fitting before topology/roster freeze.
  o["models"]={}
  for tag,q in [("full",d),("EA_only",d[d.guild.ne("ET")]),("excluded",d[d.guild.ne("NF")&~d.species.str.startswith("plecotus_")]),("new_only",d[~d.species.isin(old)])]:
   r={"counts":counts(q),"status":"SUPPORT_STOP"};o["models"][tag]=r
   if not eligible(q):continue
   k=q.index.to_numpy();Ck=K[np.ix_(k,k)]
   r["lambda"]={str(l):fit(q,Ck,l) for l in (0.,.5,1.)}
   r["status"]="SCORED"
  o["per_tree"]=[{"tree_index":i,**fit(d,c,1.)} for i,c in zip(INDICES,cs)]
  o["family_deletion"]={}
  for f in sorted(d.family.unique()):
   q=d[d.family.ne(f)];k=q.index.to_numpy()
   if q.state.nunique()==3:
    o["family_deletion"][f]={"counts":counts(q),**fit(q,K[np.ix_(k,k)],1.)}
  o["primary_pass"]=o["models"]["full"]["lambda"]["1.0"]["pass"]
  o["sister"]={"status":"SUPPORT_STOP"}
  if sum(passing)>=18:
   sr=[]
   for i,(x,c,ok) in enumerate(zip(o["topology"],cs,passing)):
    if ok:sr.append({"tree_index":x["tree_index"],**sister_fit(d,c,x["wing_only"]["pairs"])})
   o["sister"]={"status":"SCORED","trees":sr,"pass":sum(x["pass"] for x in sr)>=18}
  o["status"]="COMPLETE";save(o)
 except Exception as e:
  o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
  if isinstance(e,(AssertionError,ValueError,KeyError)):o["validation"]=str(e)[:200]
  save(o);raise
if __name__=="__main__":main()
