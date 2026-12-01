"""Exact original 108-species replay and common-roster label-only validation."""
import collections as C
import hashlib,io,json,os,re,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from docx import Document
from scipy import stats

ROOT=Path(__file__).resolve().parent
OLD=ROOT.parent/"guild_pgls_108"
WORK=ROOT.parents[1]/"work"/"v55b_global"
OUT=Path("guild_pgls_108_replay_result.json")
CONTRACT="4dc617b94c5954f9c7ab251234ecaa90bf445613"
OLD_BLOBS={"analyse.py":"7d47e483e42be6551ad522d9802682c49e231ad2","guild_map.py":"536ec13f0e7283c6dfc1f79f6ee8883389fb6fec","results.json":"93786477a230a18afc6fcf7b41ae0426d4ea4a1e","species_guilds.csv":"360e63c7d33a3a46ab4eaeae04ab6cd3f3d43195"}
WORK_SHA={"macro_fd_v55b_predictions.csv":"f6b1aaace52dcbc1b50b3397b0019c6079f657698bd74fef91f7df83d98f4aaf","macro_fd_v55b_phylo.npz":"d969cb8a3230db2abe8cf9ba700bbd89f5da3000870c35472e5787848d05be69"}
LEVEL={"OA":"open","EA":"edge","ET":"edge","NG":"narrow","NF":"narrow"}
TRAITS=["log_AR","log_WL"]
TOL=1e-6

def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def norm(x):return re.sub(r"\s+","_",str(x).strip().lower())
def save(o):
 OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
 print("GUILD108_REPLAY",o["status"],flush=True)
def source(o):
 u="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15463069010/zip"
 h="ec369e6aaaf4b6a75edf79ecab6e87018eed0ecd4f49ba981f5bdc0b2b725029"
 with requests.get(u,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
  r.raise_for_status();b=bytearray()
  for c in r.iter_content(65536):
   b.extend(c);assert len(b)<=2*1024**2
 assert sha(b)==h
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  assert z.testzip() is None
  raw=z.read("guild_original/rspb20181222_si_002.docx")
 assert sha(raw)=="55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae"
 doc=Document(io.BytesIO(raw));assert len(doc.tables)==1 and len(doc.tables[0].rows)==185
 tab=doc.tables[0];assert [v.text.strip() for v in tab.rows[0].cells][:5]==["Genus","species","Dataset","Guild","R"]
 labels=[];fam=None;n=0;excluded=[]
 for j,row in enumerate(tab.rows[1:],2):
  c=[v.text.strip() for v in row.cells]
  if not any(c):continue
  if c[0]==c[1] and c[0].endswith("IDAE"):fam=c[0].lower();continue
  assert fam;n+=1
  if re.fullmatch("[A-Za-z-]+",c[0]) and re.fullmatch("[A-Za-z-]+",c[1]) and c[3] in LEVEL:
   labels.append({"species":norm(c[0]+" "+c[1]),"external_guild":c[3],"external_level":LEVEL[c[3]],"published_family":fam,"source_row":j})
  else:excluded.append({"row":j,"genus":c[0],"species":c[1],"guild":c[3]})
 d=pd.DataFrame(labels);assert n==174 and len(d)==166 and d.species.is_unique
 o["source"]={"file_id":12702617,"zip_sha256":h,"member_sha256":sha(raw),"data_rows":n,"strict_names":len(d),"excluded_rows":excluded}
 return d

def compare_json(a,b,path="",errors=None,stats0=None):
 if errors is None:errors=[]
 if stats0 is None:stats0={"numeric":0,"max_abs":0.,"max_rel":0.,"max_path":""}
 if isinstance(a,dict):
  if not isinstance(b,dict) or set(a)!=set(b):errors.append({"path":path,"error":"key mismatch"})
  else:
   for k in a:compare_json(a[k],b[k],path+"/"+str(k),errors,stats0)
 elif isinstance(a,(list,tuple)):
  if not isinstance(b,(list,tuple)) or len(a)!=len(b):errors.append({"path":path,"error":"array mismatch"})
  else:
   for i,(x,y) in enumerate(zip(a,b)):compare_json(x,y,path+"/"+str(i),errors,stats0)
 elif isinstance(a,(int,float)) and not isinstance(a,bool):
  if not isinstance(b,(int,float)) or isinstance(b,bool) or not np.isfinite([a,b]).all():errors.append({"path":path,"error":"numeric type/nonfinite"})
  else:
   v=abs(a-b);r=v/max(abs(a),1e-15)
   stats0["numeric"]+=1
   if v>stats0["max_abs"]:stats0["max_abs"]=v;stats0["max_path"]=path
   stats0["max_rel"]=max(stats0["max_rel"],r)
   if not np.isclose(a,b,rtol=TOL,atol=TOL):errors.append({"path":path,"archived":a,"replay":b,"abs_diff":v})
 elif a!=b:errors.append({"path":path,"archived":a,"replay":b})
 return stats0,errors

def counts(d,col):
 return {str(k):{"species":len(q),"genera":int(q.genus.nunique()),"families":int(q.family.nunique())} for k,q in d.groupby(col)}
def admit(d,col):
 c=counts(d,col)
 return set(c)=={"open","edge","narrow"} and all(x["species"]>=10 and x["genera"]>=3 for x in c.values())
def t2_admit(d,col):
 c=counts(d,col)
 return all(k in c and c[k]["species"]>=10 and c[k]["genera"]>=3 for k in ("NF","NG"))
def agreement(d):
 g=d.guild.eq(d.external_guild);l=d.level.eq(d.external_level)
 return {"n":len(d),"genera":int(d.genus.nunique()),"guild_equal":int(g.sum()),"level_equal":int(l.sum()),
 "guild_fraction":float(g.mean()) if len(d) else None,"level_fraction":float(l.mean()) if len(d) else None,
 "equal_genus_guild_fraction":float(g.groupby(d.genus).mean().mean()) if len(d) else None,
 "equal_genus_level_fraction":float(l.groupby(d.genus).mean().mean()) if len(d) else None}
def crosstab(d,a,b,levels):
 q=pd.crosstab(d[a],d[b]).reindex(index=levels,columns=levels,fill_value=0)
 return {"rows":levels,"columns":levels,"counts":q.to_numpy().tolist()}
def holm(p):
 ans={};prev=0.
 for i,(v,k) in enumerate(sorted((v,k) for k,v in p.items())):
  prev=max(prev,min(1.,(len(p)-i)*v));ans[k]=prev
 return ans
def score(a,d,level,lam):
 q,cc=a.dummies(d.assign(L3=d[level]),"L3",["narrow","edge","open"])
 r={}
 for trait in TRAITS:
  red=a.pgls(d,["log_BM"],trait,lam=lam)
  fit=a.pgls(q,["log_BM"]+cc,trait,lam=lam)
  w=np.zeros(fit["p"]);w[fit["cols"].index("L3_open")]=1
  est,se=a.contrast(fit,w);lr,p=a.lr(fit,red);df=fit["n"]-fit["p"];tval=stats.t.ppf(.975,df)
  r[trait]={"n":fit["n"],"lambda":fit["lam"],"reduced_lambda":red["lam"],"log_ratio":est,"se":se,
    "percent":100*np.expm1(est),"normal95_percent":[100*np.expm1(est-1.96*se),100*np.expm1(est+1.96*se)],
    "t95_percent":[100*np.expm1(est-tval*se),100*np.expm1(est+tval*se)],"level_LR":lr,"level_p":p,
    "contrast_p":2*stats.t.sf(abs(est/se),df)}
 hp=holm({k:v["contrast_p"] for k,v in r.items()})
 for k in r:r[k]["holm_p"]=hp[k]
 return {"traits":r,"pass":all(v["percent"]>0 and v["level_p"]<.05 and v["holm_p"]<.05 for v in r.values())}
def main():
 o={"status":"START","contract":CONTRACT,"scope":"original replay and label substitution; no new forest response analysis"}
 save(o)
 try:
  for k,h in OLD_BLOBS.items():assert blob((OLD/k).read_bytes())==h,k
  for k,h in WORK_SHA.items():assert sha((WORK/k).read_bytes())==h,k
  assert sha((OLD/"guild_map.py").read_bytes())=="9dc6dc50e487c169f2010076a33903414d8fa60514867bb58cd27b9afa310105"
  prior=json.loads((OLD/"results.json").read_text());archived=pd.read_csv(OLD/"species_guilds.csv")
  sys.path.insert(0,str(OLD));import analyse as a
  o["status"]="ORIGINAL_REPLAY";save(o)
  new=a.main()
  replay=json.loads((OLD/"results.json").read_text());after=pd.read_csv(OLD/"species_guilds.csv")
  st,err=compare_json(prior,replay)
  pd.testing.assert_frame_equal(archived,after,check_exact=False,atol=TOL,rtol=TOL)
  o["original_replay"]={**st,"differences_above_tolerance":err,"species_table_match":True,
    "results_byte_identical":blob((OLD/"results.json").read_bytes())==OLD_BLOBS["results.json"],"species_table_byte_identical":blob((OLD/"species_guilds.csv").read_bytes())==OLD_BLOBS["species_guilds.csv"]}
  o["technical_limit"]={"T3_lambda":"Each model's lambda was estimated on all outcome rows before genus holdout; not a strictly training-only hyperparameter procedure. Exact reproduction is not independent or validation of this method.","T2":"Non-significance and effect ratios do not establish equivalence."}
  o["status"]="REPLAY_CHECKED";save(o);assert not err,"original numerical replay outside tolerance"
  d=a.sp[a.sp.level.ne("plant")].copy();assert len(d)==108 and d.species.is_unique
  ext=source(o);m=d.merge(ext,on="species",validate="one_to_one").sort_values("species").reset_index(drop=True)
  assert len(m)>0 and len(m)<=108
  o["support"]={"original_n":108,"common_n":len(m),"original_unmatched":sorted(set(d.species)-set(m.species)),
   "common_original":counts(m,"guild"),"common_external":counts(m,"external_guild"),
   "common_original_levels":counts(m,"level"),"common_external_levels":counts(m,"external_level")}
  o["agreement"]={"all":agreement(m),"certain":agreement(m[~m.uncertain]),"uncertain":agreement(m[m.uncertain]),
   "five_class":crosstab(m,"guild","external_guild",["OA","EA","ET","NG","NF"]),
   "three_level":crosstab(m,"level","external_level",["open","edge","narrow"]),
   "discordances":m.loc[m.guild.ne(m.external_guild),["species","family","guild","external_guild","level","external_level","uncertain"]].to_dict("records")}
  o["T2"]={"status":"SUPPORT_STOP" if not (t2_admit(m,"guild") and t2_admit(m,"external_guild")) else "SUPPORTED_NOT_REFIT","self_support":t2_admit(m,"guild"),"external_support":t2_admit(m,"external_guild")}
  o["status"]="LABEL_AUDIT_COMPLETE";save(o)
  o["T1"]={}
  for name,q in [("full_common",m),("certain_common",m[~m.uncertain])]:
   r={"original_support":counts(q,"level"),"external_support":counts(q,"external_level"),"status":"SUPPORT_STOP"}
   o["T1"][name]=r
   if not (admit(q,"level") and admit(q,"external_level")):continue
   r["status"]="SCORED"
   r["original"]={"ML":score(a,q,"level",None),"lambda1":score(a,q,"level",1.)}
   r["external"]={"ML":score(a,q,"external_level",None),"lambda1":score(a,q,"external_level",1.)}
  o["primary_external_pass"]=o["T1"]["full_common"].get("external",{}).get("ML",{}).get("pass",False)
  o["status"]="COMPLETE";save(o)
 except Exception as e:
  o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
  if isinstance(e,(AssertionError,ValueError,KeyError)):o["validation"]=str(e)[:500]
  save(o);raise
if __name__=="__main__":main()
