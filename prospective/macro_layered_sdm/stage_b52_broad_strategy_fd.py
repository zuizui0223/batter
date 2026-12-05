import pathlib,hashlib
base=pathlib.Path(__file__).with_name("stage_b51_macro_guild_fd.py")
b=base.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="dce26799d7502ba818171d066789bbae635f11e0"
pre=b.decode().split("\nrows=[];report51=",1);assert len(pre)==2
exec(compile(pre[0],str(base),"exec"),globals())
from scipy import sparse
# Preserve original independent Jung labels for coverage comparison, never merge categories.
jung=guild.copy()
KEY=["iucn2020_binomial","phylacine_binomial","order"]
pins={"combine_reported.csv":(1612538,"14ace2dff03b71c20dc923a9eb293aaadc29934e21c6f11fa30d1b70e5abab92","d894586c3858620723b1182d8b491d3e"),"combine_sources.csv":(3552819,"f0d8ba1e42fabed49ffd0d4e61a577c3bfee0a787b9886c5891f8707112a1200","f883e787cfed1a27342db4711eedaabd")}
tables=[]
for p,(size,h,md) in pins.items():
 raw=(root/p).read_bytes();assert len(raw)==size and hashlib.sha256(raw).hexdigest()==h and hashlib.md5(raw).hexdigest()==md
 t=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False);assert len(t)==6263 and not t.duplicated(KEY).any();tables.append(t.set_index(KEY).sort_index())
assert tables[0].index.equals(tables[1].index)
a,b=[t.reset_index() for t in tables]
def norm(v):return "_".join(str(v).strip().casefold().replace("_"," ").split())
def present(x):return ~x.str.strip().str.casefold().isin({"","na","n/a","nan","none","null","unknown","not recognised","not recognized","not available","-"})
key=a.phylacine_binomial.map(norm);valid=a.order.str.strip().str.casefold().eq("chiroptera")&present(a.phylacine_binomial)&key.isin(names)
freq=key[valid].value_counts();amb=set(freq[freq!=1].index);uni=valid&~key.isin(amb)
fields=["foraging_stratum","dphy_plant","dphy_invertebrate","dphy_vertebrate"]
good=uni.copy();nosplit=uni.copy()
for k in fields:
 flag=b[k].str.strip();good&=present(a[k])&present(flag)&~flag.str.contains("imput",case=False,regex=False)
 nosplit&=~flag.str.contains("split from",case=False,regex=False)
diet=a[fields[1:]].apply(pd.to_numeric,errors="coerce")
good&=a.foraging_stratum.isin(["A","Ar","G","S"])&np.isfinite(diet).all(1)&diet.ge(0).all(1)&diet.le(100).all(1)&np.isclose(diet.sum(1),100)
iucn=a.iucn2020_binomial.map(norm);mp={}
for i in np.flatnonzero(good.to_numpy()):
 v=diet.iloc[i].to_numpy(float);d=["plant","invertebrate","vertebrate"][int(v.argmax())] if np.isclose(v.max(),100,atol=1e-9,rtol=0) else "mixed"
 s=a.foraging_stratum.iloc[i];mp[key.iloc[i]]={"stratum":s,"diet":d,"strategy":s+"|"+d,"no_split":bool(nosplit.iloc[i]),"exact_iucn":bool(iucn.iloc[i]==key.iloc[i]),"source_iucn":iucn.iloc[i],"source_flags":{k:b[k].iloc[i] for k in fields}}
assert len(mp)==int(good.sum())
strategy=np.array([mp.get(n,{}).get("strategy","") for n in names]);strata=np.array([mp.get(n,{}).get("stratum","") for n in names]);diets=np.array([mp.get(n,{}).get("diet","") for n in names]);nos=np.array([mp.get(n,{}).get("no_split",False) for n in names]);exact=np.array([mp.get(n,{}).get("exact_iucn",False) for n in names])
assert np.array_equal(strategy!="",strata!="") and np.array_equal(strategy!="",diets!="")
def labelcensus(ix):
 return {"taxa":len(ix),"Jung_known":int((jung[ix]!="").sum()),"strategy_known":int((strategy[ix]!="").sum()),"both":int(((jung[ix]!="")&(strategy[ix]!="")).sum()),"no_split_known":int(nos[ix].sum()),"exact_IUCN_known":int(exact[ix].sum()),"strategy_counts":dict(collections.Counter(strategy[ix])),"families_known":len(set(family[ix][strategy[ix]!=""]))}
source52={"pins":pins,"source_rows":len(a),"matching_rows":int(valid.sum()),"ambiguous_range_labels":sorted(amb),"unique_match":int(uni.sum()),"full":labelcensus(np.arange(len(names))),"paired":labelcensus(ci)}
sm=[]
for j,n in enumerate(names):sm.append({"species":n,"family":family[j],"Jung_code":jung[j],**mp.get(n,{})})
(out/"species_source_mapping.json").write_text(json.dumps(sm,indent=2,allow_nan=False))
report52={"source":source52,"settings":{},"null":{},"audit":a51}
# Exact ANOVA partitions use the same labelled species cohort for every term.
def baseprep(mask,idx,restriction):
 g=strategy[idx].copy()
 if restriction=="no_split":g[~nos[idx]]=""
 if restriction=="exact_iucn":g[~exact[idx]]=""
 m=sparse.csr_matrix(mask.astype(float));zz=z[idx];known=g!="";k=np.asarray(m[:,known].sum(1)).ravel();n=np.asarray(m.sum(1)).ravel()
 def Q(mm,v):
  d=np.maximum(np.asarray(mm.sum(1)).ravel(),1)
  return np.maximum(0,2*((mm@(v*v))/d[:,None]-((mm@v)/d[:,None])**2).sum(1))
 q=Q(m[:,known],zz[known]);full=Q(m,zz)
 return {"m":m,"z":zz,"g":g,"f":family[idx],"idx":idx,"k":k,"n":n,"coverage":k/n,"qk":q,"total":full,"known":known,"unknown_Q":np.maximum(0,full-(k/n)**2*q)}
def between(p,g):
 assert np.array_equal(g!="",p["known"])
 code=sorted(set(g)-{""})
 I=np.column_stack([g==v for v in code]).astype(float)
 n=p["m"]@I;assert np.array_equal(n.sum(1),p["k"])
 den=np.maximum(n,1);ss=np.maximum(p["k"],1);within=np.zeros(len(ss))
 for t in range(2):
  x=p["m"]@(I*p["z"][:,t,None]);y=p["m"]@(I*p["z"][:,t,None]**2)
  within+=2*np.sum(np.maximum(0,y/den-(x/den)**2)*n/ss[:,None],axis=1)
 return np.maximum(0,p["qk"]-within)
def lab(p,g):
 return np.array([str(f)+"|"+str(v) if v else "" for f,v in zip(p["f"],g)])
def components(p,check_direct=False):
 g=p["g"];f=np.where(p["known"],p["f"],"");vf=between(p,f);vs=between(p,g);vfs=between(p,lab(p,g))
 st=np.where(p["known"],strata[p["idx"]],"");di=np.where(p["known"],diets[p["idx"]],"")
 vst=between(p,st);vd=between(p,di)
 F=(vf+vfs-vs)/2;S=(vs+vfs-vf)/2;W=p["qk"]-vfs;inc=vfs-vf
 assert min(np.min(F),np.min(S),np.min(W),np.min(inc))>=-1e-9
 F,S,W,inc=[np.maximum(0,x) for x in [F,S,W,inc]]
 ck("Shapley_sum",F+S+W-p["qk"]);ck("nested_bound",np.maximum(0,vf-vfs));ck("stratum_nested_bound",np.maximum(0,vst-vs));ck("diet_nested_bound",np.maximum(0,vd-vs))
 if check_direct:
  for j in np.linspace(0,len(p["k"])-1,min(40,len(p["k"])),dtype=int):
   ix=p["m"].getrow(j).indices;v=p["z"][ix];gg=g[ix];ii=gg!=""
   D=((v[:,None,:]-v[None,:,:])**2).sum(2);ck("full_pair_direct",D.mean()-p["total"][j]);ck("unknown_pair_direct",(D*~(ii[:,None]&ii[None,:])).mean()-p["unknown_Q"][j])
   if ii.any():
    v=v[ii];mu=v.mean(0);ck("known_pair_direct",((v[:,None,:]-v[None,:,:])**2).sum(2).mean()-p["qk"][j])
    for labels,ref in [(f[ix][ii],vf[j]),(g[ix][ii],vs[j]),(lab(p,g)[ix][ii],vfs[j])]:
     val=sum(2*np.mean(labels==c)*((v[labels==c].mean(0)-mu)**2).sum() for c in set(labels))
     ck("direct_centroid",val-ref)
 def frac(x):return np.divide(x,p["qk"],out=np.zeros_like(x),where=p["qk"]>1e-12)
 return {"richness":p["n"],"known_richness":p["k"],"coverage":p["coverage"],"full_Q":p["total"],"unknown_pair_Q":p["unknown_Q"],"known_Q":p["qk"],"family_between":vf,"strategy_between":vs,"joint_between":vfs,"stratum_between":vst,"diet_between":vd,"family_Shapley":F,"strategy_Shapley":S,"within_joint":W,"additional_strategy":inc,"family_fraction":frac(F),"strategy_fraction":frac(S),"within_fraction":frac(W),"additional_strategy_fraction":frac(inc),"strategy_between_fraction":frac(vs),"stratum_between_fraction":frac(vst),"diet_between_fraction":frac(vd)}
def sel52(d,ps,cv,minn):
 mask=np.ones(len(d),bool)
 for p in ps:mask&=(p["k"]>=minn)&(p["coverage"]>=cv)&(p["qk"]>1e-12)
 info={};keep=np.zeros(len(d),bool)
 for rg in sorted(d.region.unique()):
  a=d.region.to_numpy()==rg;i=np.flatnonzero(a&mask);nb=len(set(block_weights(d.iloc[i],5)[1])) if len(i) else 0;ok=len(i)>=30 and nb>=5
  if ok:keep|=a&mask
  info[rg]={"all":int(a.sum()),"eligible_cells":len(i),"blocks":nb,"eligible":ok}
 return keep,info
def slopes52(d,metrics,X,bgrain):
 # Same response scale, exact slope decomposition. Coverage controls when nonconstant.
 cols=["known_Q","family_Shapley","strategy_Shapley","within_joint","additional_strategy"]
 Y=np.column_stack([metrics[c] for c in cols]);outp={};skipped={}
 for rg in sorted(d.region.unique()):
  i=np.flatnonzero(d.region.to_numpy()==rg);w,ids=block_weights(d.iloc[i],bgrain)
  xx=X[i].copy();xx[:,0]=np.log(metrics["known_richness"][i]);cover=metrics["coverage"][i]
  ww=np.sqrt(w);mu=w@xx;sd=np.sqrt(w@((xx-mu)**2));ys=float(np.sqrt(w@((Y[i,0]-w@Y[i,0])**2)))
  if len(set(ids))<5 or np.any(sd<1e-12) or ys<1e-12:skipped[rg]="support_or_constant";continue
  A=np.c_[np.ones(len(i)),(xx-mu)/sd]
  if np.sqrt(w@((cover-w@cover)**2))>1e-12:A=np.c_[A,(cover-w@cover)/np.sqrt(w@((cover-w@cover)**2))]
  Aw=A*ww[:,None]
  if np.linalg.matrix_rank(Aw)<A.shape[1] or len(i)<=A.shape[1]+1:skipped[rg]="rank_or_df_stop";continue
  C=np.linalg.lstsq(Aw,Y[i]*ww[:,None]/ys,rcond=None)[0]
  ck("slope_sum",C[:,1:4].sum(1)-C[:,0])
  outp[rg]={"cells":len(i),"blocks":len(set(ids)),"columns":A.shape[1],"condition":float(np.linalg.cond(Aw)),"within_entropy":C[1+xx.shape[1]-2].tolist(),"between_entropy":C[1+xx.shape[1]-1].tolist(),"abs_y":C[1+4].tolist()}
 ans={"columns":cols,"regional":outp,"skipped":skipped}
 if outp:
  ans["mean"]={k:np.mean([v[k] for v in outp.values()],axis=0).tolist() for k in ["within_entropy","between_entropy","abs_y"]}
  ans["omit_region_ranges"]={k:np.array([np.mean([v[k] for r,v in outp.items() if r!=g],axis=0) for g in outp]).min(0).tolist() if len(outp)>1 else None for k in ["within_entropy","between_entropy","abs_y"]}
 return ans
allrows=[];fixed=None
for mode,mask0,idx0,ms in [("paired_primary",primary,ci,rawmaps["primary"]),("paired_strict",strict,ci,rawmaps["strict_known"]),("full_PHYLACINE",np.ones(len(df0),bool),np.arange(len(names)),[Mbase.toarray().astype(bool)])]:
 d=df0.loc[mask0].reset_index(drop=True);nms=["PHYLACINE","MDD"][:len(ms)]
 for restriction in (["reported","no_split","exact_iucn"] if mode=="paired_primary" else ["reported"]):
  ps=[baseprep(m[mask0],idx0,restriction) for m in ms];qs=[components(p,check_direct=True) for p in ps]
  tag=mode+"_"+restriction;ans={"parents":len(d),"native_profiles":int(d.native_n.sum()),"all_cells":{},"conditional":{}}
  for nm,p,q in zip(nms,ps,qs):
   act=np.asarray(p["m"].sum(0)).ravel()>0;ans["all_cells"][nm]={"mapped":int(act.sum()),"classified":int((act&p["known"]).sum()),"incidences":int(p["n"].sum()),"classified_incidences":int(p["k"].sum()),"summary":summary(d,q)}
   for j in range(len(d)):allrows.append({"support":tag,"source":nm,"region":d.region.iloc[j],"row":int(d.row.iloc[j]),"col":int(d.col.iloc[j]),**{k:float(v[j]) for k,v in q.items()}})
  for cv,minn in [(.8,5),(.5,3),(0.,3)]:
   sel,info=sel52(d,ps,cv,minn);res={"parents":int(sel.sum()),"native_profiles":int(d.loc[sel,"native_n"].sum()),"support":info,"maps":{}}
   if sel.any():
    dd=d.loc[sel].reset_index(drop=True)
    for nm,p,q in zip(nms,ps,qs):
     qq={k:v[sel] for k,v in q.items()}
     res["maps"][nm]={"summary":summary(dd,qq),"block10":summary(dd,qq,10)["equal_region"],"slopes":{a+str(g):slopes52(dd,qq,Xbase[a][mask0][sel],g) for a,g in [("B",5),("Q",5),("Q",10)]}}
    if len(ps)==2:
     res["agreement"]={k:agreement(qs[0][k][sel],qs[1][k][sel]) for k in ["known_Q","family_fraction","strategy_fraction","additional_strategy_fraction","within_fraction"]}
    if tag=="paired_primary_reported" and cv==.8:fixed=(d,ps,qs,sel)
   ans["conditional"][str(cv)]=res
  report52["settings"][tag]=ans
  print("B52_SUPPORT",tag,json.dumps({"all":{k:{a:b for a,b in v.items() if a!="summary"} for k,v in ans["all_cells"].items()},"conditional":{k:{"parents":v["parents"],"regions":v["support"],"mean":{nm:x["summary"]["equal_region"] for nm,x in v["maps"].items()}} for k,v in ans["conditional"].items()}}),flush=True)
if fixed is not None:
 d,ps,qs,sel=fixed;dd=d.loc[sel].reset_index(drop=True);w=weight(dd);pp=[baseprep(p["m"][sel].toarray(),p["idx"],"reported") for p in ps];g=pp[0]["g"]
 active=np.logical_or.reduce([np.asarray(p["m"].sum(0)).ravel()>0 for p in pp])
 groups=[np.flatnonzero((pp[0]["f"]==f)&(g!="")&active) for f in sorted(set(pp[0]["f"]))]
 groups=[i for i in groups if len(set(g[i]))>1]
 choices=math.prod(math.factorial(len(i))//math.prod(math.factorial(v) for v in collections.Counter(g[i]).values()) for i in groups)
 vf=[between(p,np.where(p["known"],p["f"],"")) for p in pp]
 def stat(gp):
  return np.array([w@(np.maximum(0,between(p,lab(p,gp))-f)/p["qk"]) for p,f in zip(pp,vf)])
 obs=stat(g);ck("null_observed",obs-np.array([w@q["additional_strategy_fraction"][sel] for q in qs]))
 if choices>=20:
  rng=np.random.default_rng(20261205);vals=[];seen=set()
  for j in range(999):
   gp=g.copy()
   for i in groups:gp[i]=rng.permutation(g[i]);assert collections.Counter(gp[i])==collections.Counter(g[i])
   seen.add(tuple(gp));vals.append(stat(gp))
  v=np.array(vals);mu=v.mean(0);sd=v.std(0)
  if (sd>1e-12).all():
   t=(obs-mu)/sd;mx=np.max((v-mu)/sd,axis=1)
   report52["null"]={"gate":"eligible","families":len(groups),"movable_taxa":sum(map(len,groups)),"assignments":str(choices),"distinct_draws":len(seen),"observed":obs.tolist(),"null_mean":mu.tolist(),"q025":np.quantile(v,.025,axis=0).tolist(),"q975":np.quantile(v,.975,axis=0).tolist(),"p_upper":((1+(v>=obs).sum(0))/1000).tolist(),"p_maxT":((1+(mx[:,None]>=t).sum(0))/1000).tolist()}
  else:report52["null"]={"gate":"constant_null","observed":obs.tolist(),"assignments":str(choices)}
  pd.DataFrame(v,columns=["PHYLACINE","MDD"]).to_csv(out/"family_null.csv",index=False)
 else:report52["null"]={"gate":"insufficient_assignments","observed":obs.tolist(),"assignments":str(choices)}
else:report52["null"]={"gate":"no_primary_support"}
pd.DataFrame(allrows).to_csv(out/"parent_strategy_fd.csv.gz",index=False,compression={"method":"gzip","mtime":0})
report52["parent_rows"]=len(allrows);report52["limits"]="Source-backed nominal foraging strata and coarse diet, not independent Jung guild replacements or actual heights. Taxonomic mapping, incomplete labels, potential assemblages; descriptive variance allocation, no causal interpretation."
(out/"result.json").write_text(json.dumps(report52,indent=2,allow_nan=False))
# Avoid single oversized log line; full regional summaries saved in artifact.
print("B52_HEAD",json.dumps({"source":source52,"null":report52["null"],"audit":a51,"parent_rows":len(allrows)}),flush=True)
for tag,v in report52["settings"].items():
 print("B52_RESULT",tag,json.dumps(v,allow_nan=False),flush=True)
