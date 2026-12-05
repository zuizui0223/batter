import pathlib,hashlib,xml.etree.ElementTree as ET
base44=pathlib.Path(__file__).with_name("stage_b44_map_source.py")
b=base44.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="2c7955e202d22a38d4a26e521f4d365e867f3e83"
pre=b.decode().split("\nreport={",1);assert len(pre)==2
exec(compile(pre[0],str(base44),"exec"),globals())
from scipy.stats import spearmanr
assert len(names)==264 and len(ci)==160 and primary.sum()==2172 and strict.sum()==1948
assert len(df0)==3282 and int(df0.native_n.sum())==142370 and int(df0.loc[primary,"native_n"].sum())==99231
assert [int(x[primary].sum()) for x in rawmaps["primary"]]==[31605,25941]
assert family is not None
raw=(root/"guild.docx").read_bytes()
assert len(raw)==60975 and hashlib.md5(raw).hexdigest()=="3b78ecb59c913ced6a08b72f87620a40" and hashlib.sha256(raw).hexdigest()=="55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae"
ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
with zipfile.ZipFile(io.BytesIO(raw)) as zz:
 assert zz.testzip() is None
 rt=ET.fromstring(zz.read("word/document.xml"))
tab=rt.findall(".//w:tbl",ns)[0]
table=[[" ".join(x.text or "" for x in tc.findall(".//w:t",ns)).strip() for tc in tr.findall("w:tc",ns)] for tr in tab.findall("w:tr",ns)]
assert table[0][:4]==["Genus","species","Dataset","Guild"]
import re
gs=collections.defaultdict(set)
for row0 in table[1:]:
 if len(row0)>=4 and re.fullmatch("[A-Z][a-z]+",row0[0]) and re.fullmatch("[a-z][a-z-]+",row0[1]):gs[(row0[0]+"_"+row0[1]).casefold()].add(row0[3].strip())
assert len(gs)==167 and all(len(v)==1 and "" not in v for v in gs.values())
gm={k:next(iter(v)) for k,v in gs.items()}
assert dict(collections.Counter(gm.values()))=={"EA":72,"OA":48,"NG":21,"NF":18,"ET":7,"AE":1}
guild=np.array([gm.get(n,"") for n in names]);codes=sorted(set(gm.values()))
z=Z[:,:2].copy();assert z.shape==(264,2)
a51={"checks":0,"max_error":{}}
def ck(k,x,tol=1e-9):
 e=float(np.max(np.abs(x))) if np.size(x) else 0.;a51["max_error"][k]=max(a51["max_error"].get(k,0.),e);a51["checks"]+=1;assert e<tol,(k,e)
def prep(m,idx):
 m=sparse.csr_matrix(m.astype(float));zg=z[idx];g=guild[idx];f=family[idx]
 n=np.asarray(m.sum(1)).ravel();known=g!=""
 k=np.asarray(m[:,known].sum(1)).ravel()
 sumz=m@zg;sumz2=m@(zg*zg)
 total=2*(sumz2/n[:,None]-(sumz/n[:,None])**2).sum(1)
 total=np.maximum(0,total)
 ksafe=np.maximum(k,1)
 az=m[:,known]@zg[known];az2=m[:,known]@(zg[known]**2)
 qk=2*(az2/ksafe[:,None]-(az/ksafe[:,None])**2).sum(1);qk=np.maximum(0,qk)
 return {"m":m,"z":zg,"g":g,"f":f,"idx":idx,"n":n,"k":k,"known":known,"coverage":k/n,"total":total,"qk":qk}
def partition(p,labels=None):
 m=p["m"];zg=p["z"];g=p["g"] if labels is None else labels
 n=p["n"];k=p["k"];assert np.array_equal(g!="",p["known"])
 I=np.column_stack([g==v for v in codes]).astype(float)
 nn=m@I;assert np.array_equal(nn.sum(1),k)
 den=np.maximum(nn,1)
 qg=np.zeros_like(nn)
 for t in range(zg.shape[1]):
  a=m@(I*zg[:,t,None]);b=m@(I*zg[:,t,None]**2)
  qg+=2*np.maximum(0,b/den-(a/den)**2)
 within=(nn/np.maximum(k,1)[:,None]*qg).sum(1);between=np.maximum(0,p["qk"]-within)
 ck("known_Q_identity",within+between-p["qk"])
 pairwithin=((nn/n[:,None])**2*qg).sum(1)
 pairbetween=np.maximum(0,(k/n)**2*p["qk"]-pairwithin)
 pairunknown=np.maximum(0,p["total"]-pairwithin-pairbetween)
 ck("full_pair_Q_identity",pairwithin+pairbetween+pairunknown-p["total"])
 return {"known_within":within,"known_between":between,"known_between_fraction":np.divide(between,p["qk"],out=np.zeros_like(between),where=p["qk"]>1e-12),"pair_within":pairwithin,"pair_between":pairbetween,"pair_unknown":pairunknown,"unknown_pair_fraction":1-(k/n)**2,"guild_richness":(nn>0).sum(1),"guild_counts":nn}
def weight(d,b=5):
 w=np.zeros(len(d));reg=sorted(d.region.unique())
 for rg in reg:
  i=np.flatnonzero(d.region.to_numpy()==rg);v,_=block_weights(d.iloc[i],b);w[i]=v/len(reg)
 ck("weight",w.sum()-1.)
 return w
def summary(d,vals,b=5):
 w=weight(d,b);rg={}
 for reg in sorted(d.region.unique()):
  i=np.flatnonzero(d.region.to_numpy()==reg);v,ids=block_weights(d.iloc[i],b)
  rg[reg]={"cells":len(i),"blocks":len(set(ids)),**{k:float(v@x[i]) for k,x in vals.items()}}
 return {"equal_region":{k:float(w@x) for k,x in vals.items()},"regions":rg}
def audit_part(p,q):
 m=p["m"];zg=p["z"];g=p["g"]
 for j in np.linspace(0,m.shape[0]-1,min(40,m.shape[0]),dtype=int):
  ii=m.getrow(j).indices;v=zg[ii];gg=g[ii];D=((v[:,None,:]-v[None,:,:])**2).sum(2)
  kn=(gg[:,None]!="")&(gg[None,:]!="");same=gg[:,None]==gg[None,:]
  ck("direct_total",D.mean()-p["total"][j])
  ck("direct_pair",np.array([(D*kn*same).mean(),(D*kn*~same).mean(),(D*~kn).mean()])-np.array([q["pair_within"][j],q["pair_between"][j],q["pair_unknown"][j]]))
  if (gg!="").any():
   v=v[gg!=""];gg=gg[gg!=""];mu=v.mean(0);wi=0.;be=0.
   for h in set(gg):
    vv=v[gg==h];w=len(vv)/len(v);wi+=2*w*np.var(vv,axis=0).sum();be+=2*w*((vv.mean(0)-mu)**2).sum()
   ck("direct_ANOVA",np.array([wi,be])-np.array([q["known_within"][j],q["known_between"][j]]))
def select(d,ps,mincov):
 mask=np.ones(len(d),bool)
 for p in ps:mask&=(p["k"]>=3)&(p["coverage"]>=mincov)&(p["qk"]>1e-12)
 info={};keep=np.zeros(len(d),bool)
 for rg in sorted(d.region.unique()):
  a=d.region.to_numpy()==rg;i=np.flatnonzero(a&mask);nb=len(set(block_weights(d.iloc[i],5)[1])) if len(i) else 0
  ok=len(i)>=30 and nb>=5
  if ok:keep|=a&mask
  info[rg]={"all":int(a.sum()),"matched":len(i),"blocks":nb,"eligible":ok}
 return keep,info
def metrics(p,q):
 return {"richness":p["n"],"classified_richness":p["k"],"coverage":p["coverage"],"total_Q":p["total"],"known_Q":p["qk"],"known_within":q["known_within"],"known_between":q["known_between"],"known_between_fraction":q["known_between_fraction"],"full_pair_within":q["pair_within"],"full_pair_between":q["pair_between"],"full_pair_unknown":q["pair_unknown"],"unknown_pair_fraction":q["unknown_pair_fraction"],"guild_richness":q["guild_richness"]}
def agreement(a,b):
 if len(a)<3 or np.ptp(a)<1e-12 or np.ptp(b)<1e-12:return {"spearman":None,"top10_jaccard":None}
 n=max(1,math.ceil(len(a)/10));i=set(np.argsort(-a,kind="stable")[:n]);j=set(np.argsort(-b,kind="stable")[:n])
 return {"spearman":float(spearmanr(a,b).statistic),"top10_jaccard":len(i&j)/len(i|j),"mean_abs_difference":float(np.mean(abs(a-b)))}
rows=[];report51={"source":{"guild_codes":dict(collections.Counter(gm.values())),"full_roster":len(names),"full_classified":int((guild!="").sum()),"paired_roster":len(ci),"paired_classified":int((guild[ci]!="").sum()),"source_census_checks":census_checks,"source_sha256":hashlib.sha256(raw).hexdigest()},"settings":{},"null":{},"transfer":{}}
pd.DataFrame({"species":names,"family":family,"guild_source_code":guild,"AR_z":z[:,0],"WL_z":z[:,1],"paired_candidate":np.isin(np.arange(len(names)),ci)}).to_csv(out/"species_mapping.csv",index=False)
sets={}
for mode,mask0,idx0,ms in [("paired_primary",primary,ci,rawmaps["primary"]),("paired_strict",strict,ci,rawmaps["strict_known"]),("full_PHYLACINE",np.ones(len(df0),bool),np.arange(len(names)),[Mbase.toarray().astype(bool)])]:
 d=df0.loc[mask0].reset_index(drop=True);ps=[prep(m[mask0],idx0) for m in ms];qs=[partition(p) for p in ps];nms=["PHYLACINE","MDD"][:len(ps)]
 ans={"parents":len(d),"native_profiles":int(d.native_n.sum()),"all_cells":{},"conditional":{}}
 for nm,p,q in zip(nms,ps,qs):
  audit_part(p,q);active=np.asarray(p["m"].sum(0)).ravel()>0
  ans["all_cells"][nm]={"mapped_taxa":int(active.sum()),"classified_taxa":int((active&p["known"]).sum()),"incidences":int(p["n"].sum()),"classified_incidences":int(p["k"].sum()),"summary":summary(d,metrics(p,q))}
  for j in range(len(d)):
   rows.append({"support":mode,"source":nm,"region":d.region.iloc[j],"row":int(d.row.iloc[j]),"col":int(d.col.iloc[j]),**{k:float(v[j]) for k,v in metrics(p,q).items()}})
 for threshold in [0.,.5,.75]:
  sel,info=select(d,ps,threshold);a={"support":info,"parents":int(sel.sum()),"native_profiles":int(d.loc[sel,"native_n"].sum()),"maps":{}}
  if sel.any():
   dd=d.loc[sel].reset_index(drop=True)
   for nm,p,q in zip(nms,ps,qs):
    active=np.asarray(p["m"][sel].sum(0)).ravel()>0
    a["maps"][nm]={"mapped_taxa":int(active.sum()),"classified_taxa":int((active&p["known"]).sum()),"summary":summary(dd,{k:v[sel] for k,v in metrics(p,q).items()}),"block10":summary(dd,{k:v[sel] for k,v in metrics(p,q).items()},10)["equal_region"]}
   if len(ps)==2:
    a["agreement"]={k:agreement(metrics(ps[0],qs[0])[k][sel],metrics(ps[1],qs[1])[k][sel]) for k in ["known_Q","known_within","known_between","known_between_fraction","coverage"]}
  ans["conditional"][str(threshold)]=a
  if threshold==.5 and sel.any():sets[mode]=(d,ps,qs,sel)
 report51["settings"][mode]=ans
 print("B51_SUPPORT",mode,json.dumps({"all_cells":{k:{a:b for a,b in v.items() if a!="summary"} for k,v in ans["all_cells"].items()},"conditional":{k:{"parents":v["parents"],"support":v["support"]} for k,v in ans["conditional"].items()}}),flush=True)
# Fixed family-conditioned label randomization, on exact shared primary eligible cells.
if "paired_primary" in sets:
 d,ps,qs,sel=sets["paired_primary"];dd=d.loc[sel].reset_index(drop=True);w=weight(dd)
 pp=[prep(p["m"][sel].toarray(),p["idx"]) for p in ps];g=pp[0]["g"]
 active=np.logical_or.reduce([np.asarray(p["m"].sum(0)).ravel()>0 for p in pp])
 groups=[np.flatnonzero((pp[0]["f"]==f)&(g!="")&active) for f in sorted(set(pp[0]["f"]))]
 groups=[i for i in groups if len(set(g[i]))>1]
 choices=math.prod(math.factorial(len(i))//math.prod(math.factorial(v) for v in collections.Counter(g[i]).values()) for i in groups)
 obs=np.array([w@partition(p)["known_between_fraction"] for p in pp])
 ck("null_observed",obs-np.array([w@q["known_between_fraction"][sel] for q in qs]))
 if choices>=20:
  rng=np.random.default_rng(20261205);vals=[];seen=set()
  for j in range(999):
   gp=g.copy()
   for i in groups:gp[i]=rng.permutation(g[i]);assert collections.Counter(gp[i])==collections.Counter(g[i])
   seen.add(tuple(gp));vals.append([w@partition(p,gp)["known_between_fraction"] for p in pp])
  v=np.asarray(vals);mu=v.mean(0);sd=v.std(0)
  if np.all(sd>1e-12):
   t=(obs-mu)/sd;mx=np.max((v-mu)/sd,axis=1)
   report51["null"]={"gate":"eligible","movable_taxa":sum(len(i) for i in groups),"families":len(groups),"assignments":str(choices),"distinct_draws":len(seen),"observed":obs.tolist(),"mean":mu.tolist(),"q025":np.quantile(v,.025,axis=0).tolist(),"q975":np.quantile(v,.975,axis=0).tolist(),"p_upper":((1+(v>=obs).sum(0))/1000).tolist(),"p_maxT":((1+(mx[:,None]>=t).sum(0))/1000).tolist()}
  else:report51["null"]={"gate":"constant_null","assignments":str(choices),"observed":obs.tolist()}
  pd.DataFrame(v,columns=["PHYLACINE","MDD"]).to_csv(out/"family_null.csv",index=False)
 else:report51["null"]={"gate":"insufficient_assignments","assignments":str(choices),"observed":obs.tolist()}
 # held-region guild moment reconstruction
 for nm,p in zip(["PHYLACINE","MDD"],pp):
  m=p["m"][:,p["known"]];zz=p["z"][p["known"]];gg=p["g"][p["known"]];ff=p["f"][p["known"]];rgs=dd.region.to_numpy();ans={}
  for rg in sorted(set(rgs)):
   train=np.flatnonzero(rgs!=rg);test=np.flatnonzero(rgs==rg)
   if not len(train):continue
   donor=np.asarray(m[train].sum(0)).ravel()>0;target=np.asarray(m[test].sum(0)).ravel()>0
   if donor.sum()<3:continue
   wt=weight(dd.iloc[train]);we=weight(dd.iloc[test]);y=p["qk"];sd=float(np.sqrt(wt@((y[train]-wt@y[train])**2)))
   if sd<=1e-12:continue
   X=np.c_[zz,zz*zz];pool=X[donor].mean(0);k=np.asarray(m[test].sum(1)).ravel();rr={}
   for model in ["N","F","G","FG"]:
    moment=[];fallback=[]
    for j in range(len(zz)):
     mask=donor.copy()
     if model in ["F","FG"]:mask&=ff==ff[j]
     if model in ["G","FG"]:mask&=gg==gg[j]
     fb=not mask.any()
     if fb and model=="FG":mask=donor&(ff==ff[j])
     if not mask.any():mask=donor.copy()
     moment.append(X[mask].mean(0));fallback.append(float(fb))
    moment=np.asarray(moment);v=(m[test]@moment)/k[:,None];pred=np.maximum(0,2*(v[:,2:]-v[:,:2]**2).sum(1))
    for j in np.linspace(0,len(test)-1,min(10,len(test)),dtype=int):
     ix=m.getrow(test[j]).indices;v0=moment[ix].mean(0);ck("donor_mixture",pred[j]-2*(v0[2:]-v0[:2]**2).sum())
    mse=float(we@((pred-y[test])**2));rho=None if np.ptp(pred)<1e-12 else float(spearmanr(pred,y[test]).statistic)
    rr[model]={"normalized_MSE":mse/sd**2,"MAE":float(we@abs(pred-y[test])),"spearman":rho,"fallback_incidence_fraction":float(we@(m[test]@np.array(fallback)/k))}
   ans[rg]={"cells":len(test),"donor_taxa":int(donor.sum()),"target_taxa":int(target.sum()),"overlap":int((donor&target).sum()),"models":rr}
  report51["transfer"][nm]={"regions":ans,"mean_normalized_MSE":{k:float(np.mean([r["models"][k]["normalized_MSE"] for r in ans.values()])) for k in ["N","F","G","FG"]} if ans else {}}
else:report51["null"]={"gate":"no_paired_primary_support"}
pd.DataFrame(rows).to_csv(out/"parent_guild_fd.csv.gz",index=False,compression={"method":"gzip","mtime":0})
report51["parent_rows"]=len(rows);report51["audit"]=a51
report51["limits"]="Potential mapped assemblages only, independently assigned nominal guilds with incomplete coverage; no actual height allocation or calibrated vertical FD. Unknown pairs separate, no imputation. Spatial reconstruction uses overlapping donor taxa; not independent species prediction."
(out/"result.json").write_text(json.dumps(report51,indent=2,allow_nan=False))
print("B51_RESULT",json.dumps(report51,allow_nan=False),flush=True)
