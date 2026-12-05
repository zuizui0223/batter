import pathlib,hashlib,xml.etree.ElementTree as ET,re
base=pathlib.Path(__file__).with_name("stage_b55_global_lineage_turnover.py")
bb=base.read_bytes();assert hashlib.sha1(b"blob "+str(len(bb)).encode()+b"\0"+bb).hexdigest()=="00f6df7d4ce397914da189aee0b7ae0585417b61"
prefix=bb.decode().split('\nsrc={"range_cache_sha256"',1);assert len(prefix)==2
exec(compile(prefix[0],str(base),"exec"),globals())
assert known.sum()==1035 and len(names)==1141
lookup={s:i for i,s in enumerate(names)}
def gitblob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
wraw=member("trait.zip","fa45d435204439bd4600143540bc6960e0b814405cec938c3275c19ebbd2fb09","primary_LSA_physical.csv","99a19c169e18a0bafa4a518b7f844b56d2fe846cac13d5c035f4eae562a74c7b")
t=pd.read_csv(io.BytesIO(wraw));assert len(t)==280 and t["scientificName.iucn"].is_unique
braw=(root/"digits.csv").read_bytes();assert gitblob(braw)=="dad26417db5402ef2dbfe41e6e4da4d38b3e62e6"
bt=pd.read_csv(io.BytesIO(braw));assert len(bt)==97 and bt.species.is_unique and (bt.flag!="ok").sum()==9 and bt.n.sum()==1512
jraw=(root/"guild.docx").read_bytes();assert len(jraw)==60975 and sha(jraw)=="55fed8f42f9c7a5bb0985973b14eddbf2ce98482abf914abc239975d023adbae"
ns={"w":"http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
with zipfile.ZipFile(io.BytesIO(jraw)) as zz:
 assert zz.testzip() is None
 rt=ET.fromstring(zz.read("word/document.xml"))
tab=rt.findall(".//w:tbl",ns)[0]
table=[[" ".join(x.text or "" for x in tc.findall(".//w:t",ns)).strip() for tc in tr.findall("w:tc",ns)] for tr in tab.findall("w:tr",ns)]
assert table[0][:11]==["Genus","species","Dataset","Guild","R","FA","W","WL","AR","EO","CD"]
jr=[];jcount=C.Counter();jseen=C.Counter()
for r in table[1:]:
 if len(r)<2 or not re.fullmatch("[A-Z][a-z]+",r[0]) or not re.fullmatch("[a-z][a-z-]+",r[1]):continue
 name=norm(r[0]+"_"+r[1]);jseen[name]+=1
 if len(r)!=12 or not r[11].strip():jcount["ambiguous_row_or_reference"]+=1;continue
 try:
  v=[float(r[9]),float(r[10])]
  if not np.isfinite(v).all() or min(v)<=0:raise ValueError
 except ValueError:jcount["nonpositive_or_nonnumeric"]+=1;continue
 jr.append({"species":name,"EO":v[0],"CD":v[1],"references":r[11]})
assert len(jseen)==167
jt=pd.DataFrame([x for x in jr if jseen[x["species"]]==1])
jcount["duplicate_labels"]=sum(v for k,v in jseen.items() if v!=1)
def aligned(names0,values,mask=None,scale=None):
 names0=[norm(x) for x in names0];values=np.asarray(values,float)
 assert len(names0)==len(set(names0))
 mask=np.ones(len(names0),bool) if mask is None else np.asarray(mask,bool)
 good=mask&np.isfinite(values).all(1)&(values>0).all(1)
 raw=np.full((len(names),2),np.nan)
 for j,n in enumerate(names0):
  if good[j] and n in lookup:raw[lookup[n]]=values[j]
 ok=np.isfinite(raw).all(1);a=np.log(raw)
 if scale is None:mu=a[ok].mean(0);sd=a[ok].std(0)
 else:mu,sd=scale
 assert (sd>0).all()
 return (a-mu)/sd,raw,ok,(mu,sd)
phy,pr,pm,ps=aligned(t["scientificName.iucn"],t[["AR","WL_N_m2"]].to_numpy(float))
digvals=bt[["LD3","LD5"]].to_numpy(float)/bt.FL.to_numpy(float)[:,None]
bone,br,bm,bs=aligned(bt.species,digvals,bt.flag=="ok")
blit,blr,blm,_=aligned(bt.species,digvals,scale=bs)
b2=np.zeros(len(names),bool)
for s,nn in zip(bt.species,bt.n):
 if norm(s) in lookup:b2[lookup[norm(s)]]=nn>=2
aco,ar,am,acs=aligned(jt.species,jt[["EO","CD"]].to_numpy(float))
domains={"physical":phy,"skeletal":bone,"sensory":aco,"coarse":Z0}
source={"range_taxa":len(names),"strategy_taxa":int(known.sum()),"strict_physical_rows":len(t),"digit_rows":len(bt),"digit_suspect":int((bt.flag!="ok").sum()),"digit_specimens":int(bt.n.sum()),"Jung_unique_labels":len(jseen),"Jung_complete_unique_rows":len(jt),"Jung_excluded":dict(jcount),"matched":{"physical":int(pm.sum()),"skeletal":int(bm.sum()),"sensory":int(am.sum())},"matched_with_strategy":{"physical":int((pm&known).sum()),"skeletal":int((bm&known).sum()),"sensory":int((am&known).sum())},"scales":{k:{"mean_log":v[0].tolist(),"sd_log":v[1].tolist()} for k,v in [("physical",ps),("skeletal",bs),("sensory",acs)]}}
pd.DataFrame({"species":names,"family":fam,"genus":gen,"coarse":known,"AR":pr[:,0],"WL_N_m2":pr[:,1],"LD3_FL":br[:,0],"LD5_FL":br[:,1],"EO":ar[:,0],"CD":ar[:,1],"skeletal_n2":b2}).to_csv(out/"fine_trait_mapping.csv",index=False)
jt.to_csv(out/"sensory_source_rows.csv",index=False)
print("B57_SOURCE",json.dumps(source),flush=True)
def refs(z,labels,active):
 ans=np.zeros_like(z)
 for g in sorted(set(labels[active])):ans[labels==g]=z[(labels==g)&active].mean(0)
 return ans
def vc(y,w):return float(w@((y-w@y)**2).mean(1))
def centeredgram(P,w):
 m=np.asarray(P.T@w).ravel()
 return (P.T@P.multiply(w[:,None])).toarray()-np.outer(m,m)
def cov3(P,z,f,g,w,active):
 F=refs(z,f,active);G=refs(z,g,active);Y=P@z
 A=np.stack([P@F,P@(G-F),P@(z-G)],1);ck("CWM_decomp",A.sum(1)-Y)
 V=covar(A,w)/z.shape[1];ck("CWM_variance",V.sum()-vc(Y,w))
 return V,A
def cellq(P,z,lab):
 y=P@z;ss=P@(z*z).mean(1);q=2*(ss-(y*y).mean(1))
 inside=np.zeros(len(y))
 for g in sorted(set(lab)):
  j=lab==g;A=P[:,j];m=np.asarray(A.sum(1)).ravel();u=A@z[j]
  inside+=np.divide((u*u).mean(1),m,out=np.zeros_like(m),where=m>0)
 return np.maximum(0,q),np.maximum(0,2*(ss-inside))
def metric(P,z,f,g,w,d,local=False,detail=False):
 active=np.asarray(P.sum(0)).ravel()>0;Y=P@z;V,A=cov3(P,z,f,g,w,active)
 # In global mode references are cohort-global even if some species not realized.
 if not local:
  V,A=cov3(P,z,f,g,w,np.ones(len(z),bool))
 q,wf=cellq(P,z,f);qq,wg=cellq(P,z,g);ck("Q_repeat",q-qq)
 comp=np.c_[q-wf,wf-wg,wg];assert comp.min()>-1e-10
 comp=np.maximum(0,comp);ck("Q_nested",comp.sum(1)-q)
 for i in np.linspace(0,len(q)-1,min(15,len(q)),dtype=int):
  ix=P.getrow(i).indices;v=z[ix];a=((v[:,None,:]-v[None,:,:])**2).mean()
  ck("Q_direct",a-q[i])
  for labels,v0 in [(f,wf),(g,wg)]:
   L=labels[ix];s=sum(np.mean(L==k)*2*np.var(v[L==k],axis=0).mean() for k in set(L))
   ck("Q_group_direct",s-v0[i])
 meanq=float(w@q);var=vc(Y,w);p0=np.asarray(P.T@w).ravel();mix=2*float(p0@(z*z).mean(1)-((p0@z)**2).mean());ck("law_total_variance",mix-meanq-2*var)
 a=w@comp;good=q>1e-12
 cellfrac=(w[good]/w[good].sum())@(comp[good]/q[good,None]) if good.any() else None
 ans={"geo":pack(V),"Q_mean":meanq,"Q_components":a.tolist(),"Q_ratio_of_means":(a/meanq).tolist() if meanq>1e-12 else None,"Q_mean_cellwise_fraction":cellfrac.tolist() if cellfrac is not None else None,"Q_positive_weight":float(w@good),"mixture_Q":mix,"between_cell_fraction":2*var/mix if mix>1e-12 else None,"active_taxa":int(active.sum()),"active_species_variance":float(np.var(z[active],axis=0).mean())}
 if detail:
  Ag,m=grouped(d,A,w,0);v0=covar(Ag,m)/z.shape[1];ck("between_within_geo",v0.sum()+(V-v0).sum()-var);ans["between_region"]=pack(v0);ans["within_region"]=pack(V-v0)
 return ans,q,comp,Y
def setup(mask,cv,kn,gd):
 ix=np.flatnonzero(mask);K=M[:,ix];k=np.asarray(K.sum(1)).ravel()
 P=K.multiply(1/np.maximum(k,1)[:,None]).tocsr();p={"k":k,"coverage":k/n,"P":P}
 # B55 support with explicit minimum k; no outcome-driven selection.
 ok=(k>=kn)&(k/n>=cv)
 if gd:ok&=ngedi>=10
 sel=np.zeros(len(D),bool);info={}
 for r in sorted(REGIONS):
  j=ok&(rg==r);b=len(set(zip(rr[j]//8,cc[j]//8)));eligible=int(j.sum())>=100 and b>=10
  info[r]={"cells":int(j.sum()),"blocks":b,"eligible":bool(eligible)}
  if eligible:sel|=j
 return ix,k,P,sel,info
def null57(P,d,w,space,f,g):
 # Regional active pool restricted shuffles, same taxonomy across domains.
 regimes=[];observed=np.zeros((2,len(space)));expected=np.zeros_like(observed)
 for r in sorted(set(d.region)):
  j=d.region.to_numpy()==r;A=P[j];mass=float(w[j].sum());wr=w[j]/mass
  active=np.asarray(A.sum(0)).ravel()>0;A=A[:,active];Q=centeredgram(A,wr);rrr=[]
  for lev,lab in enumerate([f[active],g[active]]):
   groups=[np.flatnonzero(lab==x) for x in sorted(set(lab))]
   vals=[];ref=[];obs=[];exp=[];mob=[]
   for nm,z0 in space.items():
    z=z0[active];v=z-refs(z,lab,np.ones(len(z),bool));vals.append(v);ref.append(z)
    o=float(np.sum(v*(Q@v))/z.shape[1]);ck("null_direct",o-vc(A@v,wr));obs.append(o)
    en=0.;mv=0
    for i in groups:
     if len(i)<2:continue
     B=Q[np.ix_(i,i)];en+=(len(i)*np.trace(B)-B.sum())/(len(i)-1)*np.var(z[i],axis=0).mean()
     if len(set(map(tuple,z[i])))>1:mv+=len(i)
    exp.append(en);mob.append(mv)
   observed[lev]+=mass*np.array(obs);expected[lev]+=mass*np.array(exp);rrr.append({"groups":groups,"values":vals,"obs":obs,"expected":exp,"movable":mob})
  regimes.append({"region":r,"mass":mass,"Q":Q,"regimes":rrr})
 rng=np.random.default_rng(20261205);draws=[]
 for _ in range(999):
  s=np.zeros_like(observed)
  for r in regimes:
   Q=r["Q"]
   for lev,q in enumerate(r["regimes"]):
    perm=np.arange(len(Q))
    for j in q["groups"]:
     perm[j]=rng.permutation(j)
    assert np.array_equal(np.sort(perm),np.arange(len(Q)))
    for i,v in enumerate(q["values"]):
     z=v[perm];s[lev,i]+=r["mass"]*float(np.sum(z*(Q@z))/z.shape[1])
  draws.append(s)
 v=np.array(draws);mu=v.mean(0);sd=v.std(0);good=sd>1e-12;pv=np.full(observed.shape,np.nan)
 if good.any():
  mx=np.max(abs((v[:,good]-mu[good])/sd[good]),axis=1);pv[good]=(1+(mx[:,None]>=abs((observed[good]-mu[good])/sd[good])).sum(0))/1000
 def jsonmat(a):return [[float(x) if np.isfinite(x) else None for x in row] for row in a]
 return {"domains":list(space),"levels":["family","genus"],"observed":observed.tolist(),"expected":expected.tolist(),"obs_over_expected":jsonmat(np.divide(observed,expected,out=np.full_like(observed,np.nan),where=expected>1e-12)),"mean":mu.tolist(),"q025":np.quantile(v,.025,axis=0).tolist(),"q975":np.quantile(v,.975,axis=0).tolist(),"p_maxT":jsonmat(pv),"p_Bonferroni3":jsonmat(np.minimum(1,3*pv)),"regional":[{"region":r["region"],"levels":[{k:x[k] for k in ["obs","expected","movable"]} for x in r["regimes"]]} for r in regimes]}
def run(tag,mask,ds,cv=.25,kn=5,gd=False,mode="block",special=None,do_null=False,detail=False):
 ix,k,P,sel,info=setup(mask,cv,kn,gd);ans={"source_taxa":len(ix),"cells":int(sel.sum()),"support":info}
 if not sel.any():ans["gate"]="support_stop";return ans
 d=D.loc[sel].reset_index(drop=True);p=P[sel];w=weights(d,mode);f=fam[ix];g=gen[ix]
 space={nm:(special if nm=="skeletal" and special is not None else domains[nm])[ix] for nm in ds};assert all(np.isfinite(x).all() for x in space.values())
 ans.update(gate="eligible",regions=sorted(set(d.region)),coverage=float(w@(k[sel]/n[sel])),native=int(d.native_profiles.sum()),active=int((np.asarray(p.sum(0)).ravel()>0).sum()),domains={})
 if detail:atlas=d.copy();atlas["matched_n"]=k[sel];atlas["coverage"]=k[sel]/n[sel]
 for nm,z in space.items():
  q,Q,parts,Y=metric(p,z,f,g,w,d,detail=True);q["regional"]={}
  for r in sorted(set(d.region)):
   j=d.region.to_numpy()==r;ww=w[j]/w[j].sum()
   q["regional"][r]=metric(p[j],z,f,g,ww,d.loc[j].reset_index(drop=True),local=True)[0]
  # Marginal axes are separately reported on exactly the same roster.
  if nm=="coarse":sub={"stratum":z.reshape(-1,4,3).sum(2),"diet":z.reshape(-1,4,3).sum(1)}
  else:sub={"axis1":z[:,0:1],"axis2":z[:,1:2]}
  q["marginals"]={a:metric(p,z0,f,g,w,d)[0] for a,z0 in sub.items()}
  ans["domains"][nm]=q
  if detail:
   atlas[nm+"_Q"]=Q
   for i,c in enumerate(["between_family","between_genus","within_genus"]):atlas[nm+"_"+c]=parts[:,i]
   for j in range(Y.shape[1]):atlas[nm+"_CWM_"+str(j)]=Y[:,j]
 if detail:atlas.to_csv(out/(tag+"_atlas.csv.gz"),index=False,compression={"method":"gzip","mtime":0})
 if do_null:ans["null"]=null57(p,d,w,space,f,g)
 return ans
cohorts={"physical":(known&pm,["coarse","physical"]),"skeletal":(known&bm,["coarse","skeletal"]),"sensory":(known&am,["coarse","sensory"]),"physical_skeletal":(known&pm&bm,["coarse","physical","skeletal"]),"physical_sensory":(known&pm&am,["coarse","physical","sensory"]),"all_three":(known&pm&bm&am,["coarse","physical","skeletal","sensory"])}
report={"source":source,"cohorts":{},"audit":audit}
for tag,(mask,ds) in cohorts.items():
 r={"primary":run(tag,mask,ds,do_null=tag in ["physical","skeletal","sensory"],detail=True)}
 settings=[("min3_nocover",mask,0,3,False,"block",None),("min5_nocover",mask,0,5,False,"block",None),("coverage50",mask,.5,5,False,"block",None),("GEDI",mask,.25,5,True,"block",None),("region_cells",mask,.25,5,False,"region_cells",None),("exact_iucn",mask&exact,.25,5,False,"block",None),("no_split",mask&nos,.25,5,False,"block",None)]
 if tag=="skeletal":settings.extend([("n2",mask&b2,.25,5,False,"block",None),("literal",known&blm,.25,5,False,"block",blit)])
 for name,mm,cv,kn,gd,mo,sp in settings:r[name]=run(tag+"_"+name,mm,ds,cv,kn,gd,mo,sp)
 report["cohorts"][tag]=r
 print("B57_COHORT",tag,json.dumps(r,allow_nan=False),flush=True)
report["limits"]="Potential mapped species assemblages, incomplete fine trait rosters, two-digit ratios not individual bone measures, compiled peak/characteristic frequency not identical acoustic measurement. No actual vertical allocation or causal effects."
(out/"result.json").write_text(json.dumps(report,indent=2,allow_nan=False))
print("B57_HEAD",json.dumps({"source":source,"audit":audit},allow_nan=False),flush=True)
