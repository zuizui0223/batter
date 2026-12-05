import pathlib,hashlib
base=pathlib.Path(__file__).with_name("stage_b52_broad_strategy_fd.py")
bb=base.read_bytes();assert hashlib.sha1(b"blob "+str(len(bb)).encode()+b"\0"+bb).hexdigest()=="1f0f3378cc7c96691595448c960205abd839eb41"
pre=bb.decode().split("\nsm=[]",1);assert len(pre)==2
exec(compile(pre[0],str(base),"exec"),globals())
from scipy.stats import spearmanr
raw=(root/"afro.zip").read_bytes()
assert len(raw)==97758 and hashlib.md5(raw).hexdigest()=="6e9870a4801695a53f4eb1fb130d8ee0" and sha(raw)=="1635591523c08c3560bf5f2f81d0f7184c8ae7dcb54552601bbc709ae820e7d1"
domains={"habitat":["Clutter","Clutter_Edge","Open"],"space":["Ground","Aerial","Vegetation","Aquatic"],"method":["Flycatching","Gleaning","Hawking","Trawling","Hovering","Perching"],"trophic":["Insectivorous","Frugivorous","Nectarivorous","Carnivorous"]}
filemap={"habitat":"foraging_habitat","space":"feeding_space","method":"feeding_strategy","trophic":"trophic_guild"}
keys=["Code","Class","Order","Suborder","Family","Subfamily","Genus","Species","SpeciesEpithet"]
with zipfile.ZipFile(io.BytesIO(raw)) as az:
 assert az.testzip() is None
 files=[n for n in az.namelist() if n.endswith(".csv")];assert len(files)==11
 tabs={};encodings={}
 for n in files:
  bb0=az.read(n)
  try: ss0=bb0.decode("utf-8-sig");encodings[n]="utf-8-sig"
  except UnicodeDecodeError: ss0=bb0.decode("cp1252");encodings[n]="cp1252"
  tt=pd.read_csv(io.StringIO(ss0),dtype=str,keep_default_na=False)
  assert len(tt)==320 and tt.Code.is_unique and tt.SpeciesEpithet.is_unique
  assert (tt.Order=="Chiroptera").all()
  tabs[pathlib.Path(n).stem.removeprefix("AfroBaT_")]=tt.set_index("Code").sort_index()
ref=tabs["morphology"]
# Original source diagnosis: quarantine all non-format taxonomy conflicts, do not choose a spelling.
quarantine=set();name_conflicts=[]
for tab,t in tabs.items():
 assert t.index.equals(ref.index)
 bad=t.SpeciesEpithet.map(norm)!=(t.Genus+"_"+t.Species).map(norm)
 cross_bad=(t[keys[1:]]!=ref[keys[1:]]).any(axis=1)
 for k in t.index[bad|cross_bad]:
  quarantine.add(k)
  name_conflicts.append({"table":tab,"code":k,"genus":t.loc[k,"Genus"],"species":t.loc[k,"Species"],"name":t.loc[k,"SpeciesEpithet"],"name_mismatch":bool(bad.loc[k]),"field_differences":{a:[str(ref.loc[k,a]),str(t.loc[k,a])] for a in keys[1:] if ref.loc[k,a]!=t.loc[k,a]}})
# Full-key diagnostic, not only the four scientific-name fields previously examined.
print("B53_TAXONOMIC_DIAGNOSTIC",json.dumps({"quarantine":sorted(quarantine),"conflicts":name_conflicts}),flush=True)
assert {"YIN040003002","YIN050003001","YAN070109001","YAN070301007"}<=quarantine
assert len(quarantine)<=16,"more than 5% of source taxonomy keys conflict: stop before modelling"
for t in tabs.values():
 keep=~t.index.isin(quarantine)
 assert t.loc[keep,keys[1:]].equals(ref.loc[keep,keys[1:]])
 assert (t.loc[keep,"SpeciesEpithet"].map(norm)==(t.loc[keep,"Genus"]+"_"+t.loc[keep,"Species"]).map(norm)).all()
an=ref.SpeciesEpithet.map(norm).to_numpy();assert len(set(an))==320
afidx={n:i for i,n in enumerate(an) if ref.index[i] not in quarantine}
align=np.array([afidx.get(n,-1) for n in names]);matched=align>=0
records={};scoremat={};census={}
for dom,cols in domains.items():
 t=tabs[filemap[dom]][cols];v=t.apply(pd.to_numeric,errors="coerce").to_numpy(float)
 valid=np.isfinite(v)
 assert np.isin(v[valid],[0,1,2]).all()
 assert all(x in ("NA","") for x in t.to_numpy()[~valid]),dom
 complete=valid.all(1);zero=complete&(np.nansum(v,axis=1)==0);ok=complete&~zero
 X=np.full((len(names),len(cols)),np.nan);X[matched]=v[align[matched]]
 mask=np.zeros(len(names),bool);mask[matched]=ok[align[matched]]
 scoremat[dom]=(X,mask)
 census[dom]={"source_complete":int(complete.sum()),"source_all_zero":int(zero.sum()),"source_usable":int(ok.sum()),"column_nonmissing":dict(zip(cols,valid.sum(0).tolist())),"LSA_usable":int(mask.sum()),"COMBINE_LSA_usable":int((mask&(strategy!="")).sum()),"patterns":dict(collections.Counter("".join(map(str,a.astype(int))) for a in v[ok]))}
 records[dom]={"columns":cols,"source_scores":v,"source_usable":ok}
# Source overlap table, no unverified category equivalence.
cross={}
for s in sorted(set(strata)-{""}):
 ix=(strata==s)&scoremat["space"][1];X=scoremat["space"][0][ix]
 cross[s]={"species":int(ix.sum()),"counts":{c:{str(k):int((X[:,j]==k).sum()) for k in [0,1,2]} for j,c in enumerate(domains["space"])}}
rawar=pd.to_numeric(ref.W_aspect_ratioU_mean,errors="coerce").to_numpy(float);rawwl=pd.to_numeric(ref.W_loadingU_mean,errors="coerce").to_numpy(float)
morphok=np.isfinite(rawar)&np.isfinite(rawwl)&(rawar>0)&(rawwl>0)
morph={"source_positive_unsexed_means_both":int(morphok.sum()),"LSA_exact_overlap_both":int((matched&morphok[np.maximum(align,0)]).sum())}
for axis,values,j in [("AR",rawar,0),("WL",rawwl,1)]:
 ii=matched&np.isfinite(values[np.maximum(align,0)])&(values[np.maximum(align,0)]>0)
 morph[axis]={"source_positive":int((np.isfinite(values)&(values>0)).sum()),"overlap":int(ii.sum()),"spearman":float(spearmanr(z[ii,j],values[align[ii]]).statistic) if ii.sum()>=3 else None}
family_disagree=[{"species":n,"PHYLACINE":str(family[i]),"AfroBaT":str(ref.Family.iloc[align[i]])} for i,n in enumerate(names) if matched[i] and str(family[i]).casefold()!=str(ref.Family.iloc[align[i]]).casefold()]
source53={"Afro_species":len(an),"encodings":encodings,"quarantined_codes":sorted(quarantine),"taxonomically_eligible":320-len(quarantine),"name_conflicts":name_conflicts,"LSA_exact":int(matched.sum()),"COMBINE_LSA_Afro":int((matched&(strategy!="")).sum()),"family_disagreements":family_disagree,"domains":census,"cross_tab_COMBINE_stratum_Afro_space":cross,"morphology":morph,"source_sha256":sha(raw),"B44_census_checks":census_checks}
rows=[]
for i,n in enumerate(an):
 j=np.flatnonzero(names==n);q=int(j[0]) if len(j) and ref.index[i] not in quarantine else None
 rr={"species":n,"source_code":str(ref.index[i]),"taxonomic_quarantine":bool(ref.index[i] in quarantine),"Afro_family":str(ref.Family.iloc[i]),"LSA_match":q is not None,"COMBINE_strategy":str(strategy[q]) if q is not None else "","Jung_code":str(jung[q]) if q is not None else ""}
 for dom,v in records.items():rr[dom]=[int(x) if np.isfinite(x) else None for x in v["source_scores"][i]]
 rows.append(rr)
(out/"species_source_mapping.json").write_text(json.dumps(rows,indent=2,allow_nan=False))
print("B53_SOURCE",json.dumps(source53),flush=True)
audit53={"checks":0,"max_error":{}}
def chk(k,x,tol=1e-9):
 e=float(np.max(np.abs(x))) if np.size(x) else 0.;audit53["checks"]+=1;audit53["max_error"][k]=max(audit53["max_error"].get(k,0.),e);assert e<tol,(k,e)
def onehot(v):
 return np.column_stack([v==k for k in sorted(set(v))]).astype(float)
def weights53(ix,equal=False):
 if equal:return np.full(len(ix),1/len(ix))
 w=np.zeros(len(ix));f=family[ix];g=genus[ix]
 for k in sorted(set(f)):
  a=f==k;gg=sorted(set(g[a]))
  for l in gg:
   b=a&(g==l);w[b]=1/(len(set(f))*len(gg)*int(b.sum()))
 chk("weight",w.sum()-1.)
 return w
def cv53(ix,X,holding,pen=.05,eq=False):
 f=family[ix];g=genus[ix];co=strategy[ix];y=z[ix];n=len(ix)
 C=onehot(co);F=onehot(f);X=X[ix]
 designs={"N":np.zeros((n,0)),"C":C,"F":F,"FC":np.c_[F,C],"FCD":np.c_[F,C,X],"CD":np.c_[C,X]}
 labels=g if holding=="genus" else f
 losses={m:np.full((n,2),np.nan) for m in designs};folds=[]
 for k in sorted(set(labels)):
  te=labels==k;tr=~te;assert not set(labels[te])&set(labels[tr]);audit53["checks"]+=1
  it=ix[tr];ie=ix[te];wt=weights53(it,eq);we=weights53(ie,eq);res={}
  for m,D in designs.items():
   a=D[tr];b=D[te];mu=wt@a;sd=np.sqrt(wt@((a-mu)**2));v=sd>1e-12
   # Omit all train-constant columns, including categories absent in training.
   A=np.c_[np.ones(len(it)),(a[:,v]-mu[v])/sd[v]];B=np.c_[np.ones(len(ie)),(b[:,v]-mu[v])/sd[v]]
   w=np.sqrt(wt);reg=np.r_[0.,np.repeat(pen,int(v.sum()))]
   coef=np.linalg.solve(A.T@(wt[:,None]*A)+np.diag(reg),A.T@(wt[:,None]*y[tr]))
   cf=np.linalg.lstsq(np.vstack([A*w[:,None],np.diag(np.sqrt(reg))]),np.vstack([y[tr]*w[:,None],np.zeros((len(reg),2))]),rcond=None)[0]
   chk("ridge_independent",coef-cf)
   pr=B@coef;L=(pr-y[te])**2;losses[m][te]=L
   direct=np.array([sum(we[j]*float((pr[j,a]-y[te][j,a])**2) for j in range(len(ie))) for a in range(2)])
   chk("direct_loss",we@L-direct)
   res[m]=(we@L).tolist()
  folds.append({"held":str(k),"train_species":len(it),"test_species":len(ie),"test_coarse_known_fraction":float(we@np.isin(co[te],co[tr]).astype(float)),"test_family_known_fraction":float(we@np.isin(f[te],f[tr]).astype(float)),"loss":res})
 w=weights53(ix,eq);mean={m:(w@v).tolist() for m,v in losses.items()}
 assert all(np.isfinite(v).all() for v in losses.values())
 pairs=[("N","C"),("N","F"),("F","FC"),("FC","FCD"),("C","CD")]
 gains={}
 for a,b in pairs:
  d=np.asarray(mean[a])-np.asarray(mean[b]);fd=[float(np.mean(np.array(r["loss"][a])-np.array(r["loss"][b]))) for r in folds]
  gains[a+"_"+b]={"joint":float(d.mean()),"axes":d.tolist(),"positive_folds":sum(v>0 for v in fd),"folds":len(fd)}
 return {"loss_axes":mean,"joint_MSE":{m:float(np.mean(v)) for m,v in mean.items()},"gains":gains,"folds":folds}
def support53(ix):
 return {"species":len(ix),"genera":len(set(genus[ix])),"families":len(set(family[ix]))}
def ok53(ix):
 s=support53(ix);return s["species"]>=20 and s["genera"]>=5 and s["families"]>=3
report53={"source":source53,"species_models":{},"maps":{},"null":{}}
for dom,(X,mask) in scoremat.items():
 ix=np.flatnonzero(mask&(strategy!=""));ans={"support":support53(ix)}
 if not ok53(ix):ans["gate"]="support_stop";report53["species_models"][dom]=ans;continue
 ans["gate"]="eligible"
 for tag,ind,A,pen,eq in [("primary",ix,X,.05,False),("ridge01",ix,X,.01,False),("ridge20",ix,X,.2,False),("typical",ix,(X==2).astype(float),.05,False),("any",ix,(X>0).astype(float),.05,False),("exact_IUCN",ix[exact[ix]],X,.05,False),("equal_species",ix,X,.05,True)]:
  if not ok53(ind):ans[tag]={"gate":"support_stop","support":support53(ind)};continue
  ans[tag]={"gate":"eligible","support":support53(ind),"held_genus":cv53(ind,A,"genus",pen,eq),"held_family":cv53(ind,A,"family",pen,eq)}
 p=ans["primary"];g=p["held_genus"]["gains"]["FC_FCD"]
 ans["screen"]=bool(g["joint"]>.01 and g["positive_folds"]/g["folds"]>=.6 and p["held_family"]["gains"]["C_CD"]["joint"]>0 and all(v["held_genus"]["gains"]["FC_FCD"]["joint"]>0 for k,v in ans.items() if isinstance(v,dict) and k!="support" and v.get("gate")=="eligible"))
 report53["species_models"][dom]=ans
 print("B53_SPECIES",dom,json.dumps({"support":ans["support"],"screen":ans["screen"],"primary_genus":p["held_genus"]["gains"],"primary_family":p["held_family"]["gains"]}),flush=True)
# Map fixed Africa support; all unknowns remain in denominator.
def q53(M,V):
 n=np.maximum(np.asarray(M.sum(1)).ravel(),1)
 return np.maximum(0,2*((M@(V*V))/n[:,None]-((M@V)/n[:,None])**2).sum(1))
def within53(M,V,g):
 nn=np.maximum(np.asarray(M.sum(1)).ravel(),1);tot=np.zeros(M.shape[0])
 for c in sorted(set(g)):
  j=g==c;tot+=np.asarray(M[:,j].sum(1)).ravel()/nn*q53(M[:,j],V[j])
 return tot
def map_prep(M,ix,dom):
 X,mask=scoremat[dom];ok=mask[ix]&(strategy[ix]!="");M=sparse.csr_matrix(M.astype(float));n=np.asarray(M.sum(1)).ravel();K=M[:,ok];k=np.asarray(K.sum(1)).ravel();V=z[ix][ok];f=family[ix][ok];co=strategy[ix][ok];g=np.array([str(a)+"|"+str(b) for a,b in zip(f,co)]);pattern=np.array(["".join(map(str,v.astype(int))) for v in X[ix][ok]]);q=q53(K,V);w0=within53(K,V,g);g1=np.array([a+"|"+b for a,b in zip(g,pattern)]);w1=within53(K,V,g1);extra=w0-w1
 assert np.min(extra)>=-1e-9;extra=np.maximum(extra,0)
 full=q53(M,z[ix]);unknown=full-(k/n)**2*q
 assert np.min(unknown)>=-1e-9
 for j in np.linspace(0,len(n)-1,min(30,len(n)),dtype=int):
  v=z[ix][M.getrow(j).indices];chk("direct_full_pair",((v[:,None,:]-v[None,:,:])**2).sum(2).mean()-full[j])
  jj=K.getrow(j).indices
  if len(jj):
   v=V[jj];mu=v.mean(0);chk("direct_known_pair",((v[:,None,:]-v[None,:,:])**2).sum(2).mean()-q[j])
   for labels,w in [(g,w0),(g1,w1)]:
    a=labels[jj];v0=sum(2*np.mean(a==c)*np.var(v[a==c],axis=0).sum() for c in set(a));chk("direct_within",v0-w[j])
  chk("extra_identity",extra[j]+w1[j]-w0[j])
 return {"M":M,"K":K,"V":V,"ix":ix[ok],"g":g,"pattern":pattern,"n":n,"k":k,"coverage":k/n,"Q":q,"full_Q":full,"unknown_Q":np.maximum(unknown,0),"base_within":w0,"fine_within":w1,"extra":extra,"extra_fraction":np.divide(extra,q,out=np.zeros_like(extra),where=q>1e-12)}
metrics=["n","k","coverage","Q","full_Q","unknown_Q","base_within","fine_within","extra","extra_fraction"]
maprows=[]
for mode,sel0,ix,mm in [("paired",primary,ci,rawmaps["primary"]),("strict",strict,ci,rawmaps["strict_known"]),("full",np.ones(len(df0),bool),np.arange(len(names)),[Mbase.toarray().astype(bool)])]:
 sel0=sel0&(df0.region.to_numpy()=="Africa");d=df0.loc[sel0].reset_index(drop=True);nms=["PHYLACINE","MDD"][:len(mm)]
 for dom in domains:
  pp=[map_prep(m[sel0],ix,dom) for m in mm];ans={"parents":len(d),"native":int(d.native_n.sum()),"all_cells":{},"settings":{}}
  for nm,p in zip(nms,pp):
   active=np.asarray(p["K"].sum(0)).ravel()>0;ww,_=block_weights(d,5)
   ans["all_cells"][nm]={"known_mapped_species":int(active.sum()),"known_incidence":int(p["k"].sum()),"mean":{m:float(ww@p[m]) for m in metrics}}
   for j,r in d.iterrows():maprows.append({"support":mode,"domain":dom,"map":nm,"row":int(r.row),"col":int(r.col),**{m:float(p[m][j]) for m in metrics}})
  for cv in [.5,0.]:
   keep=np.logical_and.reduce([(p["k"]>=3)&(p["coverage"]>=cv)&(p["Q"]>1e-12) for p in pp]);dd=d.loc[keep].reset_index(drop=True);rec={"parents":int(keep.sum()),"native":int(dd.native_n.sum())}
   if keep.sum()<30 or len(set(block_weights(dd,5)[1]))<5:rec["gate"]="support_stop";ans["settings"][str(cv)]=rec;continue
   rec["gate"]="eligible";rec["blocks"]=len(set(block_weights(dd,5)[1]));rec["means"]={}
   for nm,p in zip(nms,pp):
    rec["means"][nm]={str(gr):{m:float(block_weights(dd,gr)[0]@p[m][keep]) for m in metrics} for gr in [5,10]}
   if len(pp)==2:rec["agreement"]=agreement(pp[0]["extra_fraction"][keep],pp[1]["extra_fraction"][keep])
   ans["settings"][str(cv)]=rec
   if mode=="paired" and cv==.5:
    ww,_=block_weights(dd,5);a,b=pp;assert np.array_equal(a["ix"],b["ix"]);g=a["g"];pat=a["pattern"]
    active=np.logical_or.reduce([np.asarray(p["K"][keep].sum(0)).ravel()>0 for p in pp]);groups=[np.flatnonzero((g==s)&active) for s in sorted(set(g))]
    groups=[j for j in groups if len(set(pat[j]))>1]
    choices=math.prod(math.factorial(len(j))//math.prod(math.factorial(v) for v in collections.Counter(pat[j]).values()) for j in groups)
    obs=np.array([ww@p["extra_fraction"][keep] for p in pp])
    def stat(pat0):
     v=np.array([a+"|"+b for a,b in zip(g,pat0)])
     return np.array([ww@(np.maximum(0,p["base_within"][keep]-within53(p["K"][keep],p["V"],v))/p["Q"][keep]) for p in pp])
    chk("null_observed",obs-stat(pat))
    nr={"assignments":str(choices),"movable_taxa":sum(map(len,groups)),"groups":len(groups),"observed":obs.tolist()}
    if choices>=20:
     rng=np.random.default_rng(20261205);vals=[];seen=set()
     for j in range(999):
      p0=pat.copy()
      for ii in groups:p0[ii]=rng.permutation(pat[ii]);assert collections.Counter(p0[ii])==collections.Counter(pat[ii])
      seen.add(tuple(p0));vals.append(stat(p0))
     v=np.array(vals);mu=v.mean(0);sd=v.std(0)
     nr.update(null_mean=mu.tolist(),distinct_draws=len(seen),q025=np.quantile(v,.025,axis=0).tolist(),q975=np.quantile(v,.975,axis=0).tolist())
     if np.all(sd>1e-12):
      mt=np.max((v-mu)/sd,axis=1);nr.update(gate="eligible",p_upper=((1+(v>=obs).sum(0))/1000).tolist(),p_maxT=((1+(mt[:,None]>=(obs-mu)/sd).sum(0))/1000).tolist())
     else:nr["gate"]="constant_null"
     pd.DataFrame(v,columns=nms).to_csv(out/("null_"+dom+".csv"),index=False)
    else:nr["gate"]="insufficient_assignments"
    report53["null"][dom]=nr
  report53["maps"][mode+"_"+dom]=ans
pd.DataFrame(maprows).to_csv(out/"parent_fine_strategy.csv.gz",index=False,compression={"method":"gzip","mtime":0})
report53["audit"]=audit53;report53["map_rows"]=len(maprows)
report53["limits"]="Exact matched African trait compilations; no family descriptions treated as independent measures. Potential range assemblies, coarse coverage attrition, no observed vertical layer use; no claim independent species-level field records."
(out/"result.json").write_text(json.dumps(report53,indent=2,allow_nan=False))
# Compact log while retaining full artifact.
compact={**report53,"species_models":{d:{**a,**{k:{**v,**{h:{i:j for i,j in v[h].items() if i!="folds"} for h in ["held_genus","held_family"] if h in v}} for k,v in a.items() if isinstance(v,dict) and "gate" in v}} for d,a in report53["species_models"].items()}}
print("B53_RESULT",json.dumps(compact,allow_nan=False),flush=True)
