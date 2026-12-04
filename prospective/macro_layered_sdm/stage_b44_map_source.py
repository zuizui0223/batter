import pathlib,hashlib
base43=pathlib.Path(__file__).with_name("stage_b43_climate_context.py")
b=base43.read_bytes();assert hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()=="3bb49713bbbf4202996b512cbe2a803aa4ca2d16"
pre=b.decode().split("\nY=community(M,H)",1);assert len(pre)==2
exec(compile(pre[0],str(base43),"exec"),globals())
from scipy.stats import spearmanr
old=json.loads(pathlib.Path(__file__).with_name("STAGE_B43_CLIMATE_CONTEXT_RESULT.json").read_text())
# Keep the fixed B42 references and original 264-column trait indices.
df0=df.copy();Mbase=M.copy();Xbase={a:x.copy() for a,x in models.items()}
parent_ix=p.copy();native_count=df0.native_n.to_numpy(int);nn=len(names)
def verify_source():
 md=npz(member("membership.zip","7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7","macro_fd_v51b_membership.npz","8629f10bcdb15537eeb4324a43668c369bba0ff5a80e4316afd2c0a812ec534e"))
 prior=json.loads(member("membership.zip","7b762f85eac7b171d523819bcf0ea198e99fdf64d1c5fcac58389dc54b0a15a7","macro_fd_v51b_support_result.json","c7f22c05567890f6a406355b19eff2beaa8f7a1503b95749d76bc7db075d536b"))
 assert sha(np.c_[E["row"],E["col"],E["region"]].astype("<i4").tobytes())==str(md["grid_sha256"])=="863ca3028a3f66eff358c9082021c9510d542fc62fee998d13ef75080954d38f"
 assert len(md["names"])==160 and len(set(md["names"]))==160
 checks=0
 for guard in ["guard24","guard12"]:
  a=md[guard];assert a.shape==(160,167361) and set(np.unique(a))=={-1,0,1}
  for i,reg in enumerate(E["regions"]):
   v=a[:,E["region"]==i]
   for j,s in enumerate(md["names"]):
    c=prior["geometry_audit"][str(s)]["cell_membership_counts"][guard[-2:]][str(reg)]
    assert {k:int(np.sum(v[j]==q)) for k,q in [("inside",1),("outside",-1),("ambiguous",0)]}==c
    checks+=3
 assert checks==5760
 return md,checks
md,census_checks=verify_source()
def normname(s):return str(s).strip().lower().replace(" ","_")
mn=np.array([normname(s) for s in md["names"]]);assert len(set(mn))==160
lookup={s:i for i,s in enumerate(mn)}
ci=np.array([i for i,s in enumerate(names) if s in lookup]);mi=np.array([lookup[names[i]] for i in ci]);assert len(ci)>0
counts={};known={}
for guard in ["guard24","guard12"]:
 a=md[guard][mi]
 counts[guard]=np.column_stack([np.bincount(iv,weights=(v[idx]==1),minlength=len(u))[parent_ix] for v in a]).astype(int)
 known[guard]=np.column_stack([np.bincount(iv,weights=(v[idx]!=0),minlength=len(u))[parent_ix] for v in a]).astype(int)
 assert np.all((counts[guard]>=0)&(counts[guard]<=known[guard])&(known[guard]<=native_count[:,None]))
 for j in np.linspace(0,len(df0)-1,60,dtype=int):
  sub=a[:,idx[iv==parent_ix[j]]]
  check("MDD_direct_inside",counts[guard][j]-(sub==1).sum(1));check("MDD_direct_known",known[guard][j]-(sub!=0).sum(1))
common80=(5*known["guard24"]>=4*native_count[:,None])&(5*known["guard12"]>=4*native_count[:,None])
common100=(known["guard24"]==native_count[:,None])&(known["guard12"]==native_count[:,None])
ph0=Mbase[:,ci].toarray().astype(bool)
assert np.array_equal(ph0,M0[ci][:,(df0.row.to_numpy()*rs[1]+df0.col.to_numpy())].T)
specs={"primary":(common80,counts["guard24"]>=2),"guard12":(common80,counts["guard12"]>=2),"one_inside":(common80,counts["guard24"]>=1),"fraction20":(common80,(counts["guard24"]>=2)&(5*counts["guard24"]>=known["guard24"])),"strict_known":(common100,counts["guard24"]>=2)}
rawmaps={a:(ph0&k0,m0&k0) for a,(k0,m0) in specs.items()}
def support(mask):
 r0={}
 for reg in sorted(df0.region.unique()):
  ix=np.flatnonzero(mask&(df0.region.to_numpy()==reg));nb=len(set(block_weights(df0.iloc[ix],5)[1])) if len(ix) else 0
  r0[reg]={"parents":len(ix),"blocks":nb,"eligible":bool(len(ix)>=100 and nb>=10)}
 keep=mask&df0.region.isin([reg for reg,v in r0.items() if v["eligible"]]).to_numpy()
 return keep,r0
mask=np.ones(len(df0),bool)
for a in ["primary","guard12","one_inside","fraction20"]:
 for mm in rawmaps[a]:mask&=mm.sum(1)>=5
primary,sc=support(mask)
strict,ss=support(primary&(rawmaps["strict_known"][0].sum(1)>=5)&(rawmaps["strict_known"][1].sum(1)>=5))
report={"source":source,"common_taxa":len(ci),"census_checks":census_checks,"source_roster":{"parents":len(df0),"native":int(native_count.sum()),"species":int(active.sum())},"support":{"primary":sc,"strict_known":ss},"settings":{},"null":{},"cv":{}}
def write():
 report["audit"]=A42
 s=json.dumps(report,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else (_ for _ in ()).throw(TypeError(type(x).__name__)))
 (out/"result.json").write_text(s+"\n");print("B44_RESULT",s,flush=True)
if len(set(df0.region[primary]))<4:
 report["gate"]={"passed":False,"reason":"common support below four regions"};write();raise SystemExit(0)
def expand(m):
 a=np.zeros((len(m),nn),bool);a[:,ci]=m;return sparse.csr_matrix(a.astype(float))
def getdesign(d,m,X):
 y=community(m,H);tot=y.sum(1);res={};des={}
 for reg in sorted(d.region.unique()):
  i=np.flatnonzero(d.region.to_numpy()==reg);w,ids=block_weights(d.iloc[i],5)
  a=X[i];mu=w@a;sd=np.sqrt(w@((a-mu)**2));assert (sd>1e-12).all()
  A=np.c_[np.ones(len(i)),(a-mu)/sd];Aw=A*np.sqrt(w)[:,None];rank=np.linalg.matrix_rank(Aw);assert rank==A.shape[1]
  L=np.linalg.pinv(Aw)[-2:]*np.sqrt(w)[None,:]
  yy=tot[i];ys=np.sqrt(w@((yy-w@yy)**2));assert (ys>1e-12).all()
  v=np.einsum("pi,ikt->tkp",L,y[i])/ys[:,None,None]
  ref=np.linalg.lstsq(Aw,(yy-w@yy)/ys*np.sqrt(w)[:,None],rcond=None)[0][-2:].T
  check("component_sum",v.sum(1)-ref)
  res[reg]={"contributions":v.tolist(),"total":v.sum(1).tolist(),"condition":float(np.linalg.cond(Aw)),"parents":len(i),"blocks":len(set(ids))}
  des[reg]=(i,w,L,ys)
 v=np.array([q["contributions"] for q in res.values()])
 return {"regional":res,"mean":v.mean(0).tolist(),"total":v.mean(0).sum(1).tolist(),"omit":{reg:np.delete(v,j,0).mean(0).tolist() for j,reg in enumerate(res)}},des,y
for a,X in Xbase.items():
 s,_,_=getdesign(df0,Mbase,X);check("B43_replay_"+a,np.array(s["mean"])-np.array(old["adjustments"][a]["mean"]))
# Source-specific richness, all other environmental columns are identical.
arms={};rows=[];nullrows=[];foldrows=[]
for label in list(specs)+["common_richness"]:
 sel=strict if label=="strict_known" else primary
 if len(set(df0.region[sel]))<4:
  report["settings"][label]={"gate":"insufficient_regions"};continue
 aa=rawmaps["primary" if label=="common_richness" else label]
 d=df0.loc[sel].reset_index(drop=True);mats=[expand(q[sel]) for q in aa]
 yy=[community(m,H).sum(1) for m in mats]
 rk=[np.asarray(m.sum(1)).ravel() for m in mats]
 agree=[]
 for j,t in enumerate(traits):
  agree.append({"trait":t,"spearman":float(spearmanr(yy[0][:,j],yy[1][:,j]).statistic),"mean_abs_difference":float(np.mean(abs(yy[0][:,j]-yy[1][:,j])))})
 inter=np.asarray(mats[0].multiply(mats[1]).sum(1)).ravel()
 s={"parents":len(d),"native":int(d.native_n.sum()),"regions":sorted(set(d.region)),"mean_jaccard":float(np.mean(inter/(rk[0]+rk[1]-inter))),"agreement":agree,"maps":{}}
 for j,nm in enumerate(["PHYLACINE","MDD"]):
  m=mats[j];x0=Xbase["Q"][sel].copy()
  s["maps"][nm]={"taxa":int((np.asarray(m.sum(0)).ravel()>0).sum()),"incidences":int(m.sum()),"mean_richness":float(rk[j].mean()),"models":{}}
  for adj in (["B","K","Q"] if label=="primary" else ["Q"]):
   X=Xbase[adj][sel].copy();X[:,0]=np.log((rk[0]+rk[1])/2 if label=="common_richness" else rk[j])
   res,des,Y=getdesign(d,m,X)
   s["maps"][nm]["models"][adj]=res
   if label=="primary":arms[nm+"_"+adj]=(d,m,X,des,Y,res)
  if label=="primary":
   for i,q in d.iterrows():
    rows.append({"source":nm,"region":q.region,"row":int(q.row),"col":int(q.col),"richness":int(rk[j][i]),"mean_AR":yy[j][i,0],"mean_WL":yy[j][i,1]})
 report["settings"][label]=s
 print("B44_SETTING",label,json.dumps({"parents":s["parents"],"agreement":s["agreement"],"Q_WL_genus":{nm:s["maps"][nm]["models"]["Q"]["mean"][1][1][0] for nm in s["maps"]}}),flush=True)
pd.DataFrame(rows).to_csv(out/"paired_parent_metrics.csv",index=False)
# Exact B43 shared permutation stream, component-only exchangeability.
rng=np.random.default_rng(20261204)
def estimate(V,m,des):
 k=np.asarray(m.sum(1)).ravel();y=(m@V)/k[:,None]
 return np.mean([(L@y[i]).T.reshape(-1,2,2)/ys[None,:,None] for i,w,L,ys in des.values()],axis=0)
for term,which in [("species",2),("genus",1)]:
 if which==2:pg=[ix for ix in gi if len(ix)>1]
 else:
  by=collections.defaultdict(list)
  for j,ix in enumerate(gi):by[(family[ix[0]],len(ix))].append(j)
  pg=[np.array(v) for v in by.values() if len(v)>1]
 vals={a:[] for a in arms}
 for start in range(0,1999,32):
  n=min(32,1999-start);arr=[]
  for j in range(n):
   v=H[:,which].copy()
   if which==2:
    for ix in pg:v[ix]=H[rng.permutation(ix),which]
   else:
    for a in pg:
     for dest,src in zip(a,rng.permutation(a)):v[gi[dest]]=H[gi[src][0],which]
   arr.append(v)
  A=np.stack(arr,axis=1).reshape(nn,-1)
  for arm,(d,m,X,des,Y,res) in arms.items():
   v=estimate(A,m,des)
   if start==0:check("null_replay",v[0]-estimate(arr[0],m,des)[0])
   vals[arm].extend(v.tolist())
 for arm,vl in vals.items():
  d,m,X,des,Y,res=arms[arm];v=np.asarray(vl);obs=np.array(res["mean"])[:,which,:]
  check("null_observed",estimate(H[:,which],m,des)[0]-obs)
  mu=v.mean(0);sd=v.std(0);assert (sd>1e-12).all()
  t=(obs-mu)/sd;mt=np.max(abs((v-mu)/sd),axis=(1,2));pa=(1+(mt[:,None,None]>=abs(t)[None,:,:]).sum(0))/2000
  report["null"].setdefault(arm,{})[term]={"draws":1999,"observed":obs.tolist(),"mean":mu.tolist(),"q025":np.quantile(v,.025,axis=0).tolist(),"q975":np.quantile(v,.975,axis=0).tolist(),"p_maxT":pa.tolist(),"deviation":t.tolist()}
  for i,q in enumerate(v):
   for j,tr0 in enumerate(traits):nullrows.append({"arm":arm,"term":term,"draw":i,"trait":tr0,"within":q[j,0],"between":q[j,1]})
pd.DataFrame(nullrows).to_csv(out/"null_paired_maps.csv",index=False)
# Primary holdout; outcome-specific training SD and same 5x5 blocks.
onames=[t+"_"+c0 for t in traits for c0 in terms]+["AR_total","WL_total"]
for arm,(d,m,X,des,Y,res) in arms.items():
 YY=np.concatenate([Y.transpose(0,2,1).reshape(len(d),6),Y.sum(1)],axis=1);p0=X.shape[1];cols0=list(range(p0-2))+[p0-1];cols1=list(range(p0));folds=[]
 for reg,(i,w,L,ys0) in des.items():
  _,ids=block_weights(d.iloc[i],5)
  for bid in sorted(set(ids)):
   it=i[ids!=bid];ie=i[ids==bid];tw,_=block_weights(d.iloc[it],5)
   a=X[it];q=X[ie];mu=tw@a;sd=np.sqrt(tw@((a-mu)**2));y=YY[it];ym=tw@y;ys=np.sqrt(tw@((y-ym)**2));assert (sd>1e-12).all() and (ys>1e-12).all()
   a=(a-mu)/sd;q=(q-mu)/sd;y=(y-ym)/ys;test=(YY[ie]-ym)/ys;loss=[]
   for cols in [cols0,cols1]:
    D=np.c_[np.ones(len(it)),a[:,cols]];Q=np.c_[np.ones(len(ie)),q[:,cols]];regu=np.r_[0,np.full(len(cols),.05)]
    beta=np.linalg.solve(D.T@(tw[:,None]*D)+np.diag(regu),D.T@(tw[:,None]*y))
    ref=np.linalg.lstsq(np.vstack([D*np.sqrt(tw)[:,None],np.diag(np.sqrt(regu))]),np.vstack([y*np.sqrt(tw)[:,None],np.zeros((len(regu),len(onames)))]),rcond=None)[0];check("ridge_direct",beta-ref)
    loss.append(np.mean((test-Q@beta)**2,axis=0))
   for j,nm in enumerate(onames):folds.append({"arm":arm,"region":reg,"block":bid,"outcome":nm,"gain":loss[0][j]-loss[1][j],"baseline":loss[0][j],"full":loss[1][j],"cells":len(ie)})
 f=pd.DataFrame(folds);reg=f.groupby(["outcome","region"]).gain.mean();ans={}
 for nm in onames:
  q=f[f.outcome==nm];r0=reg.loc[nm];ans[nm]={"gain":float(r0.mean()),"positive_regions":int((r0>0).sum()),"positive_blocks":int((q.gain>0).sum()),"blocks":len(q),"regional":r0.to_dict()}
 report["cv"][arm]=ans;foldrows.extend(folds)
pd.DataFrame(foldrows).to_csv(out/"held_paired_maps.csv",index=False)
conds={}
for nm in ["PHYLACINE","MDD"]:
 a=report["settings"]["primary"]["maps"][nm]["models"]["Q"];n=report["null"][nm+"_Q"]["genus"];c=report["cv"][nm+"_Q"]["WL_genus_within_family"]
 conds[nm]={"four_negative_regions":sum(x["contributions"][1][1][0]<0 for x in a["regional"].values())>=4,"maxT":n["p_maxT"][1][0]<=.05,"cv_four_regions":c["positive_regions"]>=4,"all_sensitivity_negative":all("maps" in v and v["maps"][nm]["models"]["Q"]["mean"][1][1][0]<0 for v in report["settings"].values())}
report["gate"]={"conditions":conds,"passed":all(all(v.values()) for v in conds.values())}
report["limits"]="Paired map-source comparison, shared GEDI/climate/trait data, not independent biological replication or actual flight height. Ambiguous guard states not treated as observed absences."
write()
