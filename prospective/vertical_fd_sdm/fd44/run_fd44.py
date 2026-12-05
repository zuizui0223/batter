"""FD44: fixed failed P4 scenario, environmental point error and conservative FD bounds."""
import pathlib,sys,io,json,hashlib,zipfile,importlib.util,math
import numpy as np,pandas as pd
from scipy.special import softmax
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from scipy.optimize import linprog
I=pathlib.Path(sys.argv[1]);O=pathlib.Path("fd44_out");O.mkdir(exist_ok=True)
ROOT=pathlib.Path(__file__).resolve().parents[1]
R={"status":"START","checks":0};err=0.
def req(x,m):
 if not np.all(x):raise AssertionError(m)
 R["checks"]+=int(np.asarray(x).size)
def close(x,y,tol=1e-9):
 global err
 x,y=np.asarray(x),np.asarray(y);req(x.shape==y.shape and np.array_equal(np.isnan(x),np.isnan(y)),"shape")
 z=np.isfinite(x)&np.isfinite(y);v=float(np.max(abs(x[z]-y[z]))) if z.any() else 0.
 req(v<=tol,("difference",v));err=max(err,v)
def sha(b):return hashlib.sha256(b).hexdigest()
def member(n,h,mem,mh=None):
 p=I/n;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==h,"archive "+n)
 with zipfile.ZipFile(p) as z:
  req(z.testzip() is None,"CRC");aa=[s for s in z.namelist() if s==mem or s.endswith("/"+mem)];req(len(aa)==1,"member "+mem);b=z.read(aa[0]);req(mh is None or sha(b)==mh,"member SHA")
 return b
def loadnp(b):
 with np.load(io.BytesIO(b),allow_pickle=False) as z:return {k:z[k] for k in z.files}
def checkpoint():
 (O/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
spec=importlib.util.spec_from_file_location("fd2",ROOT/"fd2"/"run.py");m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
tr,r,e,tree,obs=m.load_inputs(I);names,M,meta=m.membership(r,e,tr,tree)
req(len(names)==245 and len(meta)==5304 and int(M.sum())==93531,"FD2 roster")
V=loadnp(member("v83-environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf"))
for k in ["row","col","region","regions"]:req(np.array_equal(e[k],V[k]),"grid "+k)
H=np.expm1(V["values"][:,0].astype(float));D=e["mean_PAVD"].astype(float);A=5*D.sum(1);P=5*D/A[:,None];n=len(H)
req(n==167361 and D.shape==(n,16) and np.all((H>5)&(H<=80)) and np.all(A>0),"native source")
old=loadnp(member("fd43.zip","881ee25cd16e42abfcd261abf3dcd69ff34b96754a03aca3c23a8a30cf8715b1","spatial40_V90_joint.npz"))
for k in ["row","col","region","regions","height_edges_m","transform","epsg"]:req(np.array_equal(old[k],e[k]),"FD43 axis "+k)
close(old["H"],H,1e-7);close(old["A"],A,1e-7);close(old["observed"],P,1e-10)
Q=old["predicted"].astype(float);Q/=Q.sum(1,keepdims=True)
ll=np.maximum(0,old["lower"].astype(float)-1e-7);uu=np.minimum(1,old["upper"].astype(float)+1e-7)
req(np.all(ll<=Q+1e-12) and np.all(Q<=uu+1e-12) and np.all(ll.sum(1)<=1+1e-12) and np.all(uu.sum(1)>=1-1e-12),"feasible env boxes")
l0=ll.copy();u0=uu.copy();ll=np.maximum(l0,1-(u0.sum(1)[:,None]-u0));uu=np.minimum(u0,1-(l0.sum(1)[:,None]-l0))
covered=((P>=ll-1e-10)&(P<=uu+1e-10)).all(1);req(np.all(covered|~old["joint_covered"]),"outward coverage")
R["input_box"]={"original_covered":int(old["joint_covered"].sum()),"outward_covered":int(covered.sum()),"flag_changes":int((covered!=old["joint_covered"]).sum())}
b=(ROOT/"fd3"/"results"/"receipt.json").read_bytes();req(sha(b)=="b24d7daa0943c340ba5041e0886c8a2ab5e69b41c07b1589fed2ef917ed421de","original P4 receipt SHA")
orig=json.loads(b);req(orig["held_study_mean"]["P4"]>orig["held_study_mean"]["P3"],"failed prior gate")
par=orig["model_parameters"]["P4"];train=par["train"];beta=np.array(par["parameters"]);nt=len(train);req(nt==7 and len(beta)==13,"P4 parameter count")
ix={s:i for i,s in enumerate(tree["names"])};ia=[ix[s] for s in train];ib=[ix[s] for s in names]
K=tree["cov"];k0=K[np.ix_(ia,ia)];Ki=np.linalg.inv(k0);logx=np.log(tr.loc[names,m.COLS].to_numpy(float));zp=(logx-np.array(par["mu"]))/np.array(par["sd"])
Xp=np.c_[np.ones(len(names)),K[np.ix_(ib,ia)]@Ki,zp];s=Xp@beta[:nt+4];d=beta[-2]+beta[-1]*zp[:,0];T=np.array(m.T);req(T.shape==(16,) and np.isfinite(s).all() and np.isfinite(d).all(),"P4 response")
norm=lambda x:x.str.strip().str.lower().str.replace(r"\s+","_",regex=True)
ac=pd.read_csv(io.BytesIO(member("global-acoustic-traits-329.zip","81a4c1c3fe3bae1b46599eff20273be661278d0d0bdfcca148cea0cdac283cb4","candidate_table.csv","69e15fab346a9c0b49aa7d9829763415a14cb5d1988b80b3223d4d9a3ae4fb74")));ac["species"]=norm(ac.Species);ac=ac.set_index("species")
el=pd.read_csv(io.BytesIO(member("fd12-elton-pinned.zip","808eaa4121c27eecd969e49aec9f6270de16f44ee0c465f1d145ffdee33ee9cd","MamFuncDat.txt")),sep="\t",encoding="latin1");el=el[el.Scientific.notna()].copy();el["species"]=norm(el.Scientific);el=el.set_index("species")
cols=["Diet-"+s0 for s0 in ["Inv","Vend","Vect","Vfish","Vunk","Scav","Fruit","Nect","Seed","PlantO"]];ev=el[cols].apply(pd.to_numeric,errors="coerce");abc=ev.notna().all(1)&ev.ge(0).all(1)&ev.le(100).all(1)&ev.sum(1).eq(100)&el["Diet-Certainty"].eq("ABC")
sound=np.isin(names,ac.index);diet=np.isin(names,el.index[abc]);common=sound&diet;req((sound.sum(),diet.sum(),common.sum())==(153,226,146),"common roster")
sel=(M.sum(1)>=5)&(M[:,common].sum(1)>=5)&(M[:,common].sum(1)/M.sum(1)>=.5);cc=M[sel][:,common];meta0=meta.loc[sel].reset_index(drop=True);req(len(meta0)==4042 and cc.any(0).sum()==145 and meta0.native_cells.sum()==134003,"common geographic support")
fx=np.log(tr[m.COLS].to_numpy(float));F=(logx-fx.mean(0))/fx.std(0);Dfull=cdist(F,F)
ax=np.log(ac[["PF","Band","Call  Dur"]].to_numpy(float));Ax=pd.DataFrame((ax-ax.mean(0))/ax.std(0),index=ac.index);cn=names[common];TF=F[common];TA=Ax.loc[cn].to_numpy();TT=np.sqrt(ev.loc[cn].to_numpy()/100)/np.sqrt(2)
df=[cdist(z,z) for z in [TF,TA,TT]];DD=np.stack([v/v[np.triu_indices(len(v),1)].mean() for v in df]);DD=np.concatenate([DD,DD.mean(0,keepdims=True)])
for v in DD:
 req(np.all(v>=0) and np.allclose(v,v.T) and np.allclose(np.diag(v),0),"metric")
 for i in range(len(v)):req(np.all(v<=v[:,i,None]+v[i,None,:]+1e-10),"triangle")
er=e["transform"];ra=r["transform"];xx=er[2]+(e["col"]+.5)*er[0];yy=er[5]+(e["row"]+.5)*er[4];cellkey=np.floor((yy-ra[5])/ra[4]).astype(int)*r["shape"][1]+np.floor((xx-ra[2])/ra[0]).astype(int)
order=np.argsort(cellkey,kind="stable");uk,starts,counts=np.unique(cellkey[order],return_index=True,return_counts=True);groups={int(k):order[i:i+j] for k,i,j in zip(uk,starts,counts)}
rel=np.arange(17)/16;absolute=np.arange(17)*5.
def op(h):
 ed=h[:,None]*rel[None,:];return np.maximum(0,np.minimum(ed[:,1:,None],absolute[None,None,1:])-np.maximum(ed[:,:-1,None],absolute[None,None,:-1]))/(h[:,None,None]/16)
def extremes(B,l,u):
 # B: relative-bin by absolute-bin coefficients; simplex greedy opt.
 shape=B.shape;low=l[:,None,:];cap=(u-l)[:,None,:];res=1-l.sum(1)
 def optmax(sign):
  w=B*sign;o=np.argsort(-w,axis=2,kind="stable");c=np.take_along_axis(np.broadcast_to(cap,shape),o,2);z=np.take_along_axis(w,o,2)
  before=np.cumsum(c,2)-c;mass=np.maximum(0,np.minimum(c,res[:,None,None]-before))
  return sign*(np.sum(w*low,axis=2)+np.sum(z*mass,axis=2))
 return optmax(-1),optmax(1)
# All native density projections, both point profiles and precise per-relative-bin linear extrema.
Dm=np.empty((n,16));Dr=np.empty_like(Dm);Dl=np.empty_like(Dm);Du=np.empty_like(Dm)
for start in range(0,n,2048):
 j=slice(start,min(start+2048,n));B=op(H[j]);close(B.sum(2),np.ones(B.shape[:2]),1e-10);scale=A[j,None]/.5
 Dm[j]=np.einsum("nra,na->nr",B,P[j])*scale;Dr[j]=np.einsum("nra,na->nr",B,Q[j])*scale
 a0,b0=extremes(B,ll[j],uu[j]);Dl[j]=a0*scale;Du[j]=b0*scale
req(np.all(Dl<=Dr+1e-9) and np.all(Dr<=Du+1e-9),"pred density in box");req(np.all(Dl[covered]<=Dm[covered]+1e-9) and np.all(Dm[covered]<=Du[covered]+1e-9),"covered density")
close(Dm.mean(0),np.array(orig["density_mean"]),1e-7)
osc=np.maximum(0,np.max(Du-Dr,1)-np.min(Dl-Dr,1))
rng=np.random.default_rng(20261205);lp=0
for i in rng.choice(n,32,replace=False):
 k=int(i%16);v=op(H[i:i+1])[0,k]*A[i]/.5;bound=list(zip(ll[i],uu[i]))
 for sg,target in [(1,Dl[i,k]),(-1,Du[i,k])]:
  a=linprog(v*sg,A_eq=np.ones((1,16)),b_eq=[1.],bounds=bound,method="highs");req(a.success,"LP")
  close(np.array(a.fun*sg),np.array(target),1e-7);lp+=1
# FD3 replay original absolute/relative wing-only on 4537 cells, using original parameters.
def fd0(q,ds):
 # q species x height, equal horizontal species masses.
 nn=q.shape[0];a=q/nn;w=a.sum(0);g=ds.mean(axis=(1,2))
 # Multi-domain alpha, treating empty layers as zero contribution.
 k=np.einsum("ih,dij,jh->dh",a,ds,a,optimize=True)
 alpha=np.divide(k,w[None,:],out=np.zeros_like(k),where=w[None,:]>0).sum(1)
 b=np.maximum(0,g-alpha);req(np.all(g-alpha>=-1e-9),"beta")
 return np.divide(b,g,out=np.full_like(b,np.nan),where=g>1e-12)
def q_local(ids,j,dose,which):
 base=s[ids][None,:,None]*T[None,None,:];v={"M":Dm[j],"R":Dr[j],"flat":np.zeros((len(j),16)),"mean":np.broadcast_to(np.array(orig["density_mean"]),(len(j),16))}[which]
 return softmax(base+dose*d[ids][None,:,None]*v[:,None,:],axis=2)
def profiles(q,B):
 return q.mean(0),(q@B).mean(0)
primary=np.flatnonzero(M.sum(1)>=5);rep=[]
for i in primary:
 j=groups[int(meta.cell.iloc[i])];ids=np.flatnonzero(M[i]);req(len(j)==meta.native_cells.iloc[i],"native count")
 B=op(H[j]);ds=Dfull[np.ix_(ids,ids)][None];vals=[]
 for which in ["flat","mean","M"]:
  q=q_local(ids,j,1.,which)
  vals.append([fd0(p,ds)[0] for p in profiles(q,B)])
 rep.append(vals)
rep=np.array(rep);exp=np.array([[orig["summary"][f"P4{a}_{c}_fraction"] for c in ["rel","abs"]] for a in ["flat","mean","local"]])
close(rep.mean(0),exp,1e-7);R["FD3_replay"]={"cells":len(primary),"max_abs_error":float(np.max(abs(rep.mean(0)-exp))),"values":rep.mean(0).tolist(),"held_study_mean":orig["held_study_mean"],"P4_failed":True}
R["source_support"]={"nominal_common":int(common.sum()),"active_common":int(cc.any(0).sum()),"coarse_cells":len(meta0),"native_cells":int(meta0.native_cells.sum()),"native_atlas":n,"lp_checks":lp}
checkpoint();print("FD44 replay complete",R["FD3_replay"],flush=True)
doses=[0,.5,1,2,5];domains=["F","A","T","I3"];coords=["relative","absolute"];whichs=["flat","M","R"];cnid=np.flatnonzero(common);rows=[];audit=set(rng.choice(len(meta0),32,replace=False))
for i,k in enumerate(meta0.cell):
 j=groups[int(k)];local=np.flatnonzero(cc[i]);ids=cnid[local];ds=DD[:,local][:,:,local];gam=ds.mean((1,2));diam=ds.max((1,2));B=op(H[j]);req(len(j)==meta0.native_cells.iloc[i],"native support")
 allcov=bool(covered[j].all());natcov=float(covered[j].mean());meanosc=float(osc[j].mean())
 for dose in doses:
  # Bound conditional q error from the exact extremal density interval.
  jointbound=float(np.tanh(abs(d[ids])[None,:]*dose*osc[j,None]/4).mean())
  qs={w:q_local(ids,j,dose,w) for w in whichs}
  # Actual pooled joint TV; absolute mapping is a contraction, compare both.
  pp={w:profiles(q,B) for w,q in qs.items()}
  tvs=[float(.5*np.mean(np.sum(abs(pp["M"][h]-pp["R"][h]),1))) for h in [0,1]]
  native_tv=float(.5*np.abs(qs["M"]-qs["R"]).sum(-1).mean())
  # Native height operators differ. Both pooled TVs contract relative to mean native TV, not to one another.
  req(max(tvs)<=native_tv+1e-10,"native-to-pooled data processing")
  if allcov:req(native_tv<=jointbound+1e-9,"conditional TV bound")
  if dose==0:
   close(np.array(tvs),np.zeros(2));close(np.array(jointbound),np.array(0.))
  for h,coord in enumerate(coords):
   f={w:fd0(pp[w][h],ds) for w in whichs}
   rad=np.divide(2*diam*jointbound,gam,out=np.full_like(gam,np.nan),where=gam>1e-12);rad=np.minimum(1,rad);low=np.maximum(0,f["R"]-rad);high=np.minimum(1,f["R"]+rad)
   # Measured and reconstructed always obey the Lipschitz bound using actual TV.
   req(np.all(abs(f["M"][gam>1e-12]-f["R"][gam>1e-12])<=2*diam[gam>1e-12]*tvs[h]/gam[gam>1e-12]+1e-9),"FD Lipschitz")
   if allcov:req(np.all((f["M"][gam>1e-12]>=low[gam>1e-12]-1e-9)&(f["M"][gam>1e-12]<=high[gam>1e-12]+1e-9)),"FD conditional outer")
   if i in audit and dose==1:
    # Literal Rao sum (one domain per audit cell).
    a=pp["M"][h]/len(ids);z=a.sum(0);dim=i%4;delta=ds[dim];aa=sum(float(a[:,l]@delta@a[:,l]/z[l]) for l in range(16) if z[l]>0)
    if gam[dim]>1e-12:close(np.array((gam[dim]-aa)/gam[dim]),np.array(f["M"][dim]),1e-9)
   for k0,dom in enumerate(domains):
    if not np.isfinite(f["M"][k0]):continue
    rows.append(dict(cell=int(k),region=str(meta0.region.iloc[i]),row=int(meta0.row.iloc[i]),col=int(meta0.col.iloc[i]),native=len(j),species=len(ids),dose=dose,coordinate=coord,domain=dom,gamma=float(gam[k0]),flat=float(f["flat"][k0]),measured=float(f["M"][k0]),reconstructed=float(f["R"][k0]),lower=float(low[k0]),upper=float(high[k0]),joint_tv=tvs[h],tv_bound=jointbound,native_box_coverage=natcov,all_native_covered=allcov,mean_osc=meanosc))
 if i%500==0:print("FD44 coarse cells",i,flush=True)
z=pd.DataFrame(rows);z["delta"]=z.reconstructed-z.measured;z["effect"]=z.measured-z.flat;z["r_effect"]=z.reconstructed-z.flat;z["width"]=z.upper-z.lower;z["covered"]=(z.measured>=z.lower-1e-10)&(z.measured<=z.upper+1e-10);z["sign_called"]=(z.lower>z.flat+1e-8)|(z.upper<z.flat-1e-8);z["sign_correct"]=((z.lower>z.flat+1e-8)&(z.effect>1e-8))|((z.upper<z.flat-1e-8)&(z.effect<-1e-8))
req(z.loc[z.all_native_covered,"covered"].all(),"coarse bound identity")
z.to_csv(O/"cells.csv.gz",index=False,compression="gzip")
def agg(a,grain):
 if grain==0:w=np.ones(len(a))/len(a)
 else:
  g=a.assign(br=a.row//grain,bc=a.col//grain);nrg=g.region.nunique();nb=g.groupby("region").apply(lambda q:q[["br","bc"]].drop_duplicates().shape[0],include_groups=False);nc=g.groupby(["region","br","bc"]).cell.transform("size");w=1/(nrg*g.region.map(nb).to_numpy()*nc.to_numpy())
 close(np.array(w.sum()),np.array(1.))
 wt=lambda v:float(w@np.asarray(v,float))
 e=wt(abs(a.effect));de=wt(abs(a.delta));ca=wt(a.sign_called);valid=abs(a.effect)>1e-8;mass=wt(valid);a0=a.measured.to_numpy();a1=a.reconstructed.to_numpy()
 def jac(x,y):
  n0=int(np.ceil(.1*len(x)));u=set(a.cell.to_numpy()[np.lexsort((a.cell,-np.asarray(x)))[:n0]]);v=set(a.cell.to_numpy()[np.lexsort((a.cell,-np.asarray(y)))[:n0]]);return len(u&v)/len(u|v)
 def rho(x,y):return float(spearmanr(x,y).statistic) if np.ptp(x)>1e-12 and np.ptp(y)>1e-12 else None
 return dict(cells=len(a),regions=int(a.region.nunique()),measured=wt(a.measured),reconstructed=wt(a.reconstructed),flat=wt(a.flat),mean_abs_error=de,mean_signed_error=wt(a.delta),mean_abs_density_effect=e,error_effect_ratio=de/e if e>1e-12 else None,mean_width=wt(a.width),empirical_bound_coverage=wt(a.covered),all_native_box_coverage=wt(a.all_native_covered),native_box_coverage=wt(a.native_box_coverage),mean_tv=wt(a.joint_tv),mean_tv_bound=wt(a.tv_bound),sign_called=ca,sign_correct_given_call=wt(a.sign_correct)/ca if ca>0 else None,sign_agreement=wt(valid&(a.effect*a.r_effect>0))/mass if mass>0 else None,scenario_rho=rho(a0,a1),scenario_jaccard=jac(a0,a1),effect_rho=rho(a.effect.to_numpy(),a.r_effect.to_numpy()) if e>1e-12 else None,effect_jaccard=jac(a.effect,a.r_effect) if e>1e-12 else None)
out=[];reg=[]
for (dose,c,dom),a in z.groupby(["dose","coordinate","domain"],sort=True):
 for grain in [0,5,10]:out.append(dict(dose=dose,coordinate=c,domain=dom,grain=grain,**agg(a,grain)))
 for r0,b0 in a.groupby("region"):reg.append(dict(dose=dose,coordinate=c,domain=dom,region=r0,grain=5,**agg(b0,5)))
pd.DataFrame(out).to_csv(O/"summary.csv",index=False);pd.DataFrame(reg).to_csv(O/"regional.csv",index=False)
R.update(status="COMPLETE_CONDITIONAL_SENSITIVITY_NO_PROMOTION",summary=out,regional=reg,rows=len(z),domains=domains,doses=doses,max_numeric_error=err,limits="Frozen P4 failed biological validation; empirical forest intervals do not guarantee coverage; analytic propagated bounds conditional on fixed coefficients, height, total, mapped roster, uniform within-bin conversion. No actual species heights, occupancy or ecological FD.")
checkpoint();print("FD44_RESULT "+json.dumps({k:v for k,v in R.items() if k!="regional"},allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
