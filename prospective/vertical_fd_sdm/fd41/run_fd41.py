"""FD41: sharp within-bin allocation bounds and scale aggregation."""
import pathlib,sys,hashlib,io,zipfile,json,itertools
import numpy as np,pandas as pd
from scipy.stats import spearmanr
I=pathlib.Path(sys.argv[1]);O=pathlib.Path("fd41_out");O.mkdir(exist_ok=True)
R={"status":"START","checks":0};err=0.
def req(a,m):
 if not np.all(a):raise AssertionError(m)
 R["checks"]+=int(np.asarray(a).size)
def close(a,b,tol=1e-10):
 global err
 a,b=np.asarray(a),np.asarray(b);req(a.shape==b.shape and np.array_equal(np.isnan(a),np.isnan(b)),"shape")
 m=np.isfinite(a)&np.isfinite(b);v=float(np.max(np.abs(a[m]-b[m]))) if m.any() else 0.
 req(v<=tol,("numerical discrepancy",v));err=max(err,v)
def load(n,h,m,mh):
 p=I/n;req(hashlib.file_digest(p.open("rb"),"sha256").hexdigest()==h,"ZIP "+n)
 with zipfile.ZipFile(p) as z:
  req(z.testzip() is None,"CRC");v=[s for s in z.namelist() if s==m or s.endswith("/"+m)];req(len(v)==1,"member "+m);b=z.read(v[0]);req(hashlib.sha256(b).hexdigest()==mh,"member hash "+m)
 with np.load(io.BytesIO(b),allow_pickle=False) as a:return {k:a[k] for k in a.files}
E=load("v95b.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")
V=load("v83.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")
for k in ["row","col","region","regions"]:req(np.array_equal(E[k],V[k]),"grid "+k)
n=len(E["row"]);req(n==167361 and int(E["epsg"])==6933 and np.array_equal(E["height_edges_m"],np.arange(17)*5) and E["complete"].all() and E["valid"].all(),"source atlas")
D=E["mean_PAVD"].astype(float);H=np.expm1(V["values"][:,0].astype(float));A=5*D.sum(1);P=5*D/A[:,None]
req(D.shape==(n,16) and V["values"].shape==(n,11) and np.isfinite(D).all() and np.all(D>=0) and np.all(A>0) and np.isfinite(H).all() and np.all((H>5)&(H<=80)),"valid source")
req(np.isfinite(E["count"]).all() and np.all(E["count"]>=10),"shot support")
close(A,E["integrated_density_index"],1e-7);close(P.sum(1),np.ones(n));close(P@(np.arange(16)*5+2.5),E["foliage_center_m"],1e-7)
lo=np.arange(16)*5.;hi=lo+5.
def overlap(a,b):
 return np.maximum(0.,np.minimum(hi[None,:],b[:,None])-np.maximum(lo[None,:],a[:,None]))
def calc(p,h,third=False):
 h=np.asarray(h,float);z=np.zeros(len(h));l=overlap(z,h/(3 if third else 2));u=overlap(h*(2/3 if third else .5),h);out=5-l-u
 req(np.all(out>=-1e-12),"overlap remainder");out=np.maximum(out,0)
 # Coefficients feasible in each measured bin; a positive-length subinterval suffices.
 lower=np.where(l>1e-12,-1.,np.where(out>1e-12,0.,1.))
 upper=np.where(u>1e-12,1.,np.where(out>1e-12,0.,-1.))
 U=np.sum(p*(u-l)/5,axis=1);L=np.sum(p*lower,axis=1);B=np.sum(p*upper,axis=1)
 above=overlap(h,np.full(len(h),80.))
 av=(p*above/5).sum(1);amin=(p*(above>=5-1e-12)).sum(1);amax=(p*(above>1e-12)).sum(1)
 req(np.all((L<=U+1e-12)&(U<=B+1e-12)&(L>=-1-1e-12)&(B<=1+1e-12)),"bounds")
 req(np.all((amin<=av+1e-12)&(av<=amax+1e-12)),"above bound")
 return np.c_[L,U,B,amin,av,amax]
def signs(x,tol=0):
 return np.where(x[:,0]>tol+1e-12,1,np.where(x[:,2]<-tol-1e-12,-1,0))
# Independent literal extremal assignment audit, enumerate at most 3^2 uncertain bins.
rng=np.random.default_rng(20261205)
audit=[]
for hmode,hh,third in [("half",H,False),("third",H,True),("lowerH",.9*H,False),("higherH",np.minimum(1.1*H,80),False)]:
 a=calc(P,hh,third)
 for j in rng.choice(n,size=200,replace=False):
  cut=[0,hh[j]/(3 if third else 2),hh[j]*(2/3 if third else .5),hh[j],80]
  pieces=[(cut[0],cut[1],-1),(cut[1],cut[2],0),(cut[2],cut[3],1),(cut[3],cut[4],0)]
  choices=[];v0=0.
  for k in range(16):
   pos=[]
   for aa,bb,c in pieces:
    ov=max(0.,min(5*(k+1),bb)-max(5*k,aa))
    if ov>1e-12:pos.append(c);v0+=P[j,k]*ov*c/5
   choices.append(sorted(set(pos)))
  vals=[sum(P[j,k]*v for k,v in enumerate(q)) for q in itertools.product(*choices)]
  close(np.array([min(vals),v0,max(vals)]),a[j,:3])
 audit.append({"setting":hmode,"literal_cells":200})
# Boundary example: two bins entirely in lower and upper; no uncertainty.
test=np.zeros((2,16));test[0,0]=1;test[1,1]=1
close(calc(test,np.array([10.,10.]))[:,:3],np.array([[-1,-1,-1],[1,1,1.]]))
regions=E["regions"][E["region"]].astype(str)
f=pd.DataFrame(dict(row=E["row"],col=E["col"],region=regions,H=H,A=A,V83_bottom=V["values"][:,1]))
settings={"half":(H,False),"third":(H,True),"lowerH":(.9*H,False),"higherH":(np.minimum(1.1*H,80),False)}
X={}
for name,(hh,third) in settings.items():
 x=calc(P,hh,third);X[name]=x
 for i,s in enumerate(["lo","uniform","hi","above_lo","above_uniform","above_hi"]):f[name+"_"+s]=x[:,i]
 f[name+"_sign"]=signs(x)
f.to_csv(O/"native.csv.gz",index=False,compression="gzip")
def describe(x):
 return dict(n=len(x),median=float(np.median(x)),mean=float(np.mean(x)),p05=float(np.quantile(x,.05)),p95=float(np.quantile(x,.95)))
def stat(x):
 return {"n":len(x),"upper":int((x==1).sum()),"lower":int((x==-1).sum()),"unresolved":int((x==0).sum())}
regional=[]
for name,x in X.items():
 for r in sorted(set(regions)):
  ix=regions==r;s=signs(x[ix]);s2=signs(x[ix],.02)
  row=dict(setting=name,region=r,**stat(s),strict_upper=int((s2==1).sum()),strict_lower=int((s2==-1).sum()),contrast=describe(x[ix,1]),bound_width=describe(x[ix,2]-x[ix,0]),above=describe(x[ix,4]),above_lower=describe(x[ix,3]),above_upper=describe(x[ix,5]))
  if name=="half":
   for k0,v in [("H",H),("A",A),("V83_bottom",f.V83_bottom.to_numpy())]:
    row["spearman_"+k0]=float(spearmanr(x[ix,1],v[ix]).statistic)
  regional.append(row)
# Compare direction under changes of height reference, no selective intersection.
s0=signs(X["half"]);joint=(s0!=0)
direction_sensitivity=[]
for r in sorted(set(regions)):
 ix=regions==r;count=int((ix&joint).sum())
 both=ix&joint&(signs(X["lowerH"])==s0)&(signs(X["higherH"])==s0)
 direction_sensitivity.append(dict(region=r,half_resolved=count,same_both=int(both.sum()),all_cells=int(ix.sum()),half_third_same=int((ix&joint&(signs(X["third"])==s0)).sum())))
# Exact tile reductions. Group each region separately, do not pool different regions across a boundary.
tile_rows=[];tile_summary=[]
for g in [8,16]:
 for shift in [0,g//2]:
  ids=f[["region","row","col"]].copy();ids["row"]=(ids.row+shift)//g;ids["col"]=(ids.col+shift)//g
  codes,keys=pd.factorize(pd.MultiIndex.from_frame(ids),sort=True)
  N=len(keys);cnt=np.bincount(codes,minlength=N)
  for weighting in ["equal","mass"]:
   w=np.ones(n) if weighting=="equal" else A
   den=np.bincount(codes,weights=w,minlength=N)
   def avg(v):
    v=np.asarray(v)
    if v.ndim==1:return np.bincount(codes,weights=w*v,minlength=N)/den
    return np.stack([np.bincount(codes,weights=w*v[:,j],minlength=N)/den for j in range(v.shape[1])],axis=1)
   q=avg(P);h=avg(H);fine=avg(X["half"]);pool=calc(q,h)
   close(q.sum(1),np.ones(N))
   close(den,np.bincount(codes,weights=w,minlength=N))
   fu=np.bincount(codes,weights=(s0==1).astype(float),minlength=N)/cnt
   fl=np.bincount(codes,weights=(s0==-1).astype(float),minlength=N)/cnt
   sf=signs(fine);sp=signs(pool)
   t=pd.DataFrame(dict(grain=g,shift=shift,weighting=weighting,region=[v[0] for v in keys],tile_row=[v[1] for v in keys],tile_col=[v[2] for v in keys],n=cnt,H=h,native_upper=fu,native_lower=fl,fine_lo=fine[:,0],fine_uniform=fine[:,1],fine_hi=fine[:,2],pooled_lo=pool[:,0],pooled_uniform=pool[:,1],pooled_hi=pool[:,2],fine_sign=sf,pool_sign=sp))
   tile_rows.append(t)
   for minc in [8,16]:
    for r,g0 in t[t.n>=minc].groupby("region"):
     d=g0.fine_uniform-g0.pooled_uniform
     # Native sign mixtures counted by native-cell fraction, independent of pooling weight.
     mix=(g0.native_upper>=.05)&(g0.native_lower>=.05);mix10=(g0.native_upper>=.1)&(g0.native_lower>=.1)
     tile_summary.append(dict(grain=g,shift=shift,weighting=weighting,min_cells=minc,region=r,tiles=len(g0),native_cells=int(g0.n.sum()),mixed5=int(mix.sum()),mixed10=int(mix10.sum()),robust_opposite=int((g0.fine_sign*g0.pool_sign==-1).sum()),uniform_opposite=int((g0.fine_uniform*g0.pooled_uniform<0).sum()),fine_resolved=int((g0.fine_sign!=0).sum()),pooled_resolved=int((g0.pool_sign!=0).sum()),mean_abs_difference=float(abs(d).mean()),median_abs_difference=float(abs(d).median()),max_abs_difference=float(abs(d).max())))
pd.concat(tile_rows,ignore_index=True).to_csv(O/"tiles.csv.gz",index=False,compression="gzip")
# Fixed physically matched bins (not a model): each group supports >=5 distinct coarse tiles.
matched=[];ms=[]
for dh,da in [(2.5,.25),(5.,.5)]:
 z=f[["region","row","col"]].copy();z["hbin"]=np.floor(H/dh).astype(int);z["abin"]=np.floor(np.log2(A)/da).astype(int);z["tile"]=(z.row//8).astype(str)+":"+(z.col//8).astype(str);z["C"]=X["half"][:,1]
 for tol in [0.,.02]:
  ss=signs(X["half"],tol);z["upper"]=ss==1;z["lower"]=ss==-1
  for (r,hb,ab),a in z.groupby(["region","hbin","abin"],sort=True):
   nn=len(a);nt=a.tile.nunique();u=int(a.upper.sum());l=int(a.lower.sum())
   admitted=nn>=20 and nt>=5
   matched.append(dict(H_bin_width=dh,log2A_bin_width=da,tolerance=tol,region=r,hbin=int(hb),abin=int(ab),cells=nn,tiles=int(nt),upper=u,lower=l,admitted=admitted,mixed5=bool(u/nn>=.05 and l/nn>=.05),mixed10=bool(u/nn>=.1 and l/nn>=.1),opposite_pair_probability=float(2*u*l/(nn*(nn-1))) if nn>1 else None,spread=float(a.C.quantile(.95)-a.C.quantile(.05))))
  sub=pd.DataFrame([x for x in matched if x["H_bin_width"]==dh and x["log2A_bin_width"]==da and x["tolerance"]==tol])
  for r,a in sub.groupby("region"):
   g=a[a.admitted];m=g[g.mixed5];m10=g[g.mixed10]
   ms.append(dict(H_bin_width=dh,log2A_bin_width=da,tolerance=tol,region=r,all_cells=int(a.cells.sum()),groups=len(g),admitted_cells=int(g.cells.sum()),mixed5_groups=len(m),mixed10_groups=len(m10),mixed5_cells=int(m.cells.sum()),mixed10_cells=int(m10.cells.sum()),median_spread=float(g.spread.median()) if len(g) else None,mean_pair_probability=float(np.average(g.opposite_pair_probability,weights=g.cells)) if len(g) else None))
pd.DataFrame(matched).to_csv(O/"matched_strata.csv",index=False)
R.update(status="COMPLETE_DESCRIPTIVE_PHYSICAL_ALLOCATION",native_cells=n,regions=sorted(set(regions)),regional=regional,direction_sensitivity=direction_sensitivity,tile_summary=tile_summary,matched_summary=ms,audit=audit,max_numeric_error=err,limits="Conditional bounds for gridded mean plant-area mass and reference height. Not canopy volume, actual flight access, within-pixel geometry, measured bat niche, or calibrated biological prediction.")
(O/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("FD41_RESULT "+json.dumps(R,allow_nan=False),flush=True)
