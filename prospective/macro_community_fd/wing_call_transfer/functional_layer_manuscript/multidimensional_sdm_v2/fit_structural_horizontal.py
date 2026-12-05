"""MD-SDM2: genuine structural horizontal range model coupled to fixed multiheight J."""
import sys,io,json,hashlib,zipfile,math
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.optimize import minimize
from scipy.ndimage import binary_dilation
from affine import Affine
from rasterio.io import MemoryFile
from netCDF4 import Dataset
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
here=Path(__file__).resolve().parent;inp=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def sha(b):return hashlib.sha256(b).hexdigest()
def filesha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def read_npz(p,h,m,mh):
    assert filesha(p)==h,(p,filesha(p),h)
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        a=[n for n in z.namelist() if Path(n).name==m];assert len(a)==1
        b=z.read(a[0]);assert sha(b)==mh
    with np.load(io.BytesIO(b),allow_pickle=False) as a:return {k:a[k] for k in a.files}
E=read_npz(inp/"v95b.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz","1088918e48b7326fcab7c69bc514feb05d3556feeb2864d47ed968f58aa81c77")
V=read_npz(inp/"v83.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz","6190a7cfe4156a3d6fb495ddd0d007d195224c91e05471d4d4658e54fd421fdf")
for k in ["row","col","regions","region"]:assert np.array_equal(E[k],V[k])
assert int(E["epsg"])==6933 and len(E["row"])==167361 and np.array_equal(E["height_edges_m"],np.arange(17)*5)
assert E["complete"].all() and E["valid"].all() and (E["count"]>=10).all()
D=E["mean_PAVD"].astype(float);a=V["values"].astype(float);assert D.shape==(167361,16) and a.shape==(167361,11) and np.isfinite(a).all()
mass=5*D;A=mass.sum(1);assert (A>0).all() and (D>=0).all() and np.isfinite(D).all()
assert np.max(abs(A-E["integrated_density_index"]))<1e-7
frac=mass/A[:,None]
# V83 source order from pinned FD42 readback. bio12 is the fifth climate axis.
# Preserve its archived scale for C6; C2 and C6 use the same precipitation transform.
clim=a[:,2:8].copy()
assert (clim[:,4]>=0).all()
clim[:,4]=np.log1p(clim[:,4])
features=["bio1","log1p_archived_bio12","bio4","bio5","bio6","bio15","log1p_RH98","log1p_integrated_PAVD","cover","log1p_PAI"]+[f"plant_fraction_{j*5}_{(j+1)*5}m" for j in range(7)]+["plant_fraction_35_80m"]
X=np.column_stack([clim[:,0],clim[:,4],clim[:,1:4],clim[:,5],a[:,0],np.log1p(A),a[:,8],a[:,9],frac[:,:7],frac[:,7:].sum(1)])
assert X.shape==(167361,18) and np.isfinite(X).all()
assert np.max(abs(X[:,10:].sum(1)-1))<1e-12
models={"C2":2,"C6":6,"V":10,"P":18}
md=inp/"md1.zip";assert filesha(md)=="00bff88d72c8059ba55b59dacbf88b2a508163822a4f6856900e1a617bc1f516"
with zipfile.ZipFile(md) as z:
    assert z.testzip() is None
    n=[n for n in z.namelist() if Path(n).name=="multidimensional_sdm.nc"];assert len(n)==1
    b=z.read(n[0]);assert sha(b)=="f90b2908c116e389bb87bdb5541ea332e4415a35199357723a76b5c5fe450dff"
    (inp/"md1.nc").write_bytes(b)
with Dataset(inp/"md1.nc") as nc:
    get=lambda k:np.ma.filled(nc[k][:],np.nan)
    names=nc["species"][:].tolist();j=nc["model"][:].tolist().index("J")
    H0=get("horizontal_suitability");q=get("conditional_height_allocation")[j]
    oldS=get("relative_suitability")[j]
    native=np.c_[get("row"),get("col")].astype(int);oldparent=np.c_[get("parent_row"),get("parent_col")].astype(int)
    lon=get("lon");lat=get("lat");xy=np.c_[get("x"),get("y")];pavd=get("PAVD")
    flag=get("environment_extrapolation").astype(bool);trained=get("training_taxon").astype(bool)
assert H0.shape==(17007,29) and q.shape==(17007,29,7) and names==sorted(names)
assert np.array_equal(np.isfinite(q).all(2),np.isfinite(H0))
orig_valid=np.isfinite(H0);assert orig_valid.any(0).sum()==28
fitpath=here.parent/"all_pair_layer_transfer/wing_convergence/JDF29_RESULT_20261205.json"
raw=fitpath.read_bytes();assert hashlib.sha1(f"blob {len(raw)}\0".encode()+raw).hexdigest()=="b55265000636c27c0385b86e3c3805ff57fc660c"
fit=json.loads(raw);assert fit["full"]["species"]==names
traits=np.array([fit["full"]["scaled"][s] for s in names])
source=inp/"phylacine.zip"
assert filesha(source)=="6f37526e6b5871d1a24fac5aa868835735359af902e1f555d1d7dfd1c8075e01",(filesha(source),"historical release mismatch")
masks={};geo=None
with zipfile.ZipFile(source) as z:
    assert z.testzip() is None
    paths={Path(k).stem.lower():k for k in z.namelist() if k.startswith("Data/Ranges/Current/") and k.endswith(".tif")}
    assert set(names)<=set(paths)
    for s in names:
        with MemoryFile(z.read(paths[s])) as mem,mem.open() as r:
            g=(r.shape,tuple(r.transform)[:6],r.crs.to_epsg())
            if geo is None:geo=g
            assert g==geo and g[2]==6933
            masks[s]=r.read(1)==1
shape,tf,epsg=geo;T=Affine(*tf);t=Affine(*E["transform"])
rr,cc=np.array(E["row"],int),np.array(E["col"],int)
xx,yy=t*(cc+.5,rr+.5)
pc,pr=(~T)*(xx,yy);pr=np.floor(pr).astype(int);pc=np.floor(pc).astype(int)
assert ((pr>=0)&(pr<shape[0])&(pc>=0)&(pc<shape[1])).all()
key=np.c_[pr,pc];parents,inv,cnt=np.unique(key,axis=0,return_inverse=True,return_counts=True)
npar=len(parents);assert cnt.sum()==len(X)
PM=np.column_stack([np.bincount(inv,weights=X[:,j],minlength=npar)/cnt for j in range(X.shape[1])])
assert np.isfinite(PM).all() and np.max(abs(PM[:,10:].sum(1)-1))<1e-12
native_index={tuple(k):i for i,k in enumerate(zip(rr,cc))}
mi=np.array([native_index[tuple(k)] for k in native]);mpi=inv[mi]
assert np.array_equal(parents[mpi],oldparent)
assert np.max(abs(np.c_[xx[mi],yy[mi]]-xy))<1e-3
assert np.max(abs(D[mi,:7]-pavd))<1e-5
# Exact original range labels and inherited atlas mask on mapped cells.
for j,s in enumerate(names):
    assert np.array_equal(masks[s][oldparent[:,0],oldparent[:,1]],orig_valid[:,j]),("old map mask differs",s)
Y=np.column_stack([masks[s][parents[:,0],parents[:,1]] for s in names])
allowed=np.column_stack([binary_dilation(masks[s],structure=np.ones((3,3),bool),iterations=10)[parents[:,0],parents[:,1]] for s in names])
assert np.all(~Y|allowed)
audit={"gradient_fd":0.,"gradient_max":0.,"score_replay":0.,"fits":0,"fold_support_stops":0,"q_replay":0.,"mass_closure":0.,"fd_identity":0.,"rao_replay":0.,"nc_replay":0.}
def balanced(y,p):
    loss=np.logaddexp(0,p)-y*p
    return float(.5*(loss[y].mean()+loss[~y].mean()))
def design(x,mu,sd,zero):
    z=(x-mu)/sd;z[:,zero]=0
    return np.column_stack([np.ones(len(z)),z,z*z])
def train(x,y,lam,check=False):
    mu=x.mean(0);sd=x.std(0);zero=sd<1e-12;sd[zero]=1.
    B=design(x,mu,sd,zero)
    w=np.where(y,.5/y.sum(),.5/(~y).sum())
    assert abs(w.sum()-1)<1e-12
    pen=np.r_[0.,np.full(B.shape[1]-1,lam)]
    def fg(b):
        eta=B@b;return float(w@(np.logaddexp(0,eta)-y*eta)+.5*np.dot(pen*b,b)),B.T@(w*(expit(eta)-y))+pen*b
    if check:
        b=np.linspace(-.1,.1,B.shape[1]);_,g=fg(b)
        for k in np.linspace(0,len(b)-1,min(12,len(b)),dtype=int):
            p=b.copy();p[k]+=1e-5;m=b.copy();m[k]-=1e-5
            audit["gradient_fd"]=max(audit["gradient_fd"],abs((fg(p)[0]-fg(m)[0])/2e-5-g[k]))
    r=minimize(fg,np.zeros(B.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-12,"gtol":1e-8,"maxiter":800,"maxls":40})
    g=float(np.max(abs(r.jac)));assert r.success and g<1e-5,(r.message,g)
    audit["gradient_max"]=max(audit["gradient_max"],g);audit["fits"]+=1
    return dict(mu=mu,sd=sd,zero=zero,beta=r.x)
def predict(x,r):return design(x,r["mu"],r["sd"],r["zero"])@r["beta"]
def foldplan(mincell,grain):
    admit=cnt>=mincell;keys=parents//grain
    u,bi=np.unique(keys[admit],axis=0,return_inverse=True)
    ordered=sorted(range(len(u)),key=lambda j:sha(("MD2|"+str(grain)+"|"+":".join(map(str,u[j]))).encode()))
    blockfold=np.empty(len(u),int)
    for k,j in enumerate(ordered):blockfold[j]=k%5
    f=np.full(npar,-1);f[admit]=blockfold[bi]
    plans=[]
    for k in range(5):
        test=f==k;grid=np.zeros(shape,bool);grid[parents[test,0],parents[test,1]]=True
        near=binary_dilation(grid,structure=np.ones((3,3),bool))[parents[:,0],parents[:,1]]
        tr=admit&~test&~near
        assert not np.any(tr&test) and not (set(map(tuple,keys[tr]))&set(map(tuple,keys[test])))
        plans.append((tr,test))
    return plans
settings=[(8,g,l) for g in (6,10) for l in (.003,.01,.03)]+[(4,6,.01),(16,6,.01)]
scores=[];held=[];stops=[]
for mincell,grain,lam in settings:
    setting=f"n{mincell}_g{grain}_p{lam}"
    plan=foldplan(mincell,grain)
    for j,s in enumerate(names):
        y=Y[:,j];dom=allowed[:,j];testable=[]
        for k,(tr0,te0) in enumerate(plan):
            tr=tr0&dom;te=te0&dom
            sup=[int((y&tr).sum()),int((~y&tr).sum()),int((y&te).sum()),int((~y&te).sum())]
            if min(sup[:2])>=15 and min(sup[2:])>=5:testable.append((k,tr,te,sup))
            else:stops.append([setting,s,k,*sup]);audit["fold_support_stops"]+=1
        if len(testable)<3:continue
        for k,tr,te,sup in testable:
            for m,d in models.items():
                b=train(PM[tr,:d],y[tr],lam,check=(j==0 and k==testable[0][0]))
                eta=predict(PM[te,:d],b);loss=balanced(y[te],eta)
                scores.append([setting,s,k,m,*sup,loss])
                if mincell==8 and grain==6 and lam==.01:
                    held.extend(zip([s]*len(eta),[k]*len(eta),[m]*len(eta),parents[te,0],parents[te,1],y[te].astype(int),eta))
    print("HORIZONTAL_DONE",setting,flush=True)
cols=["setting","species","fold","model","train_inside","train_outside","test_inside","test_outside","loss"]
df=pd.DataFrame(scores,columns=cols);df.to_csv(out/"fold_scores.csv",index=False)
pd.DataFrame(stops,columns=cols[:3]+cols[4:8]).to_csv(out/"support_stops.csv",index=False)
hp=pd.DataFrame(held,columns=["species","fold","model","parent_row","parent_col","mapped_inside","eta"])
hp.to_csv(out/"primary_held_predictions.csv.gz",index=False)
summ={};ss=df.groupby(["setting","species","model"]).loss.mean().unstack()
for setting,g in ss.groupby(level=0):
    g=g.droplevel(0);assert not g.isna().any().any()
    contrasts={}
    for a0,b0 in [("C6","C2"),("V","C6"),("P","V"),("P","C6")]:
        v=g[b0]-g[a0];loo=[float(v.drop(i).mean()) for i in v.index] if len(v)>1 else []
        contrasts[a0+"-"+b0]={"gain":float(v.mean()),"win":int((v>1e-12).sum()),"loss":int((v< -1e-12).sum()),"leave_one_range":[min(loo),max(loo)] if loo else None}
    mapped=set(np.array(names)[orig_valid.any(0)])
    summ[setting]={"n_taxa":len(g),"n_mapped_taxa":len(set(g.index)&mapped),"loss":g.mean().to_dict(),"contrasts":contrasts}
ss.reset_index().to_csv(out/"species_scores.csv",index=False)
primary="n8_g6_p0.01";assert primary in summ
for (s,k,m),g in hp.groupby(["species","fold","model"]):
    a0=df[(df.setting==primary)&(df.species==s)&(df.fold==k)&(df.model==m)].loss.iloc[0]
    audit["score_replay"]=max(audit["score_replay"],abs(a0-balanced(g.mapped_inside.values.astype(bool),g.eta.values)))
gate=all(v["n_mapped_taxa"]>=20 and all(v["contrasts"][k]["gain"]>0 and v["contrasts"][k]["win"]>v["n_taxa"]/2 for k in ["P-V","P-C6"]) for k,v in summ.items() if k.startswith("n8_")) and sum(k.startswith("n8_") for k in summ)==6
print("MD2_HORIZONTAL "+json.dumps({"n_parent":npar,"parents_ge8":int((cnt>=8).sum()),"settings":summ,"range_gate":gate,"audit":audit},allow_nan=False),flush=True)
# Full refits at primary penalty, without accessing held outcomes or selecting features.
maps=["legacy","C2","C6","V","P","P_native"]
H=np.full((len(maps),len(mi),len(names)),np.nan);H[0]=H0
coefs={};admit=cnt>=8
for j,s in enumerate(names):
    dom=admit&allowed[:,j];y=Y[:,j]
    if min(int((dom&y).sum()),int((dom&~y).sum()))<15:continue
    where=orig_valid[:,j]&admit[mpi]
    coefs[s]={}
    for i,(m,d) in enumerate(models.items(),1):
        b=train(PM[dom,:d],y[dom],.01,check=j==0)
        H[i,where,j]=expit(predict(PM[mpi[where],:d],b))
        if m=="P":H[5,where,j]=expit(predict(X[mi[where],:d],b))
        coefs[s][m]={k:v.tolist() for k,v in b.items()}
common=np.isfinite(H).all(0)
assert np.array_equal(common,orig_valid&np.isfinite(H[1]))
# All full-fit candidates share the exact common support, including legacy comparison.
H=np.where(common[None],H,np.nan);validcells=common.sum(1)>=5
assert validcells.any()
H[:,~validcells,:]=np.nan;common=common&validcells[:,None]
assert np.array_equal(np.isfinite(H),np.broadcast_to(common,H.shape))
Q=np.where(common[:,:,None],q,np.nan)
N=len(mi);S=H[:,:,:,None]*Q[None]
audit["mass_closure"]=float(np.nanmax(abs(S.sum(3)-H)))
audit["q_replay"]=float(np.nanmax(abs(Q.sum(2)-1)))
# FD on matched support only. q floats from MD1 renormalized for numerical moments, not changed in stored cube.
Q0=np.where(common[:,:,None],q,0).astype(float)
Q0=np.divide(Q0,Q0.sum(2,keepdims=True),out=np.zeros_like(Q0),where=common[:,:,None])
FD={};height=[];mapstats={};layer_shares=[]
pkeys,pinv,pcnt=np.unique(oldparent[validcells],axis=0,return_inverse=True,return_counts=True)
def pe(v):
    a=np.asarray(v)[validcells]
    return float((np.bincount(pinv,weights=a,minlength=len(pkeys))/pcnt).mean())
for i,m in enumerate(maps):
    hh=np.where(common,H[i],0);U=np.divide(hh,hh.sum(1,keepdims=True),out=np.zeros_like(hh),where=validcells[:,None])
    W=U[:,:,None]*Q0;wt=W.sum(1)
    layer_shares.append(np.where(validcells[:,None],wt,np.nan))
    mh=wt@(np.arange(7)*5+2.5);height.append(np.where(validcells,mh,np.nan))
    FD[m]={}
    for d,Trait in {"skeletal":traits[:,3:5],"acoustic":traits[:,1:2]}.items():
        mu=U@Trait;V0=(U*np.sum((Trait[None,:,:]-mu[:,None,:])**2,axis=2)).sum(1)
        P=np.divide(W,wt[:,None,:],out=np.zeros_like(W),where=wt[:,None,:]>0)
        mus=np.einsum("nsz,sd->nzd",P,Trait)
        within=np.einsum("nsz,nsz->nz",P,np.sum((Trait[None,:,None,:]-mus[:,None,:,:])**2,axis=3))
        between=np.sum(wt*np.sum((mus-mu[:,None,:])**2,axis=2),axis=1)
        b=np.divide(between,V0,out=np.full(N,np.nan),where=validcells&(V0>1e-12))
        assert np.isfinite(b[validcells]).all()
        audit["fd_identity"]=max(audit["fd_identity"],float(np.max(abs(V0[validcells]-(wt*within).sum(1)[validcells]-between[validcells]))))
        DD=((Trait[:,None,:]-Trait[None,:,:])**2).sum(2)
        for k in np.flatnonzero(validcells)[::max(1,int(validcells.sum())//41)]:
            G=U[k]@DD@U[k];alpha=np.array([P[k,:,z]@DD@P[k,:,z] for z in range(7)])
            audit["rao_replay"]=max(audit["rao_replay"],abs(b[k]-(1-wt[k]@alpha/G)))
        FD[m][d]=(b,np.where(validcells[:,None],within,np.nan))
    mapstats[m]={"parent_equal_mean_height_m":pe(mh),"median_height_m":float(np.nanmedian(height[-1])),
                 "parent_equal_FD_pct":{d:100*pe(x[0]) for d,x in FD[m].items()},"median_FD_pct":{d:100*float(np.nanmedian(x[0])) for d,x in FD[m].items()}}
diffs={}
for m0,m1 in [("V","C6"),("P","V"),("P","C6"),("P_native","P"),("P","legacy")]:
    i,j=maps.index(m0),maps.index(m1)
    v={"median_abs_horizontal_score_change":float(np.nanmedian(abs(H[i]-H[j]))),"parent_equal_mean_abs_height_change_m":pe(abs(height[i]-height[j]))}
    for d in ["skeletal","acoustic"]:
        x=100*(FD[m0][d][0]-FD[m1][d][0])
        v[d+"_parent_mean_signed_pp"]=pe(x);v[d+"_parent_mean_abs_pp"]=pe(abs(x));v[d+"_native_median_abs_pp"]=float(np.nanmedian(abs(x)))
    diffs[m0+"-"+m1]=v
# NetCDF retains both H and fully calculated S; preserve provenance and non-supported cells.
ncpath=out/"multidimensional_sdm_v2.nc"
with Dataset(ncpath,"w",format="NETCDF4") as nc:
    nc.title="MD-SDM2 structural expert-range score × MD1 conditional height allocation"
    nc.interpretation="Class-balanced expert range-label score, not occupancy. Native direct transfer unvalidated. H and q separately fitted, no joint occurrence likelihood."
    nc.profile_source="GEDI absolute PAVD 2019-23; mean 12km profile, not obstacle volume"
    for k,n in [("model",len(maps)),("cell",N),("species",len(names)),("height",7),("bounds",2),("trait",5)]:nc.createDimension(k,n)
    nc.createVariable("model",str,("model",))[:]=np.array(maps,object)
    nc.createVariable("species",str,("species",))[:]=np.array(names,object)
    for k,x in [("row",native[:,0]),("col",native[:,1]),("parent_row",oldparent[:,0]),("parent_col",oldparent[:,1]),("n_parent_profile_cells",cnt[mpi])]:
        nc.createVariable(k,"i4",("cell",))[:]=x
    for k,x in [("lat",lat),("lon",lon),("x",xy[:,0]),("y",xy[:,1])]:nc.createVariable(k,"f8",("cell",))[:]=x
    nc.createVariable("height_m","f8",("height",))[:]=np.arange(7)*5+2.5
    nc.createVariable("height_bounds_m","f8",("height","bounds"))[:]=np.c_[np.arange(7)*5,np.arange(1,8)*5]
    nc.createVariable("PAVD","f4",("cell","height"),zlib=True)[:]=pavd
    nc.createVariable("vertical_extrapolation","i1",("cell","height"),zlib=True)[:]=flag
    nc.createVariable("vertical_training_taxon","i1",("species",))[:]=trained
    nc.createVariable("common_support","i1",("cell","species"),zlib=True)[:]=common
    nc.createVariable("legacy_horizontal_full","f4",("cell","species"),fill_value=np.nan,zlib=True)[:]=H0
    nc.createVariable("conditional_height_allocation","f4",("cell","species","height"),fill_value=np.nan,zlib=True)[:]=Q
    nc.createVariable("horizontal_score","f4",("model","cell","species"),fill_value=np.nan,zlib=True)[:]=H
    nc.createVariable("relative_suitability","f4",("model","cell","species","height"),fill_value=np.nan,zlib=True,complevel=4)[:]=S
    nc.createVariable("trait_FL_PF_AR_D3_D5","f8",("species","trait"))[:]=traits
    nc.createVariable("assemblage_mean_height_m","f4",("model","cell"),fill_value=np.nan,zlib=True)[:]=np.array(height)
    nc.createVariable("layer_share","f4",("model","cell","height"),fill_value=np.nan,zlib=True)[:]=np.array(layer_shares)
    for d in ["skeletal","acoustic"]:
        nc.createVariable(d+"_between_fraction","f4",("model","cell"),fill_value=np.nan,zlib=True)[:]=[FD[m][d][0] for m in maps]
        nc.createVariable(d+"_within_variance","f4",("model","cell","height"),fill_value=np.nan,zlib=True)[:]=[FD[m][d][1] for m in maps]
with Dataset(ncpath) as nc:
    assert nc["species"][:].tolist()==names
    for i,m in enumerate(maps):
        h=np.ma.filled(nc["horizontal_score"][i],np.nan);s=np.ma.filled(nc["relative_suitability"][i],np.nan)
        assert np.array_equal(np.isfinite(h),common) and np.array_equal(np.isfinite(s).all(2),common)
        audit["nc_replay"]=max(audit["nc_replay"],float(np.nanmax(abs(s.sum(2)-h))),float(np.nanmax(abs(h-H[i]))),float(np.nanmax(abs(s-S[i]))))
# Separate native fine transfer flags from coarse model validation.
fig,axs=plt.subplots(2,3,figsize=(13,8),constrained_layout=True)
for ax,m in zip(axs[0],["C6","P","P_native"]):
    k=maps.index(m);s=names.index("carollia_perspicillata")
    im=ax.scatter(lon,lat,c=H[k,:,s],s=2,cmap="viridis",vmin=0,vmax=1,linewidths=0)
    ax.set_title(m+" horizontal range score");ax.set_aspect("equal");fig.colorbar(im,ax=ax,shrink=.75)
for ax,d in zip(axs[1,:2],["skeletal","acoustic"]):
    x=100*(FD["P"][d][0]-FD["C6"][d][0]);v=max(float(np.nanmax(abs(x))),.01)
    im=ax.scatter(lon,lat,c=x,s=2,cmap="coolwarm",vmin=-v,vmax=v,linewidths=0)
    ax.set_title(d+" FD: P−C6 (pp)");ax.set_aspect("equal");fig.colorbar(im,ax=ax,shrink=.75)
im=axs[1,2].scatter(lon,lat,c=height[maps.index("P_native")]-height[maps.index("P")],s=2,cmap="coolwarm",linewidths=0)
axs[1,2].set_title("Native transfer − coarse (mean height m)");axs[1,2].set_aspect("equal");fig.colorbar(im,ax=axs[1,2],shrink=.75)
fig.suptitle("MD-SDM2: conditional structure-sensitive horizontal and vertical scores")
fig.savefig(out/"md2_structure_maps.png",dpi=160);plt.close(fig)
pd.DataFrame({"row":native[:,0],"col":native[:,1],"parent_row":oldparent[:,0],"parent_col":oldparent[:,1],"lat":lat,"lon":lon,"common_taxa":common.sum(1),**{m+"_height_m":height[i] for i,m in enumerate(maps)},**{m+"_"+d+"_between_pct":100*FD[m][d][0] for m in maps for d in ["skeletal","acoustic"]}}).to_csv(out/"cell_summary.csv.gz",index=False)
for k in ["gradient_fd","gradient_max","score_replay","q_replay","mass_closure","fd_identity","rao_replay","nc_replay"]:assert audit[k]<1e-5,(k,audit[k])
result={"status":"STRUCTURAL_HORIZONTAL_AND_MULTIHEIGHT_CUBE_COMPLETE","range_label_gate":gate,"independent_occupancy_gate":False,"vertical_gate":False,
        "n_native_source":len(X),"n_coarse_parents":npar,"n_parent_ge8":int(admit.sum()),"features":features,"source_value_keys":list(V),"source_ranges":{s:int(masks[s].sum()) for s in names},
        "old_cells":N,"common_cells":int(validcells.sum()),"common_parents":len(pkeys),"common_taxa":int(common.any(0).sum()),"common_species_height_values_per_model":int(common.sum()*7),
        "unmapped_common_species":[s for s,b in zip(names,common.any(0)) if not b],"full_fit_species":len(coefs),"settings":summ,"map_summary":mapstats,"map_contrasts":diffs,"audit":audit,"netcdf_sha256":filesha(ncpath)}
(out/"coefficients.json").write_text(json.dumps(coefs,indent=2))
(out/"result.json").write_text(json.dumps(result,indent=2,allow_nan=False))
print("MD2_RESULT "+json.dumps(result,allow_nan=False),flush=True)
