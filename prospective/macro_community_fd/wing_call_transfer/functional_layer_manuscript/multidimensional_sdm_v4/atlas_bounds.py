"""Exact partial identification of seven-band atlas, conditional on hypothetical K."""
import sys, json, hashlib, zipfile, itertools
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

path,out=Path(sys.argv[1]),Path(sys.argv[2])
out.mkdir(parents=True,exist_ok=True)
def fsha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def need(x,msg):
    if not x:raise ValueError(msg)
need(fsha(path)=="e27181bec6d9b3348744b959fc0747a966165a38fcc89b33d6a62eba1bbbbdb2","ZIP digest")
with zipfile.ZipFile(path) as z:
    need(z.testzip() is None,"CRC")
    n="multidimensional_sdm_full.nc";z.extract(n,out)
nc=out/n
need(fsha(nc)=="ee5e5f85f053783aa5bb23950ec52238b32943c936c55a3d878e5f1af5268b0d","NetCDF digest")
with h5py.File(nc,"r") as f:
    get=lambda k:f[k][:]
    strings=lambda k:[v.decode() if isinstance(v,bytes) else str(v) for v in get(k)]
    names=strings("species");models=strings("model")
    common=get("common_support").astype(bool);q0=get("conditional_height_allocation").astype(float)
    h0=f["horizontal_score"][models.index("V")].astype(float)
    trait=get("trait_FL_PF_AR_D3_D5").astype(float);z=get("height_m")
    old=get("original_atlas").astype(bool);clear=get("inside_original_hull").astype(bool)&~get("vertical_extrapolation").astype(bool).any(1)
    lat,lon=get("lat"),get("lon")
    par=np.column_stack([get("parent_row"),get("parent_col")])
    row,col=get("row"),get("col")
    fd0={d:f[d+"_between_fraction"][models.index("V")].astype(float) for d in ("skeletal","acoustic")}
    mh0=f["assemblage_mean_height_m"][models.index("V")].astype(float)
nc.unlink()
N,S=common.shape
need((N,S)==(53941,29) and common.sum()*7==8635417 and common.any(0).sum()==28,"shape/support")
need(np.array_equal(z,np.arange(7)*5+2.5),"height")
need(np.array_equal(np.isfinite(h0),common) and np.array_equal(np.isfinite(q0).all(2),common),"missingness")
q=np.nan_to_num(q0,nan=0);h=np.nan_to_num(h0,nan=0)
need((q[common]>0).all() and (h[common]>0).all(),"positive support")
q/=np.where(common,q.sum(2),1)[:,:,None];w=h/h.sum(1,keepdims=True)
nom=q@z;upper=q[:,:,4:].sum(2)
need(np.max(abs((w*nom).sum(1)-mh0))<3e-6,"nominal height replay")
a,b=np.triu_indices(S,1);pair=common[:,a]&common[:,b];npair=pair.sum(1)
need((npair>0).all(),"pair support")
groups={"all":np.ones(N,bool),"old":old,"new":~old,"both_clear":clear,"new_both_clear":~old&clear}
parent={}
for g,sel in groups.items():
    _,ix,n=np.unique(par[sel],axis=0,return_inverse=True,return_counts=True)
    parent[g]=(sel,ix,n)
def pe(v,g):
    sel,ix,n=parent[g]
    return float(np.mean(np.bincount(ix,weights=np.asarray(v)[sel])/n))
def meanbounds(K):
    # Fractional-linear extrema: sorted prefix/suffix corners. q zero off-support.
    cq=np.concatenate([np.zeros((N,S,1)),np.cumsum(q,axis=2)],axis=2)
    cz=np.concatenate([np.zeros((N,S,1)),np.cumsum(q*z,axis=2)],axis=2)
    lo=np.full((N,S),np.inf);hi=np.full((N,S),-np.inf)
    for j in range(8):
        lo=np.minimum(lo,(nom+(K-1)*cz[:,:,j])/(1+(K-1)*cq[:,:,j]))
        hi=np.maximum(hi,(nom+(K-1)*(nom-cz[:,:,j]))/(1+(K-1)*(np.where(common,1.,0.)-cq[:,:,j])))
    return lo,hi
def upperbounds(K):
    return upper/(upper+K*(1-upper)), K*upper/(K*upper+1-upper)
def rank(lo,hi):
    robust=pair&((lo[:,a]>hi[:,b]+1e-12)|(lo[:,b]>hi[:,a]+1e-12))
    return robust.sum(1),robust.sum(1)/npair
def covbounds(lo,hi,tr):
    mu=w@tr
    coef=w[:,:,None]*(tr[None,:,:]-mu[:,None,:])
    cl=np.sum(np.where(coef>=0,coef*lo[:,:,None],coef*hi[:,:,None]),axis=1)
    ch=np.sum(np.where(coef>=0,coef*hi[:,:,None],coef*lo[:,:,None]),axis=1)
    return cl,ch
def near0(lo,hi):return np.maximum(np.maximum(lo,-hi),0.)
def moments(p,tr):
    wt=w[:,:,None]*p
    layer=wt.sum(1);mu=w@tr
    mt=np.einsum("nsh,sd->nhd",wt,tr)/layer[:,:,None]
    B=np.sum(layer*np.sum((mt-mu[:,None,:])**2,2),1)
    G=np.sum(w*np.sum((tr[None,:,:]-mu[:,None,:])**2,2),1)
    return B/G,G
domains={"skeletal":trait[:,3:5],"acoustic":trait[:,1:2]}
gamma={d:moments(q,tr)[1] for d,tr in domains.items()}
audit={"nominal_fd_max_error":0.,"corner_mean_error":0.,"corner_upper_error":0.,"max_random_bound_violation":0.,"max_nesting_violation":0.,"corner_checks":0,"random_fd_checks":0}
for d,tr in domains.items():
    v,_=moments(q,tr);audit["nominal_fd_max_error"]=max(audit["nominal_fd_max_error"],float(abs(v-fd0[d]).max()))
need(audit["nominal_fd_max_error"]<2e-6,"nominal FD replay")
inds=np.argwhere(common)
pick=inds[np.linspace(0,len(inds)-1,103,dtype=int)]
corn=np.asarray(list(itertools.product([0,1],repeat=7)),float)
Ks=[1,1.25,1.5,2,3,4]
R={"status":"CONDITIONAL_BOUND_COMPLETE","K_is_hypothetical":True,"occupancy_gate":False,"vertical_calibration_gate":False,"cells":N,"species":int(common.any(0).sum()),"pairs":int(npair.sum()),"scenarios":{},"audit":audit}
D=pd.DataFrame({"row":row,"col":col,"lat":lat,"lon":lon,"parent_row":par[:,0],"parent_col":par[:,1],"old":old,"both_clear":clear,"pair_count":npair,"nominal_mean_m":(w*nom).sum(1)})
rng=np.random.default_rng(20261205);prev=None;prevfd=None
for K in Ks:
    lo,hi=meanbounds(K);ul,uh=upperbounds(K)
    need(np.all(lo[common]<=nom[common]+1e-10) and np.all(hi[common]>=nom[common]-1e-10),"nominal contained")
    if prev is not None:
        audit["max_nesting_violation"]=max(audit["max_nesting_violation"],float(np.max(lo-prev[0])),float(np.max(prev[1]-hi)),float(np.max(ul-prev[2])),float(np.max(prev[3]-uh)))
    prev=(lo,hi,ul,uh)
    for i,j in pick:
        c=1+(K-1)*corn
        pp=q[i,j]*c;pp/=pp.sum(1,keepdims=True)
        mm=pp@z;uu=pp[:,4:].sum(1)
        audit["corner_mean_error"]=max(audit["corner_mean_error"],abs(mm.min()-lo[i,j]),abs(mm.max()-hi[i,j]))
        audit["corner_upper_error"]=max(audit["corner_upper_error"],abs(uu.min()-ul[i,j]),abs(uu.max()-uh[i,j]))
        audit["corner_checks"]+=1
    nr,rr=rank(lo,hi);nu,ru=rank(ul,uh)
    mlo=(w*lo).sum(1);mhi=(w*hi).sum(1);tag=str(K).replace(".","p")
    D["mean_lo_"+tag]=mlo;D["mean_hi_"+tag]=mhi;D["rank_mean_"+tag]=rr;D["rank_upper_"+tag]=ru
    res={};fd={};sign={}
    # Fixed random feasible perturbation, independent direct variance calculation on all cells.
    p=q*rng.uniform(1,K,q.shape);p/=np.where(common,p.sum(2),1)[:,:,None]
    for d,tr in domains.items():
        cl,ch=covbounds(lo,hi,tr);al,ah=covbounds(ul,uh,tr)
        zlb=np.sum(near0(cl,ch)**2,1)/225/gamma[d]
        alb=4*np.sum(near0(al,ah)**2,1)/gamma[d]
        fd[d]=np.maximum(zlb,alb)
        need(np.all(fd[d]<=fd0[d]+2e-6),"bound nominal")
        if prevfd is not None:need(np.all(fd[d]<=prevfd[d]+1e-10),"FD bound nesting")
        pv,_=moments(p,tr)
        audit["max_random_bound_violation"]=max(audit["max_random_bound_violation"],float(np.max(fd[d]-pv)))
        audit["random_fd_checks"]+=N
        D[d+"_FD_lb_"+tag]=fd[d]
        for j,axis in enumerate(["D3","D5"] if d=="skeletal" else ["PF"]):
            sign[axis]={"mean":(cl[:,j]>1e-12)|(ch[:,j]<-1e-12),"upper":(al[:,j]>1e-12)|(ah[:,j]<-1e-12)}
            D[axis+"_cov_mean_sign_"+tag]=np.where(cl[:,j]>1e-12,1,np.where(ch[:,j]<-1e-12,-1,0))
            D[axis+"_cov_upper_sign_"+tag]=np.where(al[:,j]>1e-12,1,np.where(ah[:,j]<-1e-12,-1,0))
    prevfd=fd
    for g,sel in groups.items():
        res[g]={"cells":int(sel.sum()),"parents":len(parent[g][2]),"pairs":int(npair[sel].sum()),
            "robust_mean_pairs":int(nr[sel].sum()),"robust_upper_pairs":int(nu[sel].sum()),
            "robust_mean_parent_equal":pe(rr,g),"robust_upper_parent_equal":pe(ru,g),
            "mean_width_m_parent_equal":pe(mhi-mlo,g),
            "mean_lo_m_parent_equal":pe(mlo,g),"mean_hi_m_parent_equal":pe(mhi,g),
            "FD_lower_bound_parent_equal_pct":{d:100*pe(v,g) for d,v in fd.items()},
            "FD_nominal_parent_equal_pct":{d:100*pe(v,g) for d,v in fd0.items()},
            "positive_FD_lower_bound_parent_equal":{d:pe(v>1e-12,g) for d,v in fd.items()},
            "covariance_sign_robust_parent_equal":{axis:{x:pe(v,g) for x,v in m.items()} for axis,m in sign.items()}}
    R["scenarios"][str(K)]=res
    print("MD4A_K",K,json.dumps(res["all"]),flush=True)
need(audit["corner_mean_error"]<1e-10 and audit["corner_upper_error"]<1e-10 and audit["max_random_bound_violation"]<1e-10 and audit["max_nesting_violation"]<1e-10,"verification")
D.to_csv(out/"cell_bounds.csv.gz",index=False)
fig,axs=plt.subplots(2,2,figsize=(11,9),constrained_layout=True)
for ax,k,caption in zip(axs.flat,["rank_mean_1p5","rank_mean_2","skeletal_FD_lb_1p5","acoustic_FD_lb_1p5"],["Mean-height ranks robust, K=1.5","Mean-height ranks robust, K=2","Guaranteed skeletal FD lower bound, K=1.5","Guaranteed acoustic FD lower bound, K=1.5"]):
    val=D[k].values*(100 if "FD" in k else 1)
    sc=ax.scatter(lon,lat,c=val,s=2,linewidths=0);ax.set_title(caption);ax.set_aspect("equal");fig.colorbar(sc,ax=ax,shrink=.7)
fig.savefig(out/"detection_robustness.png",dpi=160);plt.close(fig)
(out/"result.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
print("MD4A_COMPLETE",json.dumps(audit),flush=True)
