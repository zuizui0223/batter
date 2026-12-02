"""V81 — finite-footprint dimension under fixed scalar spatial covariance models."""
import io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.spatial.distance import cdist
from scipy.signal import fftconvolve
import macro_fd_v80_finite_footprint_dimension as b
a=b.a;j=b.j;h=b.h;v=b.v;ck=h.ck;sha=h.sha
OUT=Path("v81_spatial_dimension");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"818222c5abe48ea476a8e9c52e6bab734124c6ee"}
BINS=np.array([0,1.5,2.5,4.5,8.5,16.5,32.5,64.5,128.5,np.inf])
RANGES=np.array([1,2,4,8,16,32,64],float)
MODELS=["isotropic","directional"]
FIELDS=["pooled_delta","iid_residual","iid_pooling"]+[f"{m}_{k}" for m in MODELS for k in ["residual","change_from_iid"]]
TRI=np.triu_indices(8)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V81_STAGE",R["status"],flush=True)
def psd(M):
    ck(np.allclose(M,M.T,atol=1e-10,rtol=0),"matrix symmetry")
    e,U=np.linalg.eigh((M+M.T)/2)
    ck(e.min()>=-1e-9*max(1,float(e.max())),"matrix PSD")
    return np.maximum(e,0),U
def directional_kernel(rc,z,p):
    # Autocorrelation of zero-padded weighted fields. Not overlap-normalized.
    xy=rc-rc.min(0);shape=tuple(xy.max(0)+1)
    arr=np.zeros((*shape,8))
    arr[xy[:,0],xy[:,1]]=np.sqrt(p[:,None])*z
    cor=sum(fftconvolve(arr[:,:,k],arr[::-1,::-1,k],mode="full") for k in range(8))/8
    cor=(cor+cor[::-1,::-1])/2
    center=np.array(shape)-1
    ck(abs(cor[tuple(center)]-1)<1e-9,"directional zero-lag")
    off=xy[:,None,:]-xy[None,:,:]+center
    K=cor[off[:,:,0],off[:,:,1]]
    ck(np.allclose(np.diag(K),1,atol=1e-9,rtol=0),"directional diagonal")
    return K
def fit_kernels(rc,z,p):
    n=len(rc);i,k=np.triu_indices(n,1)
    distance=cdist(rc,rc);d=distance[i,k]
    w=p[i]*p[k];gamma=np.sum((z[i]-z[k])**2,axis=1)/16
    bins=np.searchsorted(BINS,d,side="right")-1
    ck((bins>=0).all() and (bins<len(BINS)-1).all(),"distance bins")
    # Independent nugget and seven exponential correlations.
    basis=np.column_stack([np.zeros(len(d)),np.exp(-d[:,None]/RANGES)])
    tab=[];X=[];y=[];ind=[]
    for t in range(len(BINS)-1):
        m=bins==t;nn=int(m.sum())
        if not nn:continue
        wt=w[m]/w[m].sum()
        empirical=float(wt@gamma[m]);model=1-wt@basis[m]
        row=dict(bin=t,lower=float(BINS[t]),upper=float(BINS[t+1]) if np.isfinite(BINS[t+1]) else None,pairs=nn,weight=float(w[m].sum()),empirical=empirical,used=nn>=100)
        tab.append(row)
        if nn>=100:
            X.append(model);y.append(empirical);ind.append(t)
    ck(len(X)>=4,"semivariogram support")
    X=np.array(X);y=np.array(y)
    def fun(c):return float(np.mean((X@c-y)**2))
    def jac(c):return 2*X.T@(X@c-y)/len(y)
    result=minimize(fun,np.full(8,1/8),jac=jac,method="SLSQP",bounds=[(0,1)]*8,constraints=[{"type":"eq","fun":lambda c:c.sum()-1,"jac":lambda c:np.ones(8)}],options={"ftol":1e-13,"maxiter":1000})
    ck(result.success and result.x.min()>=-1e-10 and abs(result.x.sum()-1)<1e-9,"semivariogram optimizer")
    c=np.maximum(result.x,0);c/=c.sum()
    K=c[0]*np.eye(n)
    for scale,coef in zip(RANGES,c[1:]):K+=coef*np.exp(-distance/scale)
    K2=directional_kernel(rc,z,p)
    diag={}
    for name,Q in [("isotropic",K),("directional",K2)]:
        ck(np.allclose(np.diag(Q),1,rtol=0,atol=1e-9),"kernel diagonal")
        # Full regional PSD checked by construction (positive kernel mixture / autocorrelation).
        # Numerically check its full eigensystem, not just the focal submatrices.
        ev=np.linalg.eigvalsh((Q+Q.T)/2)
        ck(ev.min()>=-1e-8*max(1,float(ev.max())),"regional kernel PSD")
        errors=[]
        for row in tab:
            m=bins==row["bin"];pred=float(np.average(1-Q[i[m],k[m]],weights=w[m]))
            row[name]=pred
            if row["used"]:errors.append((pred-row["empirical"])**2)
        diag[name]=dict(rms=float(np.sqrt(np.mean(errors))),min_eigenvalue=float(ev.min()),min_correlation=float(Q.min()),max_correlation=float(Q.max()))
    ck(abs(diag["isotropic"]["rms"]**2-fun(c))<1e-10,"bin fit replay")
    return {"isotropic":K,"directional":K2},{"bins":tab,"mixture":c.tolist(),"ranges_cells":RANGES.tolist(),"diagnostics":diag}
def spatial_spectrum(L,K):
    e,U=psd(L);sqrtL=(U*np.sqrt(e))@U.T
    psd(K)
    H=sqrtL@K@sqrtL
    H=(H+H.T)/2
    s,_=psd(H);ck(s.sum()>1e-12,"positive scatter expectation")
    ck(abs(s.sum()-np.trace(L@K))<1e-10*(1+s.sum()),"trace identity")
    return H,float(s.sum()**2/(s@s))
def toy():
    rc=np.array([(i,k) for i in range(15) for k in range(15)])
    rng=np.random.default_rng(482);z=rng.normal(size=(len(rc),8))
    p=rng.uniform(.5,1.5,len(rc));p/=p.sum();z-=p@z
    e,U=np.linalg.eigh(z.T@(p[:,None]*z));z=z@((U*(e**-.5))@U.T)
    models,_=fit_kernels(rc,z,p)
    Q=models["directional"]
    # Direct finite-shift autocorrelation, with zero outside the supported lattice.
    lookup={tuple(x):i for i,x in enumerate(rc)}
    shift=np.array([2,3]);s=0.
    for i,x in enumerate(rc):
        k=lookup.get(tuple(x+shift))
        if k is not None:s+=np.sqrt(p[i]*p[k])*(z[i]@z[k])/8
    ck(abs(s-Q[0,lookup[tuple(shift)]])<1e-10,"literal directional correlation")
    n=8;q=np.full(n,1/n);L=np.diag(q)-np.outer(q,q)
    H,df=spatial_spectrum(L,np.eye(n));ck(np.max(abs(H-L))<1e-10 and abs(df-(n-1))<1e-10,"iid limit")
    for K in models.values():
        H,df=spatial_spectrum(L,K[:n,:n])
        G=np.eye(8);b.gaussian(H,G,1234)
def calculate(cell,prior,prev,names,M,shape,scale,tag):
    rows=[];err=[];idx={n:i for i,n in enumerate(names)}
    vv=prev.set_index(["region","species","design"],verify_integrity=True)
    for region,c in cell.groupby("region"):
        c=c.sort_values(["row","col"]).reset_index(drop=True);rc=c[["row","col"]].to_numpy(int);ids=np.ravel_multi_index(rc.T,shape);geo=h.build_geometry(rc)
        x=c[a.CLIM+[f"mean{scale}","lower_PAVD_fraction"]].to_numpy()
        oo=prior[prior.region==region];cache={s:np.flatnonzero(M[idx[s],ids]) for s in oo.species.unique()}
        for design,sub in oo.groupby("design"):
            p=v.v66.weights(rc,design);z,r,bg,_=a.project(x,p)
            models,diag=fit_kernels(rc,z,p);R.setdefault("spatial_background",{}).setdefault(tag,{})[region+"_"+design]=diag
            for _,old in sub.iterrows():
                s=old.species;pr=vv.loc[(region,s,design)];ix=cache[s];ck(len(ix)==int(pr.n) and 5<=len(ix)<=31,"footprint count")
                q=v.v66.weights(rc[ix],design);L,mass=b.laplacian(geo,ix,q)
                O=b.matrix(np.array([old[f"M_O_{i}_{k}"] for i,k in zip(*TRI)]))
                G=b.matrix(np.array([old[f"M_G_{i}_{k}"] for i,k in zip(*TRI)]))
                edO=float(b.dimension(O));edG=float(b.dimension(G));seed=int(sha(f"{tag}|{design}|{region}|{s}".encode())[:16],16)
                ck(seed==int(pr.seed),"seed replay")
                iid,se,me,te,rank=b.gaussian(L,G,seed)
                re=max(abs(mass-old.mass),abs(mass-pr.mass),np.max(abs(z[ix].T@L@z[ix]-O)/(1+abs(O))),abs(edO-pr.dimension_O),abs(edG-pr.dimension_G),abs(iid-pr.gaussian_dimension),abs(se-pr.mcse),abs(me-pr.mc_matrix_relative_error),abs(te-pr.mc_trace_relative_error))
                ck(re<1e-10 and mass>=.95-1e-12 and rank==pr.graph_rank,"V80 graph and iid replay");err.append(float(re))
                ev=np.linalg.eigvalsh(L);edf=float(ev.sum()**2/(ev@ev))
                row=dict(region=region,species=s,family=old.family,genus=old.genus,design=design,n=len(ix),mass=mass,dimension_O=edO,dimension_G=edG,pooled_delta=edO-edG,iid_dimension=iid,iid_residual=edO-iid,iid_pooling=iid-edG,iid_effective_df=edf,seed=str(seed))
                for name,K in models.items():
                    H,df=spatial_spectrum(L,K[np.ix_(ix,ix)])
                    d,mcse,materr,trerr,hrank=b.gaussian(H,G,seed)
                    ck(hrank<=rank and df<=hrank+1e-8,"spatial rank")
                    residual=edO-d;change=d-iid
                    ck(abs(row["pooled_delta"]-residual-change-row["iid_pooling"])<1e-12,"decomposition")
                    row.update({f"{name}_{k}":val for k,val in dict(dimension=d,residual=residual,change_from_iid=change,effective_df=df,rank=hrank,mcse=mcse,mc_matrix_relative_error=materr,mc_trace_relative_error=trerr).items()})
                rows.append(row)
        print("V81_REGION",tag,region,len(oo),flush=True);save()
    d=pd.DataFrame(rows);ck(len(d)==463 and not d.duplicated(["region","species","design"]).any(),"roster")
    R.setdefault("replay",{})[tag]=max(err);d.to_csv(OUT/f"{tag}_spatial.csv",index=False)
    return d
def summarize(d):
    rng=np.random.default_rng(20261202);out={}
    meanfields=["dimension_O","dimension_G","iid_dimension","iid_effective_df"]+[f"{m}_{k}" for m in MODELS for k in ["dimension","effective_df","mcse","mc_matrix_relative_error","mc_trace_relative_error"]]
    for design,g in d.groupby("design"):
        w=h.weights(g)
        out[design]=dict(rows=len(g),means={k:float(w@g[k]) for k in meanfields},screens={k:j.screen(g,g[k].to_numpy(),w,rng) for k in FIELDS})
    return out
def read_archive(path,hash_,suffix,digests):
    raw=Path(path).read_bytes();ck(sha(raw)==hash_,"archive "+path)
    with zipfile.ZipFile(io.BytesIO(raw)) as zz:
        ck(zz.testzip() is None,"CRC "+path)
        return {tag:h.read(zz,tag+suffix,digest) for tag,digest in digests}
def main():
    toy()
    prior=read_archive("v79.zip","7dd343860ac7cc17f4f628cc6d8aaaef1436a3766d244df53db9e9a1329379e9","_orthogonal.csv",[("full10","3312e999319405d9b9595664089e0a1ce94abf3172e515be3778337d10de52e9"),("common5","5d39f7f68b62f6a466f92d5d080fc1cac54e16877111dd46b34ad0771c06d3fc"),("common10","6abfbb82ccb37244c4302f5129bc1290042629e2e7c754fd5ebd00e62c7a6ba9")])
    prev=read_archive("v80.zip","4d95f316cde74fb01965a5a80309b1d9b69d54a6acafb1d9048383588071aa95","_calibration.csv",[("full10","f4e9ff1aabf75cbf82fa5998b07531d272533dcf57769701fcccc1ec6676d2be"),("common5","fafa58164be6a4e10c20b8c2544178b890c4dae80a67709421c5c5132bca60c8"),("common10","eaf49967f469fb884cedba95e166f18b280e49a4af282a43bfc733a8127a164f")])
    raw=Path("v78.zip").read_bytes();ck(sha(raw)=="0ea10c6f995336a24b3235c633858fabd42dc2a7dac4a6305c299dbc4b5a1dcd","V78 archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as zz:
        ck(zz.testzip() is None,"CRC V78");full=h.read(zz,"full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95");common=h.read(zz,"common_cell_climate.csv","71ceaa59b9aa182cdcf96bf7f2f7f328a42da2942f241e017e092f76028a5cdd")
    ck(len(full)==2487 and len(common)==2477 and all(len(a)==463 for a in list(prior.values())+list(prev.values())),"frames")
    names,M,shape,crs,T=v.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"maps");ck(v.blob((Path("phylacine")/v.META).read_bytes())=="f2538374945f602f7c148d1a534be491895cd6e1","metadata")
    R["status"]="CALIBRATION";save();results={}
    for tag,cell,scale in [("full10",full,10),("common5",common,5),("common10",common,10)]:
        results[tag]=summarize(calculate(cell,prior[tag],prev[tag],names,M,shape,scale,tag));R["results"]=results;save()
    primary=results["full10"]["cell"]["screens"]
    R["screens"]={k:{label:bool(primary[k][label] and all(s*a["screens"][k]["mean"]>0 for f in results.values() for a in f.values())) for s,label in [(1,"positive"),(-1,"negative")]} for k in FIELDS}
    R["both_spatial_residual_negative"]=all(R["screens"][m+"_residual"]["negative"] for m in MODELS)
    R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
