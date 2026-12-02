"""V80 finite-footprint and nonlinear pooling diagnostics, frozen before results."""
import io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import macro_fd_v79_orthogonal_environmental_breadth as a
j=a.j;h=a.h;v=a.v;ck=h.ck;sha=h.sha
OUT=Path("v80_finite_footprint");OUT.mkdir(exist_ok=True)
R={"status":"START","protocol":"f4c2505ad868c507cc8c7a867cf68c456ed26411"}
NDRAW=1999
TRI=np.triu_indices(8)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V80_STAGE",R["status"],flush=True)
def matrix(x):
    M=np.zeros((8,8));M[TRI]=x;M[(TRI[1],TRI[0])]=x;return M
def dimension(M):
    trace=np.trace(M,axis1=-2,axis2=-1);den=8*np.sum(M*M,axis=(-2,-1))
    ck(np.all(trace>0) and np.all(den>0),"positive scatter")
    out=trace**2/den;ck(np.all((out>0)&(out<=1+1e-10)),"dimension bounds");return out
def translations(rc,ix):
    # Preserve the exact full footprint, orientation and relative point weights.
    anchor=rc[ix[0]];offset=rc[ix]-anchor
    lookup={tuple(row):i for i,row in enumerate(rc)};focal=set(ix.tolist());out=[]
    for k,xy in enumerate(rc):
        if k in focal:continue
        dst=[lookup.get(tuple(xy+d),-1) for d in offset]
        if all(i>=0 and i not in focal for i in dst):out.append(dst)
    ans=np.asarray(out,dtype=int).reshape(-1,len(ix))
    if len(ans):
        ck(np.all(rc[ans]-rc[ans[:,0,None]]==offset[None,:,:]),"translation geometry")
        ck(len(np.unique(ans,axis=0))==len(ans),"unique translation")
    return ans
def laplacian(geo,ix,q):
    key=geo[0];n=len(key);m=np.ones(n,bool);m[ix]=False;rest=np.flatnonzero(m)
    available=np.bincount(key[np.ix_(rest,rest)].ravel(),minlength=len(geo[2])-1)>0
    keep=available[key[np.ix_(ix,ix)]]
    W=np.outer(q,q)*keep;mass=W.sum();ck(mass>0 and np.allclose(W,W.T,rtol=0,atol=1e-15),"symmetric weights")
    W/=mass;L=np.diag(W.sum(1))-W;ck(np.max(abs(L.sum(1)))<1e-12,"Laplacian centered")
    return L,float(mass)
def weighted_cov(z,q):
    mean=np.einsum("i,...ij->...j",q,z);r=z-mean[...,None,:]
    return np.einsum("i,...ij,...ik->...jk",q,r,r)
def gaussian(L,G,seed):
    ev=np.linalg.eigvalsh(L);ge,U=np.linalg.eigh(G)
    ck(ev.min()>-1e-10 and ge.min()>-1e-10 and ev.sum()>0,"PSD model matrices")
    ev=np.maximum(ev,0);ge=np.maximum(ge,0);tr=ev.sum();keep=ev>1e-14*tr
    A=(U*np.sqrt(ge))@U.T
    rng=np.random.default_rng(seed)
    Z=rng.standard_normal((NDRAW,int(keep.sum()),8))@A
    Z*=np.sqrt(ev[keep]/tr)[None,:,None]
    M=np.einsum("nki,nkj->nij",Z,Z)
    d=dimension(M)
    expected=A.T@A*(ev[keep].sum()/tr)
    ck(np.max(abs(expected-G))<1e-10*(1+np.max(abs(G))),"Gaussian expectation")
    err=float(np.linalg.norm(M.mean(0)-G)/np.linalg.norm(G))
    return float(d.mean()),float(d.std(ddof=1)/np.sqrt(NDRAW)),err,float(np.trace(M.mean(0))/np.trace(G)-1),int(keep.sum())
def toy():
    rc=np.array([(i,k) for i in range(5) for k in range(5)]);ix=np.array([0,1,5,6])
    got=translations(rc,ix);lookup={tuple(x):i for i,x in enumerate(rc)};literal=[]
    for dr in range(-4,5):
        for dc in range(-4,5):
            yy=[lookup.get(tuple(rc[i]+[dr,dc]),-1) for i in ix]
            if all(x>=0 and x not in ix for x in yy):literal.append(tuple(yy))
    ck(set(map(tuple,got))==set(literal),"literal translation census")
    rng=np.random.default_rng(45);z=rng.normal(size=(len(rc),8));q=rng.uniform(.1,1,len(ix));q/=q.sum();L,m=laplacian(h.build_geometry(rc),ix,q)
    ck(abs(m-1)<1e-12 and np.max(abs(z[ix].T@L@z[ix]-weighted_cov(z[ix],q)))<1e-12,"toy graph/covariance identity")
    for ids in got:ck(np.allclose(weighted_cov(z[ids],q),z[ids].T@(np.diag(q)-np.outer(q,q))@z[ids],atol=1e-12),"toy translated covariance")
    gaussian(L,np.eye(8),1234)
def calculate(cell,prior,names,M,shape,scale,tag):
    rows=[];errors=[];idx={n:i for i,n in enumerate(names)}
    for region,c in cell.groupby("region"):
        c=c.sort_values(["row","col"]).reset_index(drop=True);rc=c[["row","col"]].to_numpy(int);ids=np.ravel_multi_index(rc.T,shape);geo=h.build_geometry(rc)
        m=c.lower_PAVD_fraction.to_numpy();D=m*(1-m);F=D*c.eta.to_numpy();f=np.c_[D,F]
        x=c[a.CLIM+[f"mean{scale}","lower_PAVD_fraction"]].to_numpy();oo=prior[prior.region==region]
        cache={}
        for s in oo.species.unique():
            ix=np.flatnonzero(M[idx[s],ids]);ck(5<=len(ix)<=31,"footprint size");tt=translations(rc,ix)
            cache[s]=(ix,tt,len(np.unique(rc[tt[:,0]]//5,axis=0)) if len(tt) else 0)
        for design,sub in oo.groupby("design"):
            p=v.v66.weights(rc,design);z,r,bg,_=a.project(x,p)
            for _,old in sub.iterrows():
                ix,tt,blocks=cache[old.species];q=v.v66.weights(rc[ix],design);O0,G0,mass=a.calc(rc,z,r,x,f,ix,p,q,geo)
                O=matrix(O0[:36]);G=matrix(G0[:36]);priorO=matrix(np.array([old[f"M_O_{i}_{k}"] for i,k in zip(*TRI)]));priorG=matrix(np.array([old[f"M_G_{i}_{k}"] for i,k in zip(*TRI)]))
                L,mass2=laplacian(geo,ix,q)
                err=max(np.max(abs(O-priorO)/(1+abs(priorO))),np.max(abs(G-priorG)/(1+abs(priorG))),abs(mass-old.mass),abs(mass-mass2),np.max(abs(z[ix].T@L@z[ix]-O)/(1+abs(O))),abs(dimension(O)-old.effective_dimension_O),abs(dimension(G)-old.effective_dimension_G))
                ck(err<1e-10 and mass>=.95-1e-12,"V79 and graph replay");errors.append(float(err))
                edO=float(dimension(O));edG=float(dimension(G));seed=int(sha(f"{tag}|{design}|{region}|{old.species}".encode())[:16],16)
                edN,mcse,materr,trerr,rank=gaussian(L,G,seed)
                ck(edO<=min(8,rank)/8+1e-9,"observed rank bound")
                row=dict(region=region,species=old.species,family=old.family,genus=old.genus,design=design,n=len(ix),mass=mass,graph_rank=rank,translations=len(tt),anchor_blocks=blocks,admitted=bool(len(tt)>=5 and blocks>=2),dimension_O=edO,dimension_G=edG,pooled_delta=edO-edG,gaussian_dimension=edN,gaussian_residual=edO-edN,gaussian_pooling=edN-edG,mcse=mcse,mc_matrix_relative_error=materr,mc_trace_relative_error=trerr,seed=str(seed))
                ck(abs(row["pooled_delta"]-row["gaussian_residual"]-row["gaussian_pooling"])<1e-12,"Gaussian decomposition")
                if len(tt):
                    ck(abs(mass-1)<1e-10,"complete translation implies complete pair support")
                    C=weighted_cov(z[tt],q);dc=dimension(C);avg=float(dc.mean());pool=float(dimension(C.mean(0)))
                    row.update(coherent_mean=avg,coherent_pooled=pool,coherent_residual=edO-avg,coherent_pooling=avg-pool,coherent_vs_original=pool-edG,coherent_mc_variance=float(dc.var()))
                    ck(abs(row["pooled_delta"]-row["coherent_residual"]-row["coherent_pooling"]-row["coherent_vs_original"])<1e-12,"coherent decomposition")
                rows.append(row)
        print("V80_REGION",tag,region,len(oo),flush=True)
    d=pd.DataFrame(rows);ck(len(d)==463 and not d.duplicated(["region","species","design"]).any(),"roster")
    R.setdefault("replay",{})[tag]=max(errors);return d
def summarize(d,tag):
    rng=np.random.default_rng(20261202);out={}
    gfields=["pooled_delta","gaussian_residual","gaussian_pooling"];cfields=["coherent_residual","coherent_pooling","coherent_vs_original"]
    for design,q in d.groupby("design"):
        w=h.weights(q);sub=q[q.admitted].copy();support=[]
        for region,s in q.groupby("region"):
            t=sub[sub.region==region]
            support.append(dict(region=region,original=len(s),admitted=len(t),families=t.family.nunique(),pass_gate=bool(len(t)>=20 and t.family.nunique()>=5 and len(t)>=.7*len(s))))
        gate=all(x["pass_gate"] for x in support)
        a=dict(rows=len(q),support=support,support_pass=gate,translation_quantiles=np.quantile(q.translations,[0,.25,.5,.75,1]).tolist(),any_translations=int((q.translations>0).sum()),gaussian={k:j.screen(q,q[k].to_numpy(),w,rng) for k in gfields},means={k:float(w@q[k]) for k in ["dimension_O","dimension_G","gaussian_dimension","mcse","mc_matrix_relative_error","mc_trace_relative_error"]})
        if gate:
            ww=h.weights(sub);a["coherent"]={k:j.screen(sub,sub[k].to_numpy(),ww,rng) for k in cfields};a["coherent_means"]={k:float(ww@sub[k]) for k in ["dimension_O","dimension_G","coherent_mean","coherent_pooled"]}
        out[design]=a
    # Preserve all support and Gaussian diagnostics, but suppress coherent outcomes in failed design summaries and files.
    ccols=[k for k in d if k.startswith("coherent_")]
    d.drop(columns=ccols).to_csv(OUT/f"{tag}_calibration.csv",index=False)
    ok={k for k,val in out.items() if val["support_pass"]}
    if ok:d[d.admitted&d.design.isin(ok)].to_csv(OUT/f"{tag}_coherent_admitted.csv",index=False)
    return out
def main():
    toy();raw=Path("v79.zip").read_bytes();ck(sha(raw)=="7dd343860ac7cc17f4f628cc6d8aaaef1436a3766d244df53db9e9a1329379e9","V79 archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as zz:
        ck(zz.testzip() is None,"CRC V79");prior={tag:h.read(zz,tag+"_orthogonal.csv",digest) for tag,digest in [("full10","3312e999319405d9b9595664089e0a1ce94abf3172e515be3778337d10de52e9"),("common5","5d39f7f68b62f6a466f92d5d080fc1cac54e16877111dd46b34ad0771c06d3fc"),("common10","6abfbb82ccb37244c4302f5129bc1290042629e2e7c754fd5ebd00e62c7a6ba9")]}
    raw=Path("v78.zip").read_bytes();ck(sha(raw)=="0ea10c6f995336a24b3235c633858fabd42dc2a7dac4a6305c299dbc4b5a1dcd","V78 archive")
    with zipfile.ZipFile(io.BytesIO(raw)) as zz:
        ck(zz.testzip() is None,"CRC V78");full=h.read(zz,"full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95");common=h.read(zz,"common_cell_climate.csv","71ceaa59b9aa182cdcf96bf7f2f7f328a42da2942f241e017e092f76028a5cdd")
    ck(len(full)==2487 and len(common)==2477 and all(len(a)==463 for a in prior.values()),"frames")
    names,M,shape,crs,T=v.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"maps");ck(v.blob((Path("phylacine")/v.META).read_bytes())=="f2538374945f602f7c148d1a534be491895cd6e1","metadata")
    R["status"]="CALIBRATION";save();results={};support={}
    for tag,cell,scale in [("full10",full,10),("common5",common,5),("common10",common,10)]:
        d=calculate(cell,prior[tag],names,M,shape,scale,tag);support[tag]=d[["region","species","design","translations","anchor_blocks","admitted"]].sort_values(["region","species","design"]).reset_index(drop=True)
        results[tag]=summarize(d,tag);R["results"]=results;save()
    ck(support["common5"].equals(support["common10"]),"shared resolution support")
    primary=results["full10"]["cell"]
    R["coherent_support_pass"]=all(x["support_pass"] for f in results.values() for x in f.values())
    R["gaussian_residual_screens"]={label:bool(primary["gaussian"]["gaussian_residual"][label] and all(s*x["gaussian"]["gaussian_residual"]["mean"]>0 for f in results.values() for x in f.values())) for s,label in [(1,"positive"),(-1,"negative")]}
    if R["coherent_support_pass"]:
        R["coherent_residual_screens"]={label:bool(primary["coherent"]["coherent_residual"][label] and all(s*x["coherent"]["coherent_residual"]["mean"]>0 for f in results.values() for x in f.values())) for s,label in [(1,"positive"),(-1,"negative")]}
    R["status"]="COMPLETE";save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
