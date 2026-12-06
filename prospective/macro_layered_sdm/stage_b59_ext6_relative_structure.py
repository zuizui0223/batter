"""B59 EXT6: fixed new profile metrics, mapped insectivore contrast; no prior effect refit."""
import io, json, hashlib, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
import stage_b58b_score as b
ROOT,OUT=map(Path,sys.argv[1:3])
OUT.mkdir(exist_ok=True,parents=True)
def sha(v):return hashlib.sha256(v).hexdigest()
def get(file,pin,member):
    return b.unarchive(ROOT/file,pin,[member])[member]
def arr(raw):
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:return {k:a[k].copy() for k in a.files}
def check(x,msg):
    if not x:raise ValueError(msg)
S=get("scores.zip","61ce44401aa62d79d5ebce4a90392c76f01ada0a07b5fb9396f730f15dd5ae65","h1_parent_results.csv")
D=pd.read_csv(io.BytesIO(S)).sort_values("parent_id").reset_index(drop=True)
check(len(D)==3774 and D.parent_id.is_unique,"original cells")
R=arr(get("b54.zip","1d94232bbe084036bfb8f86174454e360c5349a41253521c9621372f508e4d8f","all_bat_range_cache.npz"))
E=arr(get("gedi.zip","c3d722fb48fd011d48be777026461a787ef386919b979a98ca36a771cde637b3","gedi_absolute_profiles.npz"))
V=arr(get("environment.zip","843aa6ed59384ed801c2cbf20801dfcf9e4d370432bbe6a9d419e2c47cec48e7","native_environment_cache.npz"))
check(all(np.array_equal(E[k],V[k]) for k in ("row","col","region","regions")),"native identity")
names=R["names"];fam=R["family"];gen=R["genus"];M0=np.unpackbits(R["packed"],axis=1,count=51120)
M=sparse.csr_matrix(M0[:,D.parent_id.to_numpy(int)].T.astype(float))
check(np.array_equal(np.asarray(M.sum(1)).ravel(),D.richness),"mapped richness replay")
T=json.loads(get("b55.zip","320e286181ba35a8845d508b4c301b8b034472941760ee25a6cce05347ee554a","strategy_source_mapping.json"))
loc={n:i for i,n in enumerate(names)}
diet=np.full((len(names),3),np.nan)
for v in T:
    j=loc[v["species"]];check(v["family"]==fam[j] and v["genus"]==gen[j] and np.isnan(diet[j]).all(),"exact diet identity")
    diet[j]=v["diet"]
known=np.isfinite(diet).all(1);check(known.sum()==1035,"diet source census")
pure=known&(np.abs(diet[:,2]-1)<1e-10)
# exact B54 source-only parser prefix
f=Path(__file__).with_name("stage_b54_afrobat_full_macro.py");raw=f.read_bytes()
check(hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()=="b105de586a20d079b7c0c518f53518ecab067fd6","AfroBaT parser pin")
prefix=raw.decode().split("# Original AfroBaT archive and complete cross-table audit.",1)[1].split("# Source range and observed vegetation-profile alignment.",1)[0]
def norm(v):return "_".join(str(v).strip().casefold().replace("_"," ").split())
env={"root":ROOT,"Path":Path,"hashlib":hashlib,"io":io,"zipfile":zipfile,"pd":pd,"np":np,"sha":sha,"norm":norm,"names":names}
exec(compile(prefix,str(f),"exec"),env)
ai=env["ai"];ix=np.maximum(ai,0);hab,hk=env["labels"]["habitat"];method,mk=env["labels"]["method"]
# g = Gleaning, a = Hawking * Open, exact original column order audited in source parser.
a=method[ix,2]*hab[ix,2];g=method[ix,1]
# reconstruct B58 parent assignment
tr=R["transform"];te=E["transform"];x=te[2]+(E["col"]+.5)*te[0];y=te[5]+(E["row"]+.5)*te[4]
rr=np.floor((y-tr[5])/tr[4]).astype(int);cc=np.floor((x-tr[2])/tr[0]).astype(int)
parent=rr*360+cc
source_region=np.asarray(E["regions"])[E["region"].astype(int)]
rank=np.array([b.REGIONS.index(str(z)) for z in source_region])
rc=np.zeros((51120,len(b.REGIONS)),dtype=np.int32);np.add.at(rc,(parent,rank),1)
keep=rank==rc.argmax(1)[parent];parent=parent[keep]
P=np.asarray(E["mean_PAVD"],float)[keep];height=np.expm1(V["values"][keep,0])
def agg(v,k):
    ct=np.bincount(parent[k],minlength=51120);ss=np.bincount(parent[k],weights=v[k],minlength=51120)
    return np.divide(ss,ct,out=np.full(51120,np.nan),where=ct>0)
def entropy(p):
    z=np.zeros_like(p);np.log(p,out=z,where=p>0);return -(p*z).sum(1)
n0=np.bincount(parent,minlength=51120);pp=P/P.sum(1)[:,None]
check(np.array_equal(n0[D.parent_id],D.native_count),"native count replay")
check(np.allclose(agg(entropy(pp),np.ones(len(P),bool))[D.parent_id],D.within_entropy,atol=1e-8,rtol=1e-8),"absolute FHD replay")
def profiles(nb,threshold,minheight):
    k=(height>=minheight)&(height<=80)
    H=height[k];A=P[k];edges=np.arange(17)*5
    z=H[:,None]*np.linspace(0,1,nb+1)[None,:]
    mass=np.stack([(A*np.maximum(0,np.minimum(z[:,j+1,None],edges[1:])-np.maximum(z[:,j,None],edges[:-1]))).sum(1) for j in range(nb)],axis=1)
    total=mass.sum(1);ok=total>1e-12
    kk=np.flatnonzero(k);k[kk[~ok]]=False;mass=mass[ok];total=total[ok];A=A[ok]
    q=mass/total[:,None]
    low=q<threshold/nb
    longest=np.zeros(len(q),int);run=np.zeros(len(q),int)
    for j in range(nb):
        run=(run+1)*low[:,j];longest=np.maximum(longest,run)
    check(np.allclose(q.sum(1),1),"relative mass closure")
    def parent_mean(vals):
        v=np.zeros(len(P));v[k]=vals;return agg(v,k)[D.parent_id]
    ct=np.bincount(parent[k],minlength=51120)[D.parent_id]
    out=D.copy()
    out["relative_entropy"]=parent_mean(entropy(q)/np.log(nb))
    out["low_band"]=parent_mean(longest/nb)
    out["above_H"]=parent_mean(1-total/(A.sum(1)*5))
    out["eligible_native"]=ct
    return out[(ct>=10)&(ct>=.8*out.native_count)].copy()
BASE=b.DES.copy()
def weights(d,grain=5):return b.weight(d,grain)
def fit(d,y,cols,grain=5,scale=None):
    w=weights(d,grain);x=d[cols].to_numpy(float);yy=np.asarray(y,float)
    xm,xs=b.moments(x,w);ym,ys=b.moments(yy,w)
    if scale is None:scale=ys
    if scale<=1e-12:return None
    Z=np.c_[np.ones(len(x)),(x-xm)/xs]
    beta=np.linalg.lstsq(Z*np.sqrt(w)[:,None],(yy-ym)/scale*np.sqrt(w),rcond=None)[0]
    return beta, Z, w, float(scale)
def slope_boot(d,y,cols,grain=5,seed=20261206):
    v=fit(d,y,cols,grain)
    if v is None:return None
    beta,Z,w,scale=v
    ys=np.asarray(y,float);X=d[cols].to_numpy(float)
    ids,inv=np.unique(b.blocks(d,10),return_inverse=True)
    rng=np.random.default_rng(seed)
    draws=[];idx=cols.index("low_band")
    # sufficient statistics; direct weighted SVD fallback for unstable draws
    xm,xs=b.moments(X,w);ym,ss=b.moments(ys,w)
    Q=np.c_[np.ones(len(X)),(X-xm)/xs,(ys-ym)/ss]
    gram=np.stack([Q[inv==j].T@(w[inv==j,None]*Q[inv==j]) for j in range(len(ids))])
    counts=rng.multinomial(len(ids),np.full(len(ids),1/len(ids)),size=1999)
    for z in np.einsum("bi,ijk->bjk",counts,gram):
        z=z/z[0,0];mu=z[0,1:];C=z[1:,1:]-np.outer(mu,mu);sd=np.sqrt(np.maximum(np.diag(C),0))
        if min(sd)<=1e-12:draws.append(np.nan);continue
        try:
            if np.linalg.cond(C[:-1,:-1])>1e12:draws.append(np.nan);continue
            draws.append(np.linalg.solve(C[:-1,:-1],C[:-1,-1])[idx]*sd[idx]/sd[-1])
        except np.linalg.LinAlgError:draws.append(np.nan)
    return b.interval(np.asarray(draws))
def cv(d,y,base,full):
    y=np.asarray(y,float);bid=b.blocks(d,10);r5=d.row.to_numpy()//5;c5=d.col.to_numpy()//5
    folds=[];covered=0
    for key in np.unique(bid):
        br,bc=int(key)//1000,int(key)%1000;te=bid==key
        lo,hi=2*br,2*br+1;cl,ch=2*bc,2*bc+1
        buffer=(((r5==lo-1)|(r5==hi+1))&(c5>=cl)&(c5<=ch))|(((c5==cl-1)|(c5==ch+1))&(r5>=lo)&(r5<=hi))
        tr=~(te|buffer)
        if tr.sum()<100 or len(np.unique(bid[tr]))<5:continue
        wt=weights(d.iloc[np.flatnonzero(tr)]);we=weights(d.iloc[np.flatnonzero(te)]);loss=[]
        for cols in (base,full):
            X=d[cols].to_numpy(float);v=b.ridge_predict(X[tr],y[tr],X[te],wt)
            if v is None:break
            p,mu,sd=v;loss.append(float(we@(((y[te]-mu)/sd-p)**2)))
        if len(loss)==2:
            covered+=int(te.sum());folds.append({"block":int(key),"n":int(te.sum()),"base":loss[0],"full":loss[1],"gain":loss[0]-loss[1]})
    return {"retention":covered/len(d),"folds":folds,"mean_gain":float(np.mean([x["gain"] for x in folds])) if folds else None,"positive_blocks":sum(x["gain"]>0 for x in folds)}
def reference(z,groups,active):
    v=np.zeros(len(z))
    for label in set(groups[active]):
        k=(groups==label)&active;v[k]=z[k].mean()
    return v
def arm(d,which,cov=.25,grain=5):
    elig=pure&env["validname"][which]&hk[ix]&mk[ix]
    all_ids=D.index[D.parent_id.isin(d.parent_id)&(D.region=="Africa")].to_numpy()
    sub=d.set_index("parent_id").loc[D.parent_id.iloc[all_ids]].reset_index()
    nall=np.asarray(M[all_ids][:,pure].sum(1)).ravel();K=M[all_ids][:,elig];n=np.asarray(K.sum(1)).ravel()
    cover=n/np.maximum(nall,1);k=(n>=5)&(cover>=cov)
    sub=sub.iloc[np.flatnonzero(k)].copy().reset_index(drop=True);K=K[k];n=n[k];cover=cover[k];nall=nall[k]
    active=np.asarray(K.sum(0)).ravel()>0;fa=fam[elig];ge=gen[elig];av=a[elig];gv=g[elig];z=av-gv
    W=K.multiply(1/n[:,None]).tocsr()
    sub["log_insect_richness"]=np.log(nall);sub["log_matched"]=np.log(n);sub["insect_coverage"]=cover
    ans={"cells":len(sub),"native_profiles":int(sub.eligible_native.sum()),"eligible_taxa":int(elig.sum()),"active_taxa":int(active.sum()),"families":len(set(fa[active])),"genera":len(set(ge[active])),"coverage_mean":float(cover.mean()) if len(cover) else None,"active_gleaning":int(((gv>0)&active).sum()),"active_open_hawking":int(((av>0)&active).sum()),"blocks5":len(set(b.blocks(sub,5))),"blocks10":len(set(b.blocks(sub,10))),"family_counts":{str(x):int(((fa==x)&active).sum()) for x in set(fa[active])},"genus_counts":{str(x):int(((ge==x)&active).sum()) for x in set(ge[active])}}
    if not b.spatial_admission(sub):return {**ans,"status":"SUPPORT_STOP"}
    yy=np.asarray(W@z).ravel();wa=weights(sub,grain)
    base=BASE+["log_insect_richness","log_matched","insect_coverage"]
    clean=b.clean(sub,base+["relative_entropy","low_band"],wa,required=("within_entropy","relative_entropy","low_band"))
    ans["design"]=clean
    if clean["status"]!="PASS":return {**ans,"status":"RANK_STOP"}
    cols=clean["columns"];main=fit(sub,yy,cols,grain)
    if main is None:return {**ans,"status":"CONSTANT_OUTCOME"}
    beta,Z,w,sd=main
    def results(y,scale=None):
        v=fit(sub,y,cols,grain,scale)
        return dict(zip(cols,v[0][1:].tolist())) if v else None
    # fixed total response SD for component and taxonomic contributions
    y0=np.asarray(W@av).ravel();y1=np.asarray(W@gv).ravel()
    ans.update(status="SCORED",effect=results(yy),open_hawking_component=results(y0,sd),gleaning_component=results(y1,sd),bootstrap=slope_boot(sub,yy,cols,grain),cv=cv(sub,yy,[x for x in cols if x not in ("relative_entropy","low_band")],cols),outcome_mean=float(w@yy),taxonomic={})
    L=np.linalg.pinv(Z*np.sqrt(w)[:,None])[cols.index("low_band")+1]*np.sqrt(w)
    sp=np.asarray(W.T@L).ravel()/sd
    for label,groups in [("family",fa),("genus",ge)]:
        ref=reference(z,groups,active);res=z-ref
        r0=results(W@ref,sd);r1=results(W@res,sd)
        pools=[np.flatnonzero((groups==q)&active) for q in sorted(set(groups[active]))];pools=[p for p in pools if len(set(z[p]))>1]
        obs=float(sp@res);check(abs(obs-r1["low_band"])<1e-8,"null slope replay")
        info={"reference":r0,"residual":r1,"movable":sum(map(len,pools)),"informative_groups":len(pools),"p":None}
        if (label=="family" and len(pools)>=1 and sum(map(len,pools))>=20) or (label=="genus" and len(pools)>=5 and sum(map(len,pools))>=20):
            rng=np.random.default_rng(20261206);draw=[]
            for _ in range(1999):
                zz=z.copy()
                for p in pools:zz[p]=z[rng.permutation(p)]
                draw.append(float(sp@(zz-ref)))
            info["null_ci95"]=np.quantile(draw,[.025,.975]).tolist()
            info["p"]=float((1+np.sum(np.abs(draw)>=abs(obs)-1e-12))/2000) if np.std(draw)>1e-12 else None
        ans["taxonomic"][label]=info
    sub["contrast"]=yy;sub["open_hawking"]=y0;sub["gleaning"]=y1
    return ans
def secondary(d):
    out={}
    for r in b.REGIONS:
        dd=d[(d.region==r)&(d.known_richness>=5)&(d.known_coverage>=.8)].copy()
        if not b.spatial_admission(dd):out[r]={"status":"SUPPORT_STOP","cells":len(dd)};continue
        k=D.index[D.parent_id.isin(dd.parent_id)].to_numpy();dd=dd.set_index("parent_id").loc[D.parent_id.iloc[k]].reset_index()
        n=np.asarray(M[k][:,known].sum(1)).ravel();yy=M[k][:,known]@diet[known,0]/n
        cols=b.clean(dd,b.BREADTH+["relative_entropy","low_band"],weights(dd),required=("relative_entropy","low_band"))
        if cols["status"]!="PASS":out[r]={"status":"RANK_STOP","cells":len(dd)};continue
        v=fit(dd,yy,cols["columns"])
        out[r]={"status":"SCORED","cells":len(dd),"low_band":float(v[0][cols["columns"].index("low_band")+1]),"relative_entropy":float(v[0][cols["columns"].index("relative_entropy")+1])} if v else {"status":"CONSTANT","cells":len(dd)}
    return out
settings=[("primary",5,.5,10,"primary",.25,5),("strict12",5,.5,10,"strict",.25,5),("coverage50",5,.5,10,"primary",.5,5),("block10",5,.5,10,"primary",.25,10),("density25",5,.25,10,"primary",.25,5),("density75",5,.75,10,"primary",.25,5),("four_bins",4,.5,10,"primary",.25,5),("height20",5,.5,20,"primary",.25,5)]
out={"stage":"B59 EXT6","independent":False,"arms":{}}
for tag,nb,t,h,which,cov,grain in settings:
    d=profiles(nb,t,h)
    out["arms"][tag]=arm(d,which,cov,grain)
    if tag=="primary":
        out["profile_support"]={"cells":len(d),"by_region":d.groupby("region").size().to_dict(),"mean_above_H":float(d.above_H.mean()),"relative_entropy":d.relative_entropy.describe().to_dict(),"low_band":d.low_band.describe().to_dict()}
        out["plant_secondary"]=secondary(d)
        d[["parent_id","region","eligible_native","relative_entropy","low_band","above_H"]].to_csv(OUT/"relative_profiles.csv",index=False)
    print("EXT6_ARM",tag,json.dumps({k:v for k,v in out["arms"][tag].items() if k not in ("cv","design","family_counts","genus_counts","taxonomic","effect","open_hawking_component","gleaning_component")},default=str),flush=True)
    (OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
p=out["arms"]["primary"];sig=p.get("bootstrap",{});ci=sig.get("ci95") if sig else None
out["decision"]={"primary":bool(p.get("status")=="SCORED" and ci and ci[0]>0 and p["taxonomic"]["family"]["p"] is not None and p["taxonomic"]["family"]["p"]<=.05 and p["cv"]["retention"]>=.8 and (p["cv"]["mean_gain"] or 0)>0 and all(v["effect"]["low_band"]>0 for v in out["arms"].values() if v["status"]=="SCORED")),"limits":"same mapped support, no direct flight space or independent validation"}
(OUT/"result.json").write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)))
print("EXT6_RESULT",json.dumps(out,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x)),flush=True)
