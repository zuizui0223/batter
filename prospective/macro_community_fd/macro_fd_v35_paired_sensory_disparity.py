"""V35: paired MPD contrast with whole-four-trait-vector permutations."""
from pathlib import Path
import hashlib,io,json,os,zipfile
import numpy as np,requests
from pyproj import Transformer
import macro_fd_v34_global_sensory_geography as q
import macro_fd_v32_regional_pool_transfer as v
OUT=Path("macro_fd_v35_result.json")
B=9999
SEED=20261129
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False,default=q.numpy_scalar)+"\n")
    print("V35_STAGE",o["status"],flush=True)
def prior_result():
    url="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15311020232/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,60)) as r:
        r.raise_for_status();data=bytearray()
        for c in r.iter_content(65536):
            data.extend(c)
            if len(data)>2*1024**2:raise ValueError("prior cap")
    assert q.digest(data)=="94098899d8cacb670adcf5256616cb291a513dea6702f58633e25ac806042143"
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        assert z.testzip() is None
        raw=z.read("macro_fd_v34_result.json")
    assert q.digest(raw)=="2db3810d9e323f62e6b5e2a384b1fb6ffe3711785ab6bef534cf9fff8c2b02f1"
    p=json.loads(raw);assert p["status"]=="COMPLETE" and not p["geometry_pass"] and not p["structure_pass"]
    return p
def make_permutations(g):
    rng=np.random.default_rng(SEED);groups=[np.flatnonzero(g==i) for i in np.unique(g)]
    moving=[a for a in groups if len(a)>1]
    ps=np.tile(np.arange(len(g)),(B,1))
    for j in range(B):
        for a in moving:ps[j,a]=rng.permutation(a)
    assert np.all(g[ps]==g[None,:])
    mask=np.zeros(len(g),bool)
    for a in moving:mask[a]=True
    return ps,mask
def check_Q(Q):
    assert np.allclose(Q,Q.T,atol=1e-12)
    assert np.max(np.abs(Q.diagonal()))<1e-12 and np.min(Q)>=-1e-12
    assert abs(Q.sum()-1)<1e-12
def ratio(m,e):
    assert np.all(e>0)
    return m/e-1
def stats(M,E,draws):
    # columns wing, acoustic; all permutations preserve their cross-domain pairing.
    d=ratio(M,E);p=ratio(draws,E)
    delta=float(d[1]-d[0]);null=p[:,1]-p[:,0]
    sd=p.std(0,ddof=1);s=float(null.std(ddof=1))
    quant=np.quantile(null,[.025,.5,.975]);mu=p.mean(0)
    rank=(1+np.sum(null>=delta-1e-12))/(B+1)
    if (sd<=1e-14).any() or s<=1e-14:
        z=None
    else:
        zn=p[:,1]/sd[1]-p[:,0]/sd[0];zo=d[1]/sd[1]-d[0]/sd[0]
        z={"observed":float(zo),"null_quantiles":np.quantile(zn,[.025,.5,.975]).tolist(),"upper_tail":float((1+np.sum(zn>=zo-1e-12))/(B+1))}
    return {"observed_mpd":M.tolist(),"expected_mpd":E.tolist(),"fractional_deviation":d.tolist(),"delta":delta,
            "null_marginal_quantiles":np.quantile(p,[.025,.5,.975],axis=0).tolist(),
            "null_marginal_sd":sd.tolist(),"null_marginal_mean":mu.tolist(),
            "marginal_lower_tail":((1+(p<=d[None,:]+1e-12).sum(0))/(B+1)).tolist(),
            "marginal_upper_tail":((1+(p>=d[None,:]-1e-12).sum(0))/(B+1)).tolist(),
            "null_delta_quantiles":quant.tolist(),"null_delta_sd":s,"null_delta_mean":float(null.mean()),
            "upper_tail":float(rank),"standardized_delta":delta/s if s>1e-14 else None,
            "paired_null_correlation":float(np.corrcoef(p.T)[0,1]) if min(sd)>1e-14 else None,
            "secondary_z_difference":z,"above_q975":bool(s>1e-14 and delta>quant[2] and delta>0)}
def diagnostics(Q,D,E,moving):
    mobile=np.logical_or.outer(moving,moving);fixed=~mobile
    F=np.array([(Q*fixed*t).sum() for t in D])
    O=np.array([(Q*mobile*t).sum() for t in D])
    X=np.array([(Q*mobile*t).sum() for t in E])
    assert np.allclose(F,[(Q*fixed*t).sum() for t in E],atol=1e-10)
    d=ratio(O,X) if (X>1e-14).all() else None
    return {"movable_pair_mass":float((Q*mobile).sum()),"fixed_expected_contribution":F.tolist(),
            "movable_observed_contribution":O.tolist(),"movable_expected_contribution":X.tolist(),
            "movable_fractional_deviation":d.tolist() if d is not None else None,
            "movable_delta":float(d[1]-d[0]) if d is not None else None}
def score_null(groups,D,records):
    n=len(groups);ps,moving=make_permutations(groups);E=np.array([q.expected(t,groups) for t in D])
    # Build all region matrices once. Matmul gives exactly the same shared
    # permutation scores for each cohort and grain, without resampling grids.
    labels=[];matrices=[]
    for key,entry in records.items():
        for r,Q in entry.items():check_Q(Q);labels.append((key,r));matrices.append(Q)
    Qs=np.array(matrices);Qflat=Qs.reshape(len(Qs),-1).T.copy()
    obs=np.einsum("kij,dij->kd",Qs,D);ex=np.einsum("kij,dij->kd",Qs,E)
    draws=np.empty((B,len(Qs),2))
    for j in range(0,B,128):
        p=ps[j:j+128]
        for k,t in enumerate(D):
            x=t[p[:,:,None],p[:,None,:]].reshape(len(p),n*n)
            draws[j:j+len(p),:,k]=x@Qflat
    out={"draws":B,"seed":SEED,"movable_taxa":int(moving.sum()),"strata":int(len(set(groups))),"cohorts":{}}
    for key,entry in records.items():
        ix=np.array([i for i,(k,r) in enumerate(labels) if k==key]);rnames=[labels[i][1] for i in ix]
        M=obs[ix].mean(0);X=ex[ix].mean(0);V=draws[:,ix,:].mean(1);Q=Qs[ix].mean(0)
        result=stats(M,X,V);result["diagnostic"]=diagnostics(Q,D,E,moving)
        result["regions"]={r:stats(obs[i],ex[i],draws[:,i,:]) for i,r in zip(ix,rnames)}
        loo={}
        for i,r in zip(ix,rnames):
            use=ix[ix!=i];dd=ratio(obs[use].mean(0),ex[use].mean(0));loo[r]=float(dd[1]-dd[0])
        result["delete_one_region_delta"]=loo
        result["pass"]=bool(moving.sum()>=20 and result["above_q975"] and min(loo.values())>0)
        out["cohorts"][key]=result
    return out
def selftest():
    W=np.array([[0.,1,3],[1,0,2],[3,2,0]]);A=np.array([[0.,2,4],[2,0,1],[4,1,0]])
    g=np.array([0,0,1]);E=np.array([q.expected(x,g) for x in (W,A)])
    p=np.array([1,0,2]);assert np.allclose(E,(np.array([W,A])+np.array([W,A])[:,p,:][:,:,p])/2)
    Q=np.ones((3,3))/6;np.fill_diagonal(Q,0);check_Q(Q)
def main():
    o={"status":"START","stage":"paired flight-acoustic MPD disparity","domains":["wing","acoustic"],"cohorts":{}}
    try:
        selftest();old=prior_result();a=q.source(o);names,R,shape,crs,T=q.read_ranges(o);w=q.wing(o)
        assert o["acoustic_source"]==old["acoustic_source"] and o["range_source"]==old["range_source"] and o["trait_source"]==old["trait_source"]
        nm=sorted(set(names)&set(w.index)&set(a.index))
        assert nm==old["roster"]["joint_names"] and len(nm)==161
        M=R[[names.index(n) for n in nm]];raw=w.loc[nm,["AR","WL_N_m2"]].to_numpy(float);raw[:,1]=np.log(raw[:,1])
        W=q.distance(q.zscore(raw));A=q.distance(q.zscore(np.log(a.loc[nm,["PF","Call  Dur"]].to_numpy(float))))
        D=np.array([W,A]);g=q.group_ids([n.split("_")[0] for n in nm]);assert len(set(g))==71
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(len(rc),"other",dtype="U24")
        for name,(l,h,b,t) in q.REGIONS.items():
            mask=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[mask]=="other");reg[mask]=name
        geo,info=q.geography(M,reg);gg=q.group_ids([f"{i}:{j}" for i,j in zip(g,geo)]);assert info==old["geography_bins"]
        Eg=np.array([q.expected(t,g) for t in D]);records={};maxerr=0.
        for tag,threshold in [("joint",.2),("joint_high",.5)]:
            keep,cov,rec=q.cohort(M,R.sum(0),reg,rc,threshold,np.ones(len(reg),bool))
            assert rec["supported"] and all(rec[k]==old["cohorts"][tag][k] for k in rec)
            o["cohorts"][tag]=rec
            P=M[:,keep].T.astype(float);P/=P.sum(1)[:,None];den=1-(P*P).sum(1)
            r=reg[keep];c=rc[keep]
            for grain in (5,10):
                key=f"{tag}_{grain}";b=q.block(c,grain);rnames=sorted(set(r));Qs={}
                for rname in rnames:
                    wt=v.weights(r,b,r==rname);Q=q.matrix(P,den,wt);np.fill_diagonal(Q,0);check_Q(Q)
                    Qs[str(rname)]=Q
                Q=np.mean(list(Qs.values()),axis=0);check_Q(Q)
                ref=old["cohorts"][tag]["summary"][str(grain)]["mean"]
                observed=np.array([(Q*t).sum() for t in D]);ex=np.array([(Q*t).sum() for t in Eg])
                target=np.array([ref["wing_MPD"],ref["acoustic_MPD"],ref["wing_residual"],ref["acoustic_residual"]])
                err=float(np.max(np.abs(np.r_[observed,observed-ex]-target)));maxerr=max(err,maxerr)
                assert err<1e-9,(key,err)
                records[key]=Qs
        o["replay_max_abs"]=maxerr;o["status"]="SUPPORT_REPLAYED";save(o)
        o["tests"]={}
        for key,groups in [("genus_geography",gg),("genus",g)]:
            r=score_null(groups,D,records);assert r["movable_taxa"]==({"genus_geography":49,"genus":112}[key])
            o["tests"][key]=r
            print("V35_NULL",key,json.dumps({k:{s:x[s] for s in ["fractional_deviation","delta","null_delta_quantiles","upper_tail","pass","delete_one_region_delta","diagnostic","marginal_lower_tail","marginal_upper_tail"]} for k,x in r["cohorts"].items()},default=q.numpy_scalar),flush=True)
            o["status"]="SCORED_"+key;save(o)
        a=o["tests"]["genus_geography"]["cohorts"]
        o["primary_pass"]=all(a[f"joint_{g}"]["pass"] for g in (5,10))
        o["high_coverage_pass"]=all(a[f"joint_high_{g}"]["pass"] for g in (5,10))
        o["robust_scope_pass"]=bool(o["primary_pass"] and o["high_coverage_pass"])
        o["status"]="COMPLETE";save(o)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__
        if isinstance(e,AssertionError):o["validation"]=str(e)[:180]
        save(o);raise
if __name__=="__main__":main()
