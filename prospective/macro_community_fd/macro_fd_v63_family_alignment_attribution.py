"""V63 retrospective additive family attribution; exact V62 reference replay."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,REGIONS,META,blob
import macro_fd_v61_geographic_family_availability as v61
import macro_fd_v62_range_geometry_family_alignment as v62

OUT=Path("v63_family_alignment_attribution.json")
GRAINS=(5,10)
REGS=["North_America","East_Asia","South_America","Africa"]
NREP=999
SEED=20261204
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V63_STAGE="+o["status"],flush=True)
def direct(D,U,c,W,labels,nf):
    F=np.eye(nf)[labels]
    d=D@F;u=U@F
    O=W@(d*d);N=W@(c[:,None]*u*(1-u))
    return np.stack([O,N,O-N],axis=-1)
def family_cache(mats,W,U,c,n):
    row,col,coef,const=v62.build_cache(mats,n)
    # v62 cache: off-diagonal O has +2A, off-diagonal N has -2B.
    # Allocate the diagonal and linear terms to their individual family.
    diag=np.stack([np.stack([a.diagonal(),np.asarray(U.T@(w*c)).ravel()-b.diagonal()]) for (a,b,k),w in zip(mats,W)])
    return row,col,coef,diag
def fast(cache,labels,nf):
    row,col,coef,diag=cache
    q=labels[row]==labels[col]
    fam=labels[row[q]]
    out=np.zeros((len(diag),2,nf))
    for k in range(len(diag)):
        for j in range(2):
            out[k,j]=np.bincount(labels,weights=diag[k,j],minlength=nf)+np.bincount(fam,weights=coef[2*k+j,q],minlength=nf)
    out=np.moveaxis(out,1,2)
    return np.concatenate([out,(out[:,:,0]-out[:,:,1])[:,:,None]],axis=2)
def describe(obs,sim,inc,active,fn,global_counts):
    mu=sim.mean(0);diff=obs[:,2]-mu[:,2]
    positive=np.maximum(diff,0);p=positive.sum()
    top=np.argsort(-positive,kind="stable")[:3]
    quant=np.quantile(sim,[.025,.5,.975],axis=0)
    total=diff.sum()
    assert abs(total-(obs[:,2].sum()-sim[:,:,2].sum(1).mean()))<1e-10
    return {"observed_O_N_E":obs.sum(0).tolist(),"null_mean_O_N_E":mu.sum(0).tolist(),"total_excess":float(total),
        "positive_sum":float(p),"negative_sum":float(np.minimum(diff,0).sum()),
        "largest_positive_family":str(fn[top[0]]) if p>0 else None,
        "largest_positive_share":float(positive[top[0]]/p) if p>0 else None,
        "top_three_positive_share":float(positive[top].sum()/p) if p>0 else None,
        "effective_positive_families":float(p*p/(positive@positive)) if p>0 else None,
        "families":[{"family":str(fn[i]),"global_species":int(global_counts[i]),"active_species":int(active[i]),
                     "weighted_union_incidence":float(inc[i]),"observed_O_N_E":obs[i].tolist(),
                     "null_mean_O_N_E":mu[i].tolist(),"null_quantiles_O_N_E":quant[:,i].tolist(),
                     "contribution":float(diff[i]),"fixed_subtraction_residual":float(total-diff[i])}
                    for i in range(len(fn))]}
def main():
    o={"status":"START","scope":"Retrospective additive attribution, not a new ecological fit or independent test","reference_commit":"e3f5dde240208ac61042662adeea256f92d2a403"}
    save(o)
    try:
        names,R,shape,crs,T=read_ranges(o)
        assert len(names)==1141 and int((R.sum(0)>0).sum())==15206
        raw=(Path("phylacine")/META).read_bytes()
        assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META)
        fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        fn,fi=np.unique(np.array([fam[n] for n in names]),return_inverse=True)
        nf=len(fn);assert nf==20
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        eligible=(R.sum(0)>=5)&(reg!="other")
        edges=v61.make_pairs(R,rc,shape,eligible,reg)
        assert int(eligible.sum())==9798 and len(edges)==2354
        o["status"]="SUPPORT_REPLAY";save(o)
        avail={}
        for g in GRAINS:avail[g],_,_=v61.availability(R,rc,reg,eligible,edges,fi,g,T)
        assert all(all(np.isfinite(avail[g][[i,j]]).all() for g in GRAINS) for i,j,x,y in edges)
        edges=[e for e in edges if reg[e[0]] in REGS];assert len(edges)==2224
        ep=np.array([(i,j) for i,j,x,y in edges],int)
        D,U,c=v62.pair_matrices(edges,len(R))
        F=np.eye(nf)[fi]
        o["status"]="REFERENCE_REPLAY";save(o)
        ref61=json.loads((Path(__file__).parent/"V61_GEOGRAPHIC_FAMILY_AVAILABILITY_RESULT.json").read_text())["cohorts"]["full_family"]
        ref62=json.loads((Path(__file__).parent/"V62_RANGE_GEOMETRY_FAMILY_ALIGNMENT_RESULT.json").read_text())["nulls"]["primary_geometry"]
        ws=[];mats=[];keys=[];errors=[]
        original=v62.direct(D,U,c,fi)
        for g in GRAINS:
            geo=[]
            for i,j,x,y in edges:
                u=np.r_[x,y];f=fi[u]
                lw=np.log(avail[g][i,f])-np.log(avail[g][j,f])
                geo.append(v61.weighted_expectation(F[u],len(x),lw).sum())
            geo=np.array(geo)
            for r in REGS:
                q=reg[ep[:,0]]==r;b=v61.ids(rc[ep[q,0]],g)
                w=np.zeros(len(edges));w[q]=v61.weights(b)
                old=ref61["grains"][str(g)]["regions"][r]
                assert int(q.sum())==old["pairs"] and len(set(b))==old["blocks"]
                a=w@original
                errors.append(float(max(abs(a[0]-old["observed"][0]),abs(a[1]-old["uniform_reference"][0]),abs(w@geo-old["geographic_reference"][0]))))
                ws.append(w);keys.append((g,r));mats.append(v62.make_weight_matrices(D,U,c,w))
        W=np.stack(ws);cache=family_cache(mats,W,U,c,len(R))
        obs=fast(cache,fi,nf);rawobs=direct(D,U,c,W,fi,nf)
        checks=[float(np.max(abs(obs-rawobs))),float(np.max(abs(obs.sum(1)-W@original)))]
        rng=np.random.default_rng(20261202)
        for _ in range(3):
            p=rng.permutation(fi)
            checks.append(float(np.max(abs(fast(cache,p,nf)-direct(D,U,c,W,p,nf)))))
        assert max(errors+checks)<1e-10
        bins0,diag=v62.groups_for(R,reg,lat,shape);labels=bins0["primary_geometry"]
        bins=[np.flatnonzero(labels==j) for j in np.unique(labels)]
        mixed=[ix for ix in bins if len(np.unique(fi[ix]))>1]
        assert len(bins)==277 and len(mixed)==146
        o["status"]="PERMUTATIONS";save(o)
        rng=np.random.default_rng(SEED);sims=[];changed=[]
        for j in range(NREP):
            p=v62.shuffle(fi,mixed,rng)
            assert np.array_equal(np.bincount(p,minlength=nf),np.bincount(fi,minlength=nf))
            changed.append(int((p!=fi).sum()));sims.append(fast(cache,p,nf))
        sim=np.stack(sims);assert np.isfinite(sim).all()
        oldchanges=np.array(ref62["changed_label_quantiles"])
        assert np.allclose(np.quantile(changed,[0,.25,.5,.75,1]),oldchanges,rtol=0,atol=1e-12)
        global_counts=np.bincount(fi,minlength=nf)
        inc=W@(U@F)
        o["grains"]={}
        for k,g in enumerate(GRAINS):
            sl=slice(k*4,(k+1)*4);rs=sim[:,sl];ob=obs[sl]
            report={}
            for i,r in enumerate(REGS):
                rr=ref62["grains"][str(g)]["regions"][r]
                total=rs[:,i].sum(1);ot=ob[i].sum(0)
                errs=[np.max(abs(ot-rr["observed"])),np.max(abs(total.mean(0)-rr["null_mean"])),
                    np.max(abs(np.quantile(total,[.025,.5,.975],axis=0)-rr["null_quantiles"])),
                    np.max(abs((1+np.sum(total>=ot-1e-12,axis=0))/(NREP+1)-rr["upper_tail_reference"]))]
                errors.extend(map(float,errs))
                mask=reg[ep[:,0]]==r;active=np.unique(U[mask].indices)
                counts=np.bincount(fi[active],minlength=nf)
                report[r]=describe(ob[i],rs[:,i],inc[k*4+i],counts,fn,global_counts)
            rr=ref62["grains"][str(g)]["aggregate"];ot=ob.mean(0).sum(0);total=rs.mean(1).sum(1)
            errors.extend(map(float,[np.max(abs(ot-rr["observed"])),np.max(abs(total.mean(0)-rr["null_mean"])),
                np.max(abs(np.quantile(total,[.025,.5,.975],axis=0)-rr["null_quantiles"])),
                np.max(abs((1+np.sum(total>=ot-1e-12,axis=0))/(NREP+1)-rr["upper_tail_reference"]))]))
            counts=np.bincount(fi[np.unique(U.indices)],minlength=nf)
            aggregate=describe(ob.mean(0),rs.mean(1),inc[sl].mean(0),counts,fn,global_counts)
            o["grains"][str(g)]={"aggregate":aggregate,"regions":report}
        assert max(errors)<1e-10,(max(errors),errors)
        o["replay"]={"pairs":len(edges),"families":nf,"max_v61_v62_error":max(errors),
                     "max_direct_decomposition_error":max(checks),"bins":len(bins),"mixed_bins":len(mixed),"draws":NREP}
        o["status"]="COMPLETE";save(o)
        print("V63_RESULT="+json.dumps({k:v for k,v in o.items() if k not in ("range_source",)},allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
