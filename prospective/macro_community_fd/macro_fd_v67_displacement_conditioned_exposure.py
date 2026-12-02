"""V67 exact displacement-conditioned pair-marginal reference, not a synthetic range."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,REGIONS,META,blob
import macro_fd_v5_structure as v5
import macro_fd_v65_within_pixel_heterogeneity as v65
import macro_fd_v66_range_structural_exposure as v66
from macro_fd_v16_batamp_structure import CLIM_HASH
OUT=Path("v67_displacement_conditioned_exposure.json")
REGS=v66.REGS;DESIGNS=v66.DESIGNS;BANDS=v66.BANDS
METRICS=["O_A","O_B","O_W","O_T","G_A","G_B","G_W","G_T",
         "O_coarse_ratio","G_coarse_ratio","O_total_ratio","G_total_ratio",
         "O_uplift","G_uplift","uplift_residual","fine_residual","coarse_residual","total_residual",
         "between_residual","within_residual","O_fine_ratio","G_fine_ratio"]
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V67_STAGE="+o["status"],flush=True)
def geometry(rc,m,b,w):
    h=rc[None,:,:]-rc[:,None,:]
    unique,key,count=np.unique(h.reshape(-1,2),axis=0,return_inverse=True,return_counts=True)
    n=len(rc);key=key.reshape(n,n)
    reverse=np.empty(len(unique),int);lookup={tuple(v):i for i,v in enumerate(unique)}
    for i,v in enumerate(unique):reverse[i]=lookup[tuple(-v)]
    assert np.array_equal(key.T,reverse[key]) and np.array_equal(count,count[reverse])
    pair=np.stack([.5*(m[:,None,:]-m[None,:,:])**2,.5*(b[:,None,:]+b[None,:,:]),.5*(w[:,None,:]+w[None,:,:])],axis=2)
    assert pair.shape==(n,n,3,2) and np.isfinite(pair).all()
    return key,unique,count,reverse,pair
def reference(geom,p):
    key,unique,count,reverse,pair=geom
    n=len(p);k=key.ravel();weight=np.outer(p,p).ravel();flat=pair.reshape(-1,6)
    den=np.bincount(k,weights=weight,minlength=len(unique))
    weighted=weight[:,None]*flat
    num=np.stack([np.bincount(k,weights=weighted[:,i],minlength=len(unique)) for i in range(6)],axis=1)
    assert np.all(den>0) and abs(den.sum()-1)<1e-10
    mean=num/den[:,None]
    assert np.allclose(mean,mean[reverse],rtol=1e-10,atol=1e-10)
    assert np.allclose(den,den[reverse],rtol=1e-10,atol=1e-10)
    return den,num,mean,weight,weighted
def outside(geom,ref,ix,verify=False):
    key,unique,count,reverse,pair=geom;n=len(key)
    den,num,mean,weight,weighted=ref
    rest=np.setdiff1d(np.arange(n),ix,assume_unique=True)
    # Remove every pair with either endpoint in focal footprint, exactly once.
    rid=np.r_[(ix[:,None]*n+np.arange(n)[None,:]).ravel(),(rest[:,None]*n+ix[None,:]).ravel()]
    assert len(rid)==n*n-len(rest)**2
    kk=key.ravel()[rid];nc=count-np.bincount(kk,minlength=len(unique))
    dd=den-np.bincount(kk,weights=weight[rid],minlength=len(unique))
    nn=num-np.stack([np.bincount(kk,weights=weighted[rid,i],minlength=len(unique)) for i in range(6)],axis=1)
    ok=nc>0
    assert np.all(nc>=0) and nc.sum()==len(rest)**2 and np.all(dd[ok]>0)
    mu=np.zeros_like(nn);mu[ok]=nn[ok]/dd[ok,None]
    assert mu.min()>-1e-8
    mu=np.maximum(mu,0)
    err=0.
    if verify:
        donor=(rest[:,None]*n+rest[None,:]).ravel();k=key.ravel()[donor]
        cc=np.bincount(k,minlength=len(unique));assert np.array_equal(cc,nc)
        d=np.bincount(k,weights=weight[donor],minlength=len(unique))
        t=np.stack([np.bincount(k,weights=weighted[donor,i],minlength=len(unique)) for i in range(6)],axis=1)
        v=t[ok]/d[ok,None]
        err=float(np.max(abs(v-mu[ok])/(1+abs(v))))
        assert err<1e-8
    assert np.allclose(mu,mu[reverse],rtol=1e-8,atol=1e-8)
    return mu,nc,err
def pair_stats(geom,means,ix,p,available=None):
    key,unique,count,reverse,pair=geom
    keys=key[np.ix_(ix,ix)].ravel()
    actual=pair[np.ix_(ix,ix)].reshape(-1,6)
    ww=np.outer(p,p).ravel()
    mask=np.ones(len(keys),bool) if available is None else available[keys]>0
    mass=float(ww[mask].sum())
    if mass<=0:return None,mass
    weights=ww[mask]/mass;z=keys[mask]
    O=(weights@actual[mask]).reshape(3,2);G=(weights@means[z]).reshape(3,2)
    return (np.vstack([O,O.sum(0)]),np.vstack([G,G.sum(0)])),mass
def metrics(O,G,bg):
    a,b,w,t=bg
    oc=O[0]/a;gc=G[0]/a;ot=O[3]/t;gt=G[3]/t
    ou=ot-oc;gu=gt-gc
    f0=(O[1]+O[2])/(b+w);f1=(G[1]+G[2])/(b+w)
    res=np.stack([*O,*G,oc,gc,ot,gt,ou,gu,ou-gu,f0-f1,oc-gc,ot-gt,(O[1]-G[1])/b,(O[2]-G[2])/w,f0,f1])
    assert np.isfinite(res).all()
    assert np.allclose(ot-gt,(a*(oc-gc)+(b+w)*(f0-f1))/t,rtol=1e-10,atol=1e-10)
    return res
def obsmetrics(a,bg):
    coarse=a[0]/bg[0];full=a[3]/bg[3]
    return np.stack([coarse,full,full-coarse,(a[1]+a[2])/a[3],a[2]/a[3],*a,a[1]/bg[1],a[2]/bg[2]])
def weighted(rows):
    if not rows:return None
    fam=sorted(set(r["family"] for r in rows));p=np.zeros(len(rows))
    for f in fam:
        ix=[i for i,r in enumerate(rows) if r["family"]==f]
        gg=sorted(set(rows[i]["genus"] for i in ix))
        for g in gg:
            j=[i for i in ix if rows[i]["genus"]==g]
            p[j]=1/(len(fam)*len(gg)*len(j))
    assert abs(p.sum()-1)<1e-10
    A=np.stack([r["metrics"] for r in rows])
    return {"species":len(rows),"families":len(fam),"genera":len(set(r["genus"] for r in rows)),
            "weighted_mean":np.einsum("i,ijk->jk",p,A).tolist(),"species_mean":A.mean(0).tolist(),
            "species_quantiles":np.quantile(A,[0,.25,.5,.75,1],axis=0).tolist()}
def selftest():
    rc=np.array([[0,0],[0,1],[1,0],[1,1],[2,0],[2,1]])
    rng=np.random.default_rng(20261202)
    m=rng.random((6,2));b=rng.random((6,2));w=rng.random((6,2))
    geom=geometry(rc,m,b,w);p=np.arange(1.,7.);p/=p.sum()
    ref=reference(geom,p);key,unique,count,rev,pair=geom
    direct=[]
    for h in unique:
        v=[];ww=[]
        for i in range(len(rc)):
            for j in range(len(rc)):
                if np.array_equal(rc[j]-rc[i],h):
                    v.append(pair[i,j]);ww.append(p[i]*p[j])
        direct.append(np.average(np.stack(v),weights=ww,axis=0).ravel())
    e=float(np.max(abs(np.array(direct)-ref[2])));assert e<1e-10
    out,nc,ee=outside(geom,ref,np.array([0,3]),True)
    for k in range(len(unique)):
        ids=[(i,j) for i in [1,2,4,5] for j in [1,2,4,5] if key[i,j]==k]
        assert len(ids)==nc[k]
        if ids:
            val=np.average(np.stack([pair[i,j] for i,j in ids]),weights=[p[i]*p[j] for i,j in ids],axis=0)
            assert np.allclose(val.ravel(),out[k],atol=1e-10)
    ix=np.array([0,1,3,5]);q=np.array([1.,2.,3.,4.]);q/=q.sum()
    (O,G),mass=pair_stats(geom,ref[2],ix,q);a,er=v66.moments(m[ix],b[ix],w[ix],q)
    assert abs(mass-1)<1e-10 and np.allclose(O,a,atol=1e-10)
    return max(e,ee,er,float(np.max(abs(O-a))))
def report_regions(by):
    short=[by[r] for r in REGS]
    gate=all(x is not None and x["species"]>=20 and x["families"]>=5 for x in short)
    out={"regional_support_pass":bool(gate),"screen":False}
    if any(x is None for x in short):return out
    A=np.array([r["weighted_mean"] for r in short]);x=A[:,METRICS.index("fine_residual"),:]
    loo={r:np.delete(x,i,axis=0).mean(0).tolist() for i,r in enumerate(REGS)}
    out.update(aggregate=A.mean(0).tolist(),positive_regions=(x>0).sum(0).tolist(),omit_region_fine_residual=loo,
               screen=bool(gate and np.all((x>0).sum(0)>=3) and np.all(x.mean(0)>0) and all(np.all(np.array(a)>0) for a in loo.values())))
    return out
def evaluate(R,rc,reg,eligible,V,family,genus,o):
    prior=json.loads((Path(__file__).parent/"V66_RANGE_STRUCTURAL_EXPOSURE_RESULT.json").read_text())
    results={d:{"regions":{},"outside_short":{}} for d in DESIGNS}
    errs=[];momerr=[];outsideerr=[];active=set();total_rows=0;total_short=0
    for ri,r in enumerate(REGS):
        ids=np.flatnonzero(eligible&(reg==r))
        assert len(ids)==prior["support"]["regions"][r]["eligible_cells"]
        coords=rc[ids];m=V[ids][:,[0,3]];b=V[ids,4:6];w=V[ids,6:8]
        geom=geometry(coords,m,b,w)
        admitted=[]
        for s in range(len(R)):
            ix=np.flatnonzero(R[s,ids])
            if len(ix)<5 or len(np.unique(coords[ix]//5,axis=0))<3 or len(np.unique(coords[ix]//10,axis=0))<2:continue
            band="short" if len(ix)<32 else "middle" if len(ix)<128 else "long"
            admitted.append((s,ix,band));active.add(s)
        counts={band:sum(band==z for s,ix,z in admitted) for band in BANDS}
        assert counts==prior["support"]["regions"][r]["bands"]
        total_rows+=len(admitted);total_short+=counts["short"]
        print("V67_REGION",r,len(ids),counts,flush=True)
        for d in DESIGNS:
            p=v66.weights(coords,d);bg,e=v66.moments(m,b,w,p);momerr.append(e)
            errs.append(float(np.max(abs(bg-np.array(prior["background_moments"][r][d]))/(1+abs(bg)))))
            ref=reference(geom,p)
            full_pair,mass=pair_stats(geom,ref[2],np.arange(len(ids)),p)
            assert abs(mass-1)<1e-10 and np.allclose(full_pair[0],bg,rtol=1e-10,atol=1e-10) and np.allclose(full_pair[1],bg,rtol=1e-10,atol=1e-10)
            rows={z:[] for z in BANDS};replay={z:[] for z in BANDS};outrows=[];masses=[];donors=[];verified=0
            for s,ix,band in admitted:
                q=v66.weights(coords[ix],d);a,e=v66.moments(m[ix],b[ix],w[ix],q);momerr.append(e)
                (O,G),mass=pair_stats(geom,ref[2],ix,q)
                assert abs(mass-1)<1e-10
                e=float(np.max(abs(a-O)/(1+abs(a))));assert e<1e-10;momerr.append(e)
                info={"family":family[s],"genus":genus[s]}
                replay[band].append({**info,"metrics":obsmetrics(a,bg)})
                rows[band].append({**info,"metrics":metrics(O,G,bg)})
                if band=="short":
                    mu,nc,e=outside(geom,ref,ix,verify=verified<2)
                    verified+=1;outsideerr.append(e)
                    result,mass=pair_stats(geom,mu,ix,q,nc)
                    masses.append(mass)
                    if mass>=.95-1e-12:
                        assert result is not None
                        donors.append(float(np.sum(np.outer(q,q)*nc[geom[0][np.ix_(ix,ix)]])/mass))
                        outrows.append({**info,"metrics":metrics(*result,bg)})
            for band in BANDS:
                a=weighted(replay[band]);old=prior["results"][d]["regions"][r][band]
                assert a["species"]==old["species"] and a["families"]==old["families"] and a["genera"]==old["genera"]
                val=np.array(a["weighted_mean"]);ov=np.array(old["weighted_mean"])
                errs.append(float(np.max(abs(val-ov)/(1+abs(ov)))))
                assert errs[-1]<1e-10
            results[d]["regions"][r]={z:weighted(rows[z]) for z in BANDS}
            results[d]["outside_short"][r]={"summary":weighted(outrows),"candidate_rows":len(masses),"retained_rows":len(outrows),
                  "excluded_rows":len(masses)-len(outrows),"pair_mass_quantiles":np.quantile(masses,[0,.25,.5,.75,1]).tolist(),
                  "weighted_donor_count_quantiles":np.quantile(donors,[0,.25,.5,.75,1]).tolist() if donors else None}
    assert len(active)==581 and total_rows==668 and total_short==159
    assert max(errs)<1e-10
    o["replay"]={"species":len(active),"species_region_rows":total_rows,"short_rows":total_short,"V66_max_relative_error":max(errs),"moment_max_relative_error":max(momerr),"outside_direct_reference_max_relative_error":max(outsideerr,default=0.)}
    for d,v in results.items():
        v["primary_short"]=report_regions({r:v["regions"][r]["short"] for r in REGS})
        v["outside_screen"]=report_regions({r:v["outside_short"][r]["summary"] for r in REGS})
        v["other_band_aggregates"]={z:np.mean([np.array(v["regions"][r][z]["weighted_mean"]) for r in REGS],axis=0).tolist() for z in ("middle","long")}
    o["results"]=results;o["primary_pass"]=all(v["primary_short"]["screen"] for v in results.values());o["outside_pass"]=all(v["outside_screen"]["screen"] for v in results.values())

def main():
    o={"status":"START","scope":"Exact pair-marginal geographic reference on potential woody-range exposure; no actual vertical use or coherent synthetic range","V66_commit":"b25b5c011761b7f570a327f73fb44277bd9b1735","metric_order":METRICS,"axis_order":list(v66.AXES)}
    save(o)
    try:
        o["toy_error"]=selftest()
        names,R,shape,crs,T=read_ranges(o);assert len(names)==1141 and int((R.sum(0)>0).sum())==15206
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META)
        fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        family=np.array([fam[n] for n in names]);assert len(set(family))==20
        genus=np.array([n.split("_")[0] for n in names])
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        pj=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        tx,ty=v5.edges(T,shape)
        o["status"]="CLIMATE";save(o);clim,cc=v5.climate(o,tx,ty);assert o["climate"]["sha256"]==CLIM_HASH
        old,oc,V,vc=v65.gedi(o,tx,ty)
        assert o["GEDI"]["original_joint_native_pixels"]==o["GEDI"]["joint_sd_native_pixels"]==749456
        o["status"]="V65_REPLAY";save(o);v66.replay_v65(names,R,rc,reg,lat,domain,clim,cc,old,oc,V,vc,T,o)
        eligible=(R.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(V).all(1)&np.isin(reg,REGS)
        assert int(eligible.sum())==2487
        o["status"]="REFERENCE";save(o);evaluate(R,rc,reg,eligible,V,family,genus,o)
        o["status"]="COMPLETE";save(o)
        print("V67_RESULT="+json.dumps({"status":o["status"],"primary_pass":o["primary_pass"],"outside_pass":o["outside_pass"],"toy_error":o["toy_error"],"replay":o["replay"],"metric_order":METRICS,
          "results":{d:{"primary_short":v["primary_short"],"outside_screen":v["outside_screen"],"other_band_aggregates":v["other_band_aggregates"],
          "regions":{r:{z:{k:a[k] for k in ("species","families","genera","weighted_mean","species_mean")} for z,a in v["regions"][r].items()} for r in REGS},
          "outside_short":{r:{**{k:x for k,x in a.items() if k!="summary"},"summary":{k:a["summary"][k] for k in ("species","families","genera","weighted_mean","species_mean")} if a["summary"] else None} for r,a in v["outside_short"].items()}} for d,v in o["results"].items()}},allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
