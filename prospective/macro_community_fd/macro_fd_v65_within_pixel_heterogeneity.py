"""V65: actual GEDI within-12km shot heterogeneity versus between-pixel heterogeneity."""
import collections as C,hashlib,json,math,os
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio,requests
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS,META,blob
import macro_fd_v5_structure as v5
from macro_fd_v16_batamp_structure import ENV_HASH,CLIM_HASH
OUT=Path("v65_within_pixel_heterogeneity.json")
REGS=["North_America","East_Asia","South_America","Africa"]
SEED=20261202
GRAINS=(5,10)

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V65_STAGE="+o["status"],flush=True)

def gedi(o,tx,ty):
    if not os.getenv("EARTHDATA_TOKEN"):raise RuntimeError("Earthdata credential unavailable")
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False)
    assert auth.authenticated
    session=earthaccess.get_requests_https_session()
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":"C3043630107-ORNL_CLOUD","page_size":2000},timeout=45)
    r.raise_for_status();entries=r.json()["feed"]["entry"]
    o["GEDI"]={"doi":"10.3334/ORNLDAAC/2339","metrics":{}}
    means=[];valid=[];sds=[];counts=[];ref=None
    for m in v5.GEDI:
        name=f"gediv002_{m}_vf_20190417_20230316_12000m.tif"
        hit=[x for x in entries if x.get("title","").endswith(name)];assert len(hit)==1
        e=hit[0];urls=sorted({v["href"] for v in e.get("links",[]) if v.get("href","").startswith("https://") and v["href"].endswith(".tif") and not v.get("inherited") and "/data#" in v.get("rel","")})
        assert len(urls)==1
        o["status"]="GEDI_"+m;save(o)
        p=Path(name);d=v5.download(session,urls[0],p,200*1024**2)
        assert d["sha256"]==ENV_HASH[m]
        d.update(granule_id=e.get("id"),title=e.get("title"));o["GEDI"]["metrics"][m]=d
        with rasterio.open(p) as s:
            assert s.crs.to_epsg()==6933 and s.shape==(965,2881) and s.transform.a==12000 and s.transform.e==-12000 and s.count==8
            grid=(s.shape,s.transform,s.crs)
            if ref is None:ref=grid
            assert grid==ref
            want_sd=m in ("rh-98-a0","pavd-bot-frac")
            lookup={}
            for j,desc in enumerate(s.descriptions,1):
                tags=s.tags(j)
                labs={str(x).lower().strip().replace(" ","_") for x in [desc or "",tags.get("name",""),tags.get("long_name",""),tags.get("DESCRIPTION","")]}
                for k,labels in (("mean",{"mean","arithmetic_mean"}),("count",{"countf","shot_count","count","number_of_shots"}),("sd",{"sd","standard_deviation"})):
                    if labs&labels and (k!="sd" or want_sd):
                        assert k not in lookup
                        lookup[k]=j
            assert set(lookup)==({"mean","count","sd"} if want_sd else {"mean","count"}) and len(set(lookup.values()))==len(lookup)
            assert all(s.scales[j-1]==1 and s.offsets[j-1]==0 for j in lookup.values())
            d["descriptions"]=list(s.descriptions);d["band_lookup"]=lookup
            a,c=s.read([lookup["mean"],lookup["count"]],masked=True).astype(float).filled(np.nan)
            ok=np.isfinite(a)&np.isfinite(c)&(a>=0)&(c>=10)&(abs(c-np.rint(c))<1e-5)
            if m in ("cover-a0","pavd-bot-frac"):ok&=a<=1
            means.append(a);valid.append(ok);d["native_valid"]=int(ok.sum())
            if want_sd:
                sd=s.read(lookup["sd"],masked=True).astype(float).filled(np.nan)
                sds.append(sd);counts.append(c)
                d["native_sd_valid_on_mean_mask"]=int((ok&np.isfinite(sd)&(sd>=0)).sum())
        p.unlink()
    g=np.logical_and.reduce(valid);assert int(g.sum())==749456
    sx,sy=v5.edges(ref[1],ref[0])
    original,orig_area=v5.aggregate(means,g,sx,sy,tx,ty)
    joint=g&np.isfinite(sds[0])&(sds[0]>=0)&np.isfinite(sds[1])&(sds[1]>=0)
    assert int(joint.sum())>0
    arr=means+[means[0]**2,means[3]**2]+[x*x for x in sds]+[np.log1p(np.maximum(c,0)) for c in counts]
    v,area=v5.aggregate(arr,joint,sx,sy,tx,ty)
    between=v[:,:,4:6]-v[:,:,[0,3]]**2
    assert np.nanmin(between)>-1e-8
    between=np.maximum(between,0)
    within=v[:,:,6:8]
    assert np.nanmin(within)>=0
    result=np.concatenate([v[:,:,:4],between,within,v[:,:,8:10]],axis=2)
    if np.array_equal(g,joint):
        assert np.allclose(original,result[:,:,:4],equal_nan=True,atol=1e-12)
        assert np.allclose(orig_area,area)
    o["GEDI"].update(original_joint_native_pixels=int(g.sum()),joint_sd_native_pixels=int(joint.sum()),native_shape=list(ref[0]),original_cells_ge50=int((orig_area>=.5).sum()),joint_sd_cells_ge50=int((area>=.5).sum()),sd_definition="Within-12km between-shot standard deviation; area-weighted SD squared, not exact pooled shot variance")
    return original.reshape(-1,4),orig_area.ravel(),result.reshape(-1,10),area.ravel()

def dispersion(R,Z,family):
    # Equal unordered within-family species pairs, exact roster family expectations.
    # Z columns AR/sqrt2, logWL/sqrt2, logmass.
    ncell=R.shape[1];counts=np.zeros(ncell);nfam=np.zeros(ncell);actual=np.zeros((ncell,2));expected=actual.copy()
    for f in np.unique(family):
        ix=np.flatnonzero(family==f);p=R[ix].T.astype(float);z=Z[ix]
        n=p.sum(1);nfam+=n>0
        k=n*(n-1)/2;counts+=k
        if len(ix)<2:continue
        # Sum over unordered pairs = n sum(z^2) - (sum z)^2
        ss=np.maximum(n[:,None]*(p@(z*z))-(p@z)**2,0)
        actual+=np.c_[ss[:,:2].sum(1),ss[:,2]]
        var=z.var(0)*2*len(ix)/(len(ix)-1)
        expected+=k[:,None]*np.array([var[:2].sum(),var[2]])
    A=np.divide(actual,counts[:,None],out=np.full_like(actual,np.nan),where=counts[:,None]>0)
    E=np.divide(expected,counts[:,None],out=np.full_like(expected,np.nan),where=counts[:,None]>0)
    # Direct enumeration independent of moment identity on first 20 supported cells.
    from itertools import combinations
    err=[]
    for i in np.flatnonzero(counts>=3)[:20]:
        x=np.flatnonzero(R[:,i]);pairs=[(a,b) for a,b in combinations(x,2) if family[a]==family[b]]
        assert len(pairs)==counts[i]
        u=np.array([(Z[a]-Z[b])**2 for a,b in pairs])
        obs=np.array([u[:,:2].sum(1).mean(),u[:,2].mean()])
        exp=[]
        for f in set(family[x]):
            ix=np.flatnonzero(family==f);n=int((family[x]==f).sum())
            if n<2:continue
            z=np.array([(Z[a]-Z[b])**2 for a,b in combinations(ix,2)])
            ex=np.array([z[:,:2].sum(1).mean(),z[:,2].mean()])
            exp.append(ex*n*(n-1)/2)
        err.extend([float(np.max(abs(obs-A[i]))),float(np.max(abs(np.sum(exp,axis=0)/counts[i]-E[i])))])
    assert err and max(err)<1e-10
    return A,E,counts,nfam,max(err)

def wgt(reg,b,q):
    return v5.weights(reg,b,q)

def predict(X,Y,reg,b,tr,te,lengths):
    w=wgt(reg,b,tr)[tr];x=X[tr];y=Y[tr]
    mu=w@x;sd=np.sqrt(w@((x-mu)**2));active=sd>1e-12;sd[~active]=1
    a=(x-mu)/sd;at=(X[te]-mu)/sd;a[:,~active]=0;at[:,~active]=0
    ym=w@y;pred=[np.broadcast_to(ym,Y[te].shape)]
    for k in lengths:
        z=a[:,:k];zt=at[:,:k]
        beta=np.linalg.solve(z.T@(w[:,None]*z)+.1*np.eye(k),z.T@(w[:,None]*(y-ym)))
        grad=z.T@(w[:,None]*(z@beta-(y-ym)))+.1*beta
        assert np.max(abs(grad))<1e-8
        pred.append(ym+zt@beta)
    return np.stack([(p-Y[te])**2 for p in pred],axis=1)

def score(X,Y,E_mass,reg,rc,grain,transfer):
    keys=[tuple(x//grain) for x in rc]
    un=sorted(set(keys),key=lambda x:hashlib.sha256(str(x).encode()).hexdigest())
    lu={k:i for i,k in enumerate(un)};b=np.array([lu[k] for k in keys])
    split=reg if transfer else b%5
    folds=sorted(set(split));scores=np.full((len(X),4,3),np.nan);foldreports=[]
    names=["N","H","B","W"]
    # Secondary mass gets its own expected-mass covariate before heterogeneity terms.
    Xm=np.column_stack([X[:,:-4],E_mass,X[:,-4:]])
    h=X.shape[1]-4;lengths=(h,h+2,h+4)
    for f in folds:
        te=split==f;tr=~te
        if transfer:tr=tr&~np.isin(b,b[te])
        assert not(set(b[tr])&set(b[te]))
        nrb=len(set(zip(reg[te],b[te])))
        if tr.sum()<100 or nrb<5 or (not transfer and set(reg[tr])!=set(reg)) or (transfer and len(set(reg[tr]))<3):
            return {"status":"SUPPORT_STOP","fold":str(f),"train_cells":int(tr.sum()),"test_region_blocks":nrb}
        sc=predict(X,Y[:,:2],reg,b,tr,te,lengths)
        sm=predict(Xm,Y[:,2:3],reg,b,tr,te,tuple(k+1 for k in lengths))
        scores[te]=np.concatenate([sc,sm],axis=2)
        wt=wgt(reg,b,te)[te];v=np.einsum("i,imk->mk",wt,scores[te])
        foldreports.append({"fold":str(f),"cells":int(te.sum()),"train_cells":int(tr.sum()),"test_region_blocks":nrb,"MSE":dict(zip(names,v.tolist())),"W_minus_B_gain":(v[2]-v[3]).tolist()})
    assert np.isfinite(scores).all()
    full=wgt(reg,b,np.ones(len(X),bool));mu=np.einsum("i,imk->mk",full,scores)
    regions={};mats=[]
    for r in REGS:
        q=reg==r;bb=np.unique(b[q]);v=np.stack([scores[q&(b==k)].mean(0) for k in bb]);mats.append(v)
        regions[r]={"cells":int(q.sum()),"blocks":len(v),"MSE":dict(zip(names,v.mean(0).tolist()))}
    assert np.allclose(mu,np.mean([m.mean(0) for m in mats],axis=0))
    contrasts={}
    for lo,hi in [(0,1),(1,2),(2,3),(0,3)]:
        d=mu[lo]-mu[hi];bd=[m[:,lo]-m[:,hi] for m in mats]
        means=np.stack([a.mean(0) for a in bd]);omit=[]
        for i,z in enumerate(bd):
            assert len(z)>1
            om=(z.sum(0)-z)/(len(z)-1)
            omit.extend((means.sum(0)-means[i]+om)/len(REGS))
        om=np.asarray(omit)
        pos=np.sum(np.concatenate(bd)>0,axis=0);nblocks=sum(map(len,bd))
        fg=np.array([np.array(f["MSE"][names[lo]])-np.array(f["MSE"][names[hi]]) for f in foldreports])
        rng=np.random.default_rng(SEED+grain)
        boot=np.zeros((9999,3))
        for z in bd:boot+=z[rng.integers(0,len(z),size=(9999,len(z)))].mean(1)/len(REGS)
        contrasts[names[hi]+"-"+names[lo]]={"gain":d.tolist(),"relative_gain_percent":(100*d/np.maximum(mu[lo],1e-15)).tolist(),"positive_folds":(fg>0).sum(0).tolist(),"positive_region_blocks":pos.tolist(),"region_blocks":nblocks,"positive_regions":(means>0).sum(0).tolist(),"conditional_block95":np.quantile(boot,[.025,.975],axis=0).tolist(),"omit_block_range":[om.min(0).tolist(),om.max(0).tolist()]}
    p=contrasts["W-B"];n=contrasts["W-N"]
    screen=p["gain"][0]>0 and n["gain"][0]>0 and p["omit_block_range"][0][0]>0
    if transfer:screen=screen and p["positive_folds"][0]>=3
    else:screen=screen and p["positive_folds"][0]>=4 and p["positive_region_blocks"][0]/p["region_blocks"]>=.6
    return {"status":"SCORED","MSE":dict(zip(names,mu.tolist())),"contrasts":contrasts,"regions":regions,"folds":foldreports,"primary_screen":bool(screen)}

def main():
    o={"status":"START","scope":"Original macroecology: measured between-shot heterogeneity and range-defined within-family wing MPD; not realized coexistence or height use","response_order":["wing_family_residual","wing_raw_within_family","mass_family_residual"]}
    save(o)
    try:
        v5.check_overlap()
        names,R,shape,crs,T=read_ranges(o);assert len(names)==1141
        w=wing(o);match=np.array([n in w.index for n in names]);assert int(match.sum())==264
        nm=np.array(names)[match];RR=R[match]
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META)
        fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        family=np.array([fam[n] for n in nm]);assert len(set(family))==18
        Z=w.loc[nm,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float)
        Z[:,1:]=np.log(Z[:,1:]);Z=(Z-Z.mean(0))/Z.std(0);Z[:,:2]/=np.sqrt(2)
        total=R.sum(0);rich=RR.sum(0);cov=np.divide(rich,total,out=np.zeros_like(total,float),where=total>0)
        eligible=(rich>=5)&(cov>=.2);assert int(eligible.sum())==9310
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        pj=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1]
        lb=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        assert int((eligible&domain).sum())==8796
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        tx,ty=v5.edges(T,shape)
        o["status"]="CLIMATE";save(o);clim,cc=v5.climate(o,tx,ty);assert o["climate"]["sha256"]==CLIM_HASH
        old,oc,V,vc=gedi(o,tx,ty)
        base=eligible&domain&(cc>=.5)&(oc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(old).all(1)&np.isin(reg,REGS)
        assert [int((base&(reg==r)).sum()) for r in REGS]==[413,426,883,522]
        o["status"]="SUPPORT";save(o)
        A,E,k,nfam,err=dispersion(RR,Z,family)
        support=base&(vc>=.5)&np.isfinite(V).all(1)&(k>=3)&np.isfinite(A).all(1)&np.isfinite(E).all(1)
        fraction=np.divide(k,rich*(rich-1)/2,out=np.zeros_like(k),where=rich>=2)
        assert np.all(fraction[support]<=1)
        out={}
        for r in REGS:
            q=support&(reg==r);x=V[q];n=int(q.sum());blocks={str(g):len(np.unique(rc[q]//g,axis=0)) for g in GRAINS}
            wshare=np.divide(x[:,6:8],x[:,4:6]+x[:,6:8],out=np.full((n,2),np.nan),where=(x[:,4:6]+x[:,6:8])>0)
            weights0=v5.weights(reg,np.unique(rc//5,axis=0,return_inverse=True)[1],q)[q] if n else np.array([])
            def quant(z):return np.quantile(z,[0,.25,.5,.75,1],axis=0).tolist() if len(z) else None
            out[r]={"original_woody_cells":int((base&(reg==r)).sum()),"joint_sd_cells":int((base&(reg==r)&(vc>=.5)&np.isfinite(V).all(1)).sum()),"cells":n,"blocks":blocks,
                "within_family_pair_count_quantiles":quant(k[q]),"within_family_pair_fraction_quantiles":quant(fraction[q]),
                "between_variance_quantiles":quant(x[:,4:6]),"within_variance_quantiles":quant(x[:,6:8]),
                "within_share_quantiles":[quant(wshare[np.isfinite(wshare[:,j]),j]) for j in range(2)],
                "within_share_weighted_mean":[float(np.average(wshare[np.isfinite(wshare[:,j]),j],weights=weights0[np.isfinite(wshare[:,j])])) if np.isfinite(wshare[:,j]).any() else None for j in range(2)],
                "wing_family_residual_weighted_mean":float(weights0@(A[q,0]-E[q,0])) if n else None,
                "admitted":n>=100 and min(blocks.values())>=10}
        o["support"]={"original_V5_cells":int(base.sum()),"analysis_cells":int(support.sum()),"direct_dispersion_max_error":err,"regions":out}
        if support.sum()<1000 or not all(v["admitted"] for v in out.values()):
            o["status"]="SUPPORT_STOP";o["primary_pass"]=False;save(o);print("V65_RESULT="+json.dumps(o,allow_nan=False),flush=True);return
        q=support;vv=V[q]
        X=np.c_[np.log(total[q]),np.log(rich[q]),cov[q],abs(lat[q]),clim[q],np.log1p(vv[:,0]),vv[:,1],np.log1p(vv[:,2]),vv[:,3],vc[q],cc[q],vv[:,8:10],np.log(nfam[q]),fraction[q],E[q,0],
                np.log1p(vv[:,4]),np.log1p(100*vv[:,5]),np.log1p(vv[:,6]),np.log1p(100*vv[:,7])]
        Y=np.c_[A[q,0]-E[q,0],A[q,0],A[q,1]-E[q,1]]
        assert np.isfinite(X).all() and np.isfinite(Y).all()
        o["features"]=["log_range_richness","log_matched_richness","trait_coverage","abs_lat",*["bio"+str(i) for i in v5.BIO],"log1p_RH98","cover","log1p_PAI","bottom_fraction","joint_area","climate_area","mean_log1p_height_shotcount","mean_log1p_pavd_shotcount","log_family_richness","within_family_pair_fraction","expected_wing_MPD","log1p_between_RH98_var","log1p_100_between_PAVD_var","log1p_within_RH98_var","log1p_100_within_PAVD_var"]
        assert len(o["features"])==X.shape[1]
        o["tests"]={};o["status"]="SCORING";save(o)
        for tag,g,tr in [("spatial5",5,False),("spatial10",10,False),("region_transfer",5,True)]:
            o["tests"][tag]=score(X,Y,E[q,1],reg[q],rc[q],g,tr);save(o)
        o["primary_pass"]=all(v.get("primary_screen",False) for v in o["tests"].values())
        o["status"]="COMPLETE";save(o)
        print("V65_RESULT="+json.dumps(o,allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
