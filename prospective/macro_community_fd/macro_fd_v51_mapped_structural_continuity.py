"""V51 mapped range local structural continuity; no observed-altitude or occupancy fit."""
import json,sys,itertools,math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT),str(ROOT/"v32_latitude")]
import macro_fd_v37_sensor_stratum as v37
from macro_fd_v4_global_ranges import REGIONS,META,blob
from macro_fd_v5_structure import check_overlap,gedi
from macro_fd_v16_batamp_structure import ENV_HASH
from latitude_control import balanced_weights,native_block_folds
v=v37.v
OUT=Path("v51_mapped_structural_continuity.json")
AXES=("joint","RH50_RH98_ratio","bottom_PAVD_fraction")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V51_STAGE="+o["status"],flush=True)
def input_data(o):
    check_overlap()
    d=v37.sensor_archive(o)["gedi"];a=v37.archive()
    names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
    w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index();assert len(tab)==1034
    sub=tab[tab.dphy_invertebrate>=1.];assert len(sub)==682
    raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
    meta=pd.read_csv(Path("phylacine")/META)
    fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
    families=np.array([fam[n] for n in sub.index]);assert len(set(families))==17
    M=R[[names.index(n) for n in sub.index]]
    rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
    rev=Transformer.from_crs(crs,4326,always_xy=True)
    lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
    la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
    whole=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
    for z in (a,d):
        assert np.array_equal(rc,z["rc"]) and np.allclose(lon,z["lon"],equal_nan=True) and np.allclose(lat,z["lat"],equal_nan=True)
    reg=np.full(len(rc),"other",dtype="U24")
    for r,(l,h,bot,top) in REGIONS.items():
        q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
    o["status"]="GEDI_REPLAY";save(o)
    veg,vc=gedi(o,*v.edges(T,shape))
    assert {k:x["sha256"] for k,x in o["GEDI"]["metrics"].items()}==ENV_HASH
    assert o["GEDI"]["common_native_pixels"]==749456
    h1=d["rh98"];h2=veg[:,0];f=d["valid_fraction"];c=a["tree_cover_pct"]
    ratio=np.divide(d["rh50"],h1,out=np.full_like(h1,np.nan),where=np.isfinite(h1)&(h1>=5))
    X=np.c_[lat,abs(lat),np.sin(np.radians(lon)),np.cos(np.radians(lon)),np.log1p(h1),np.log1p(h2),veg[:,1],c,np.log1p(veg[:,2]),vc,f]
    Y=np.c_[ratio,veg[:,3]]
    land=(a["land_fraction"]>=.5)&np.isfinite(c)&(reg!="other")
    q=land&whole&np.isfinite(X).all(1)&np.isfinite(Y).all(1)&(vc>=.5)&(f>=.5)
    ref=json.loads((ROOT/"V38_STRUCTURE_PROXY_RESULT.json").read_text())["series"]["50"]["candidate_cells"]
    assert int(q.sum())==ref==4126,(int(q.sum()),ref)
    o["status"]="CLIMATE";save(o)
    clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
    X=np.c_[X,clim];assert X.shape[1]==17
    k=q&(cc>=.5)&np.isfinite(X).all(1)&(M.sum(0)>=1)
    o["input_replay"]={"common_environment_cells":int(q.sum()),"strict_species":len(sub),"families":len(set(families)),
        "final_cells":int(k.sum()),"regions":{r:{"environment_cells":int((q&(reg==r)).sum()),"final_cells":int((k&(reg==r)).sum())} for r in REGIONS}}
    return X[k],Y[k],M[:,k],rc[k],reg[k],families,np.array(sub.index)
def residualize(X,Y,rc,region):
    b=np.unique(rc//5,axis=0,return_inverse=True)[1]
    f=native_block_folds(rc,5)
    if len(X)<100 or len(set(b))<10 or any((f==i).sum()<10 or len(set(b[f==i]))<2 for i in range(5)):return None
    R=np.full_like(Y,np.nan);mse=[]
    rg=np.full(len(X),region)
    for k in range(5):
        te=f==k;tr=~te;assert not set(b[te])&set(b[tr])
        w=balanced_weights(rg[tr],b[tr]);wt=balanced_weights(rg[te],b[te])
        p=v37.prior.ridge(X,Y,tr,te,w,.1,False)
        assert p.shape==Y[te].shape and np.isfinite(p).all()
        R[te]=Y[te]-p
        mse.append((wt@(R[te]**2)).tolist())
    assert np.isfinite(R).all()
    return R,{"fold_mse":mse,"equal_block_mse":(balanced_weights(rg,b)@(R**2)).tolist(),"blocks5":len(set(b))}
def ranks(y):
    n=len(y);a=2*(rankdata(y,axis=0,method="average")-.5)/n-1
    assert abs(a.mean(0)).max()<1e-12 and abs(a).max()<=1
    return np.c_[a.mean(1),a]
def fine_scores(X,E,M,rc):
    # Exact same spatial block/displacement/ordinary environment-contrast class.
    keys,bi=np.unique(rc//5,axis=0,return_inverse=True)
    sd=X.std(0);sd[sd<1e-12]=1
    Z=(X-X.mean(0))/sd
    ns=M.shape[0];out=np.full((ns,len(keys),3),np.nan)
    totals={"blocks":len(keys),"all_pairs":0,"admitted_strata":0,"admitted_pairs":0,"informative_species_blocks":0}
    for k in range(len(keys)):
        ix=np.flatnonzero(bi==k)
        ix=ix[np.lexsort((rc[ix,1],rc[ix,0]))]
        if len(ix)<2:continue
        groups={}
        for i,j in itertools.combinations(ix.tolist(),2):
            dr,dc=map(int,rc[j]-rc[i]);assert dr>0 or (dr==0 and dc>0)
            delta=float(np.sqrt(np.mean((Z[j]-Z[i])**2)))
            bin_=int(np.searchsorted([.5,1.],delta,side="right"))
            groups.setdefault((dr,dc,bin_),[]).append((i,j))
            totals["all_pairs"]+=1
        sum_=np.zeros((ns,3));n=np.zeros(ns,int);strata=np.zeros(ns,int)
        for q in groups.values():
            if len(q)<4:continue
            a,b=np.array(q,int).T
            Q=ranks((E[a]-E[b])**2)
            totals["admitted_strata"]+=1;totals["admitted_pairs"]+=len(q)
            occ=M[:,a]&M[:,b]
            c=occ.sum(1);valid=(c>=2)&(c<len(q))
            if not valid.any():continue
            sum_[valid]+=occ[valid].astype(float)@Q
            n[valid]+=c[valid];strata[valid]+=1
        good=(n>=5)&(strata>=2)
        out[good,k]=sum_[good]/n[good,None]
        totals["informative_species_blocks"]+=int(good.sum())
    return keys,out,totals
def coarse_scores(keys,S):
    coarse,inv=np.unique(keys//2,axis=0,return_inverse=True)
    C=np.full((S.shape[0],len(coarse),S.shape[2]),np.nan)
    for k in range(len(coarse)):
        a=S[:,inv==k];good=np.isfinite(a[:,:,0]);n=good.sum(1)
        C[n>0,k]=np.nansum(a[n>0],axis=1)/n[n>0,None]
    return coarse,C
def roster_gate(keys5,S5,keys10,S10):
    a=np.isfinite(S5[:,:,0]);b=np.isfinite(S10[:,:,0])
    live=(a.sum(1)>=5)&(b.sum(1)>=4)
    f5=native_block_folds(keys5*5,5);f10=native_block_folds(keys10*10,10)
    for m,f in ((a,f5),(b,f10)):
        for k in range(5):
            live &= (~m[:,f==k].any(1)) | (m[:,f!=k].sum(1)>=2)
    return live,f5,f10
def species_weights(family):
    _,ix,n=np.unique(family,return_inverse=True,return_counts=True)
    w=1/(len(n)*n[ix]);assert np.isclose(w.sum(),1)
    return w
def score(S,family,folds):
    live=np.isfinite(S[:,:,0]);w=species_weights(family)
    weights=w[:,None]*live/live.sum(1)[:,None]
    assert np.isclose(weights.sum(),1)
    errors=np.full((*S.shape[:2],3,3),np.nan);records=[]
    for k in range(5):
        tr=live&(folds[None,:]!=k);te=live&(folds[None,:]==k)
        assert (tr.sum(1)>=2).all()
        assert te.any()
        means=np.sum(np.where(tr[:,:,None],S,0),axis=1)/tr.sum(1)[:,None]
        N=w@means
        F=np.broadcast_to(N,means.shape).copy()
        for f in set(family):
            ii=np.flatnonzero(family==f)
            if len(ii)>1:F[ii]=(means[ii].sum(0)-means[ii])/(len(ii)-1)
        pred=(np.broadcast_to(N,means.shape),F,means)
        for j,p in enumerate(pred):
            diff=(S-p[:,None,:])**2
            errors[:,:,j,:][te]=diff[te]
        wt=np.where(te,weights,0);wt/=wt.sum()
        records.append({"fold":k,"species_block_rows":int(te.sum()),"blocks":int(te.any(0).sum()),"mse":np.einsum("sb,sbma->ma",wt,np.nan_to_num(errors)).tolist()})
    assert np.isfinite(errors[live]).all() and np.isnan(errors[~live]).all()
    loss=np.einsum("sb,sbma->ma",weights,np.nan_to_num(errors))
    mean=np.einsum("sb,sba->a",weights,np.nan_to_num(S))
    # Aggregate per block before applying common sign references.
    bc=np.einsum("sb,sba->ba",weights,np.nan_to_num(S))
    bw=weights.sum(0)
    assert np.allclose(bc.sum(0),mean)
    return {"mse":dict(zip(("N","F","S"),loss.tolist())),"S_F_gain":(loss[1]-loss[2]).tolist(),"S_N_gain":(loss[0]-loss[2]).tolist(),
            "mean_continuity":mean.tolist(),"positive_blocks":((bc[bw>0]/bw[bw>0,None])>0).sum(0).tolist(),
            "negative_blocks":((bc[bw>0]/bw[bw>0,None])<0).sum(0).tolist(),
            "blocks":int((bw>0).sum()),"folds":records},bc[bw>0]
def aggregate_scores(region,grain):
    rs=list(region)
    mats={m:np.array([region[r]["scores"][str(grain)]["mse"][m] for r in rs]) for m in ("N","F","S")}
    sf=mats["F"]-mats["S"];sn=mats["N"]-mats["S"]
    mean=np.array([region[r]["scores"][str(grain)]["mean_continuity"] for r in rs])
    loo=np.array([np.delete(sf,i,axis=0).mean(0) for i in range(len(rs))])
    primary=bool(sf[:,0].mean()>0 and sn[:,0].mean()>0 and (sf[:,0]>0).sum()>=math.ceil(2*len(rs)/3) and loo[:,0].min()>0)
    return {"region_count":len(rs),"mse":{m:a.mean(0).tolist() for m,a in mats.items()},
        "S_F_gain":sf.mean(0).tolist(),"S_N_gain":sn.mean(0).tolist(),
        "regions_improved_S_F":(sf>0).sum(0).tolist(),"omit_one_region_min_S_F":loo.min(0).tolist(),
        "mean_continuity":mean.mean(0).tolist(),"regions_negative_continuity":(mean<0).sum(0).tolist(),"repeatability_pass":primary}
def null_reference(blocks,g):
    A=np.concatenate(blocks,axis=0)/len(blocks)
    rng=np.random.default_rng(20261201+g)
    signs=rng.choice(np.array([-1.,1.]),size=(4999,len(A)))
    null=signs@A;obs=A.sum(0)
    return {"observed":obs.tolist(),"conditional_null_quantiles":np.quantile(null,[.025,.5,.975],axis=0).tolist(),
        "rank_le":((null<=obs).sum(0)/len(null)).tolist(),"draws":len(null),"blocks":len(A),
        "interpretation":"conditional common block sign reference; symmetry/exchangeability not demonstrated"}
def main():
    o={"status":"START","scope":"mapped local profile continuity conditional on geographic and environmental comparison strata",
        "axes":list(AXES),"regions":{},"original_sdm_admitted":False}
    save(o)
    try:
        X,Y,M,rc,reg,family,names=input_data(o)
        eligible={};block_ref={"5":[],"10":[]}
        for r in REGIONS:
            q=reg==r
            rec={"cells":int(q.sum())};o["regions"][r]=rec
            o["status"]="REGION_"+r;save(o)
            env=residualize(X[q],Y[q],rc[q],r)
            if env is None:rec["status"]="ENVIRONMENT_SUPPORT_STOP";save(o);continue
            E,diag=env;rec["environment"]=diag
            keys5,S5,tot=fine_scores(X[q],E,M[:,q],rc[q])
            keys10,S10=coarse_scores(keys5,S5)
            rec["pair_support"]=tot
            roster,f5,f10=roster_gate(keys5,S5,keys10,S10)
            rec["eligible_species"]=int(roster.sum())
            rec["eligible_families"]=len(set(family[roster]))
            rec["eligible_species_names"]=names[roster].tolist()
            a=np.isfinite(S5[roster,:,0]);b=np.isfinite(S10[roster,:,0])
            rec["support"]={"5":{"blocks":int(a.any(0).sum()),"rows":int(a.sum()),"folds":int(len(set(f5[a.any(0)])))},
                            "10":{"blocks":int(b.any(0).sum()),"rows":int(b.sum()),"folds":int(len(set(f10[b.any(0)])))}}
            if roster.sum()<20 or any(z["blocks"]<10 or z["folds"]<5 for z in rec["support"].values()):
                rec["status"]="SPECIES_SUPPORT_STOP";save(o);continue
            rec["status"]="SCORED";rec["scores"]={}
            for grain,S,f in ((5,S5,f5),(10,S10,f10)):
                z,bc=score(S[roster],family[roster],f)
                rec["scores"][str(grain)]=z;block_ref[str(grain)].append(bc)
            eligible[r]=rec;save(o)
        o["admitted_regions"]=list(eligible)
        o["primary_pass"]=False
        if len(eligible)>=4:
            o["aggregate"]={}
            for g in (5,10):
                z=aggregate_scores(eligible,g);z["continuity_sign_reference"]=null_reference(block_ref[str(g)],g)
                assert np.allclose(z["mean_continuity"],z["continuity_sign_reference"]["observed"])
                o["aggregate"][str(g)]=z
            o["primary_pass"]=all(z["repeatability_pass"] for z in o["aggregate"].values())
            o["status"]="COMPLETE"
        else:o["status"]="SUPPORT_STOP"
        save(o)
        compact={k:o[k] for k in ("status","scope","axes","input_replay","admitted_regions","primary_pass","original_sdm_admitted")}
        compact["regions"]={r:{k:v for k,v in a.items() if k!="eligible_species_names"} for r,a in o["regions"].items()}
        if "aggregate" in o:compact["aggregate"]=o["aggregate"]
        print("V51_RESULT="+json.dumps(compact,allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
