"""Conditional capacity under finite odds departure from a structural opportunity proxy."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,rasterio
from scipy.special import expit
from pyproj import Transformer
from partial_id_vertical_fd import artifact,quant
from joint_vertical_capacity import domains,NET,M,score
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v5_structure import gedi,edges,check_overlap,weights
from macro_fd_v16_batamp_structure import ENV_HASH
OUT=Path("structure_constrained_capacity.json")
ELLS=(0.,1.,5.,10.)
KS=(2.,4.,10.)
ANG=2/(4*M*M)
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("STRUCTURE_CAP_STAGE",o["status"],flush=True)
def fixed_k(X):
    n=len(X);assert n>=2 and X.shape==(n,3)
    best=np.zeros(n-1);qs=np.zeros((n-1,n))
    if n<=9:
        Q=((np.arange(1,2**n-1,dtype=np.int64)[:,None]>>np.arange(n))&1).astype(float)
        vals=np.sum((Q@X/n)**2,axis=1);cnt=Q.sum(1).astype(int)
        for k in range(1,n):
            v=np.flatnonzero(cnt==k);i=v[np.argmax(vals[v])]
            best[k-1]=vals[i];qs[k-1]=Q[i]
        hi=best.copy()
    else:
        for start in range(0,len(NET[3]),256):
            order=np.argsort(NET[3][start:start+256]@X.T,axis=1,kind="stable")
            cum=np.cumsum(X[order],axis=1)[:,:-1]/n
            v=np.sum(cum*cum,axis=2);i=np.argmax(v,axis=0)
            for k,j in enumerate(i):
                if v[j,k]>best[k]:
                    best[k]=v[j,k];qs[k]=0.;qs[k,order[j,:k+1]]=1.
        # Complements are also actual witnesses.
        for k in range(n-1):
            j=n-2-k
            if best[j]>best[k]:best[k]=best[j];qs[k]=1-qs[j]
        hi=best/(1-ANG)+1e-14
    assert np.allclose(qs.sum(1),np.arange(1,n)) and np.allclose(np.sum((qs@X/n)**2,axis=1),best,atol=1e-12)
    assert np.allclose(best,best[::-1],atol=1e-12)
    return best,hi,qs
def evaluate(fk,a,K):
    lo,hi,qs=fk;n=qs.shape[1]
    # Reflect layers before calculating odds to keep endpoints numerically stable.
    a=-np.abs(np.asarray(a,float));a=np.atleast_1d(a)
    if np.isinf(K):l=np.zeros(len(a));u=np.ones(len(a))
    else:l=expit(a-np.log(K));u=expit(a+np.log(K))
    k=np.arange(1,n,dtype=float)/n;p=l[:,None]+(u-l)[:,None]*k
    den=p*(1-p)
    g=np.divide((u-l)[:,None]**2,den,out=np.zeros_like(p),where=den>0)
    low=lo[None,:]*g;up=hi[None,:]*g
    ix=np.argmax(low,axis=1);v=low[np.arange(len(a)),ix];w=np.minimum(1.,np.max(up,axis=1))
    assert np.all(v<=w+1e-10)
    return v,np.maximum(v,w),ix,l,u
def selftest():
    rng=np.random.default_rng(20261204);err=0.;ncheck=0
    for n in range(3,10):
        A,W=domains(rng.normal(size=(n,3)));X=np.c_[A,W]/np.sqrt(2);fk=fixed_k(X)
        Q=((np.arange(2**n,dtype=np.int64)[:,None]>>np.arange(n))&1).astype(float)
        for a in (-40.,-4.,-1.,0.,1.,4.,40.):
            last=-1.
            for K in (1.,2.,4.,10.,np.inf):
                l,u=(0.,1.) if np.isinf(K) else (float(expit(-abs(a)-np.log(K))),float(expit(-abs(a)+np.log(K))))
                s=np.array([score(X,l+(u-l)*q) for q in Q]);e=float(s.max())
                v,h,idx,_,_=evaluate(fk,a,K);v=float(v[0]);h=float(h[0]);err=max(err,abs(v-e))
                assert abs(v-e)<1e-9 and v<=h+1e-12 and v>=last-1e-12
                assert abs(score(X,l+(u-l)*fk[2][idx[0]])-v)<1e-9
                if K==1:assert v==0.
                last=v;ncheck+=1
    return {"exact_scenario_checks":ncheck,"max_abs_error":err}
def main():
    o={"status":"START","limits":["conditional mathematical scenarios only","GEDI product-of-means two-slab index not local vegetation density or free air","K and ell hypothetical not estimated","no above-canopy use in scenario","not calibrated SDM"]}
    try:
        o["selftest"]=selftest()
        old=artifact(15788553115,"b72e4d3686956cd16de60270b6a56aaeb67facb6418830b5f4652d5ad8a45f4c")
        j=json.loads(old.read("joint_vertical_capacity.json"));assert j["status"]=="COMPLETE_CERTIFIED_POTENTIAL_ATLAS"
        raw=old.read("joint_vertical_capacity_96km.tif");assert hashlib.sha256(raw).hexdigest()=="5a5247d707065395c02b533cde17d021f06a14653b94cf85aef568bb60780210"
        at=artifact(15776319230,"a2f4121a330171947fb4f275933c25acedaf98f593ff607d21c05c79d9099a2e")
        atm=json.loads(at.read("acoustic_atmosphere_atlas.json"));assert len(atm["species"])==262
        a=source(o);w=wing(o);ns,R,shape,crs,T=read_ranges(o);ix={n:i for i,n in enumerate(ns)}
        joint=sorted(set(atm["species"])&set(w.index));assert len(joint)==147
        f=a.loc[joint,"PF"].to_numpy(float);assert np.array_equal(f,[atm["species"][n]["PF_kHz"] for n in joint])
        z=np.c_[np.log(f),w.loc[joint,"AR"].to_numpy(float),np.log(w.loc[joint,"WL_N_m2"].to_numpy(float))]
        sd=z.std(0);assert np.allclose(sd,list(j["support"]["global_trait_SD"].values()),rtol=1e-12);z/=sd
        J=R[[ix[n] for n in joint]];n=J.sum(0);full=R.sum(0);N=R.shape[1]
        with rasterio.MemoryFile(raw) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            D={k:ds.read(i).ravel() for i,k in enumerate(ds.descriptions,1)}
            base=D["joint_richness"]!=ds.nodata
        assert base.sum()==6590 and np.array_equal(D["joint_richness"][base],n[base]) and np.array_equal(D["mapped_richness"][base],full[base])
        cov=np.divide(n,full,out=np.zeros(N,float),where=full>0);assert np.allclose(D["joint_coverage"][base],cov[base],atol=1e-7)
        rc=np.array(np.unravel_index(np.arange(N),shape)).T
        xx=T.c+(rc[:,1]+.5)*T.a;yy=T.f+(rc[:,0]+.5)*T.e
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(xx,yy)
        _,l0=rev.transform(xx,yy+abs(T.e)/2);_,l1=rev.transform(xx,yy-abs(T.e)/2)
        reg=np.full(N,"other",dtype="U24")
        for k,(l,h,b,t) in REGIONS.items():
            m=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[m]=="other");reg[m]=k
        o["status"]="JOINT_ROSTER_VERIFIED";save(o)
        check_overlap();veg,vc=gedi(o,*edges(T,shape))
        assert {k:v["sha256"] for k,v in o["GEDI"]["metrics"].items()}==ENV_HASH
        H,cover,pai,bot=veg.T
        latok=(np.maximum(l0,l1)<=51.6)&(np.minimum(l0,l1)>=-51.6)
        good=(vc>=.5)&np.isfinite(veg).all(1)&(H>5)&(cover>=.3)&(pai>0)&(bot>=0)&(bot<=1)
        use=base&latok&good&np.isin(reg,list(REGIONS))
        o["support"]={"atlas_cells":int(base.sum()),"latitude_cells":int((base&latok).sum()),"structure_cells":int((base&latok&good).sum()),"named_region_cells":int(use.sum()),"high_coverage_cells":int((use&(cov>=.5)).sum()),"regions":{k:int((use&(reg==k)).sum()) for k in REGIONS}}
        assert use.any()
        d=np.zeros(N);d[use]=2*pai[use]*(2*bot[use]-1)/H[use]
        o["status"]="STRUCTURE_SUPPORT_VERIFIED";save(o)
        bands={"matched_richness":n,"trait_coverage":cov,"GEDI_support":vc,"RH98_m":H,"PAI":pai,"bottom_PAVD_fraction":bot,"effective_density_contrast_per_m":d,"opportunity_upper_ell5":expit(5*d)}
        origlo=np.full(N,np.nan);orighi=origlo.copy()
        results={(ell,K):(np.full(N,np.nan),np.full(N,np.nan)) for ell in ELLS for K in KS}
        groups={}
        for i in np.flatnonzero(use):groups.setdefault(np.packbits(J[:,i]).tobytes(),[]).append(int(i))
        o["support"]["unique_portfolios"]=len(groups);maxreplay=0.;maxwidth=0.;witness=0.
        for ids in groups.values():
            m=J[:,ids[0]];assert np.all(J[:,ids]==m[:,None])
            A,W=domains(z[m]);X=np.c_[A,W]/np.sqrt(2);fk=fixed_k(X)
            lo,hi,_,_,_=evaluate(fk,0,np.inf)
            pl=D["w50_joint_lower"][ids];ph=D["w50_joint_upper"][ids]
            assert np.all(lo[0]<=ph+2e-7) and np.all(hi[0]>=pl-2e-7)
            maxreplay=max(maxreplay,float(np.max(np.abs(lo[0]-pl))))
            origlo[ids]=np.maximum(lo[0],pl.astype(float)-2e-7);orighi[ids]=np.minimum(hi[0],ph.astype(float)+2e-7)
            assert np.all(origlo[ids]<=orighi[ids]+1e-10)
            for ell in ELLS:
                last=np.zeros(len(ids))
                for K in KS:
                    l,h,idx,a0,b0=evaluate(fk,ell*d[ids],K)
                    assert np.all(l>=last-1e-12) and np.all(l<=orighi[ids]+1e-9)
                    h=np.minimum(h,orighi[ids]);h=np.maximum(h,l)
                    for k,i in enumerate(ids):
                        q=a0[k]+(b0[k]-a0[k])*fk[2][idx[k]]
                        e=abs(score(X,q)-l[k]);witness=max(witness,e);assert e<1e-10
                    results[ell,K][0][ids]=l;results[ell,K][1][ids]=h;last=l
                    maxwidth=max(maxwidth,float(np.max(h-l)))
        o["numeric"]={"max_prior_lower_difference":maxreplay,"max_witness_error":witness,"max_constrained_bracket_width":maxwidth}
        bands.update(unconstrained_lower=origlo,unconstrained_upper=orighi)
        block=np.unique(rc//5,axis=0,return_inverse=True)[1]
        def summ(v,mask,w):
            return {"mean":float(w@v[mask]),"cell_equal":quant(v[mask])}
        o["cohorts"]={}
        for tag,mask in [("primary",use),("coverage50",use&(cov>=.5))]:
            if not mask.any():o["cohorts"][tag]={"status":"SUPPORT_STOP"};continue
            sub={}
            for k in ["all",*REGIONS]:
                q=mask if k=="all" else mask&(reg==k)
                if not q.any():continue
                wt=weights(reg,block,q)[q];rr={"cells":int(q.sum()),"unconstrained":[float(wt@origlo[q]),float(wt@orighi[q])],"scenarios":{}}
                for ell,K in results:
                    lo,hi=results[ell,K];nl,nh=results[0.,K]
                    rr["scenarios"][f"L{int(ell)}_K{int(K)}"]={"capacity_bounds":[float(wt@lo[q]),float(wt@hi[q])],
                        "ratio_to_unconstrained_bounds":[float(wt@(lo[q]/orighi[q])),float(wt@(hi[q]/origlo[q]))],
                        "extra_imbalance_loss_bounds":[float(wt@(nl[q]-hi[q])),float(wt@(nh[q]-lo[q]))] if ell else [0.,0.],
                        "lower_cap":summ(lo,q,wt)}
                rr["opportunity_upper_ell5"]=summ(expit(5*d),q,wt);sub[k]=rr
            o["cohorts"][tag]=sub
        for ell,K in results:
            lo,hi=results[ell,K]
            bands[f"L{int(ell)}_K{int(K)}_lower"]=lo;bands[f"L{int(ell)}_K{int(K)}_upper"]=hi
        path=Path("structure_constrained_capacity_96km.tif")
        with rasterio.open(path,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            ds.update_tags(interpretation="Hypothetical finite selection-odds scenario; not actual flight height or free-air volume")
            for i,(k,v) in enumerate(bands.items(),1):
                x=np.where(use&np.isfinite(v),v,-9999.).astype("float32").reshape(shape);ds.write(x,i);ds.set_band_description(i,k)
        with rasterio.open(path) as ds:
            for i,(k,v) in enumerate(bands.items(),1):
                assert ds.descriptions[i-1]==k and np.array_equal(ds.read(i).ravel(),np.where(use&np.isfinite(v),v,-9999.).astype("float32"))
        o["map"]={"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"bytes":path.stat().st_size,"bands":list(bands)}
        o["status"]="COMPLETE_CONDITIONAL_STRUCTURE_CAPACITY";save(o)
        print("STRUCTURE_CAP_RESULT",json.dumps({k:o[k] for k in ("support","numeric","cohorts","map")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240];save(o);raise
if __name__=="__main__":main()
