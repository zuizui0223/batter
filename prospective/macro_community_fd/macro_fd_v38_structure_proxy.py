"""V38: environmental comparability of two GEDI structure proxies, no bat outcomes."""
import json,sys
from pathlib import Path
import numpy as np
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT),str(ROOT/"v32_latitude")]
from macro_fd_v37_sensor_stratum import sensor_archive,support,prior
from macro_fd_v33a_cover import archive
from macro_fd_v33_environment_gradient import grid
from macro_fd_v5_structure import gedi,edges,check_overlap
from macro_fd_v16_batamp_structure import ENV_HASH
from macro_fd_v4_global_ranges import REGIONS
from latitude_control import balanced_weights,native_block_folds,compare
OUT=Path("v38_structure_proxy.json")
GRAINS=(5,10)
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V38_STAGE="+o["status"],flush=True)
def corr(x,y,w):
    a=x-w@x;b=y-w@y
    va=w@(a*a);vb=w@(b*b)
    return float(w@(a*b)/np.sqrt(va*vb)) if min(va,vb)>1e-15 else None
def diagnostic(X,y,h1,h2,rc,reg,g):
    b=np.unique(rc//g,axis=0,return_inverse=True)[1]
    out={"cells":len(y),"blocks":len(set(b))}
    if len(y)<30 or len(set(b))<5:
        out["status"]="SUPPORT_STOP";return out
    w=balanced_weights(reg,b);d=h1-h2
    mu=w@X[:,:-1];sd=np.sqrt(w@((X[:,:-1]-mu)**2));sd[sd<1e-12]=1.
    z=np.c_[np.ones(len(X)),(X[:,:-1]-mu)/sd]
    pair=np.c_[X[:,-1],y]
    coef,_,rank,_=np.linalg.lstsq(z*np.sqrt(w[:,None]),pair*np.sqrt(w[:,None]),rcond=None)
    residual=pair-z@coef
    out.update(status="SCORED",height_mean_2294_minus_2339=float(w@d),height_mean_abs_difference=float(w@abs(d)),
               height_correlation=corr(h1,h2,w),raw_proxy_correlation=corr(pair[:,0],pair[:,1],w),
               partial_proxy_correlation=corr(residual[:,0],residual[:,1],w),control_rank=int(rank),
               residual_variance=(w@(residual*residual)).tolist())
    return out
def prediction(X,y,rc,reg,admitted,g):
    by={};foldout={};blockout={}
    for r in admitted:
        q=reg==r;rr=rc[q];rg=reg[q];x=X[q];yy=y[q,None]
        b=np.unique(rr//g,axis=0,return_inverse=True)[1]
        f=native_block_folds(rr,g);sc=np.full((len(yy),3),np.nan);folds=[]
        for k in range(5):
            te=f==k;tr=~te;assert not set(b[te])&set(b[tr])
            w=balanced_weights(rg[tr],b[tr]);wt=balanced_weights(rg[te],b[te])
            p=[np.broadcast_to(w@yy[tr],yy[te].shape)]
            p.extend(np.clip(prior.ridge(x[:,:n],yy,tr,te,w,.1,False),0,1) for n in (X.shape[1]-1,X.shape[1]))
            for i,v in enumerate(p):sc[te,i]=((v-yy[te])**2).sum(1)
            s=wt@sc[te];folds.append({"fold":k,"cells":int(te.sum()),"V_B":float(s[1]-s[2])})
        assert np.isfinite(sc).all()
        m=balanced_weights(rg,b)@sc;by[r]=dict(zip(("N","B","V"),m.tolist()));foldout[r]=folds
        v=[float((sc[b==k,1]-sc[b==k,2]).mean()) for k in np.unique(b)]
        blockout[r]={"blocks":len(v),"positive":sum(x>0 for x in v),"V_B":v}
        assert np.isclose(np.mean(v),m[1]-m[2])
    m={k:np.array([r[k] for r in by.values()]) for k in ("N","B","V")}
    return {"MSE":{k:float(x.mean()) for k,x in m.items()},"regions":by,"folds":foldout,"blocks":blockout,
            "comparisons":{"V_vs_B":compare(m["B"],m["V"]),"V_vs_N":compare(m["N"],m["V"]),"B_vs_N":compare(m["N"],m["B"])}}
def main():
    o={"status":"START","scope":"coarse-grid proxy comparability only; overlapping GEDI sources; no bat outcome"};save(o)
    try:
        check_overlap();shape,T,crs=grid(o);a=archive();d=sensor_archive(o)["gedi"]
        rc=np.array(np.unravel_index(np.arange(np.prod(shape)),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        whole=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        for q in (a,d):
            assert np.array_equal(rc,q["rc"]) and np.allclose(lon,q["lon"],equal_nan=True) and np.allclose(lat,q["lat"],equal_nan=True)
        o["status"]="GEDI_2339_REPLAY";save(o)
        veg,vc=gedi(o,*edges(T,shape))
        assert {k:x["sha256"] for k,x in o["GEDI"]["metrics"].items()}==ENV_HASH
        assert o["GEDI"]["common_native_pixels"]==749456
        assert veg.shape==(len(rc),4)
        h1=d["rh98"];h2=veg[:,0];f=d["valid_fraction"];c=a["tree_cover_pct"];y=veg[:,3]
        ratio=np.divide(d["rh50"],h1,out=np.full_like(h1,np.nan),where=np.isfinite(h1)&(h1>=5))
        assert np.all((ratio[np.isfinite(ratio)]>=0)&(ratio[np.isfinite(ratio)]<=1+1e-8))
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,u,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=u)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        land=(a["land_fraction"]>=.5)&np.isfinite(c)&(reg!="other")
        X=np.c_[lat,abs(lat),np.sin(np.radians(lon)),np.cos(np.radians(lon)),np.log1p(h1),np.log1p(h2),veg[:,1],c,np.log1p(veg[:,2]),vc,f,ratio]
        o["feature_order"]=["signed_lat","abs_lat","sin_lon","cos_lon","log1p_RH98_2294","log1p_RH98_2339","cover_2339","VCF_cover_pct","log1p_PAI","support_2339","support_2294","ratio_2294"]
        finite=np.isfinite(X).all(1)&np.isfinite(y)
        o["coverage"]={}
        for r in REGIONS:
            b=land&(reg==r);rows=[]
            for k in range(0,90,10):
                q=b&(abs(lat)>=k)&(abs(lat)<k+10)
                if q.any():
                    rows.append({"lat_start":k,"land":int(q.sum()),"whole_GEDI":int((q&whole).sum()),
                                 "common50":int((q&whole&finite&(f>=.5)&(vc>=.5)).sum()),
                                 "common25":int((q&whole&finite&(f>=.25)&(vc>=.25)).sum())})
            o["coverage"][r]=rows
        o["status"]="SCORING";o["series"]={};save(o)
        for t in (.5,.25):
            q=land&whole&finite&(f>=t)&(vc>=t)
            sup=support(rc[q],reg[q],list(REGIONS));admitted=[r for r in REGIONS if sup[r]["admitted"]]
            out={"candidate_cells":int(q.sum()),"support":sup,"admitted":admitted,"diagnostic":{}}
            for g in GRAINS:
                out["diagnostic"][str(g)]={}
                for r in REGIONS:
                    j=q&(reg==r)
                    out["diagnostic"][str(g)][r]=diagnostic(X[j],y[j],h1[j],h2[j],rc[j],reg[j],g)
                out["diagnostic"][str(g)]["all_regions_equal_weight"]=diagnostic(X[q],y[q],h1[q],h2[q],rc[q],reg[q],g)
            if len(admitted)>=4:
                j=q&np.isin(reg,admitted);out["status"]="SCORED";out["scored_cells"]=int(j.sum())
                out["prediction"]={str(g):prediction(X[j],y[j],rc[j],reg[j],admitted,g) for g in GRAINS}
            else:out["status"]="SUPPORT_STOP"
            o["series"][str(int(t*100))]=out;save(o)
        o["status"]="COMPLETE";save(o)
        print("V38_RESULT="+json.dumps({k:o[k] for k in ("sensor_archive","GEDI","coverage","feature_order","series")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
