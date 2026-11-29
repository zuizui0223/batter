"""V40: nested local residual corrections on exact V39 support."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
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
OUT=Path("v40_profile_adaptation.json")
GRAINS=(5,10)
MOD=("N","C","E","P","J","L")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V40_STAGE="+o["status"],flush=True)
def overlap(X,rc,reg,r,g):
    b=np.unique(rc//g,axis=0,return_inverse=True)[1]
    target=reg==r
    donor=~target&~np.isin(b,b[target])
    assert len(set(reg[donor]))==len(REGIONS)-1
    assert not set(b[donor])&set(b[target])
    w=balanced_weights(reg[donor],b[donor])
    mu=w@X[donor];sd=np.sqrt(w@((X[donor]-mu)**2));sd[sd<1e-12]=1.
    z=(X-mu)/sd
    zd=z[donor];f=native_block_folds(rc[donor],g)
    d0=np.full(donor.sum(),np.nan)
    for k in range(5):
        q=f==k
        assert q.any() and (~q).any()
        d0[q]=cKDTree(zd[~q]).query(zd[q],k=1)[0]
    assert np.isfinite(d0).all()
    ix=np.argsort(d0,kind="stable")
    limit=float(d0[ix[np.searchsorted(np.cumsum(w[ix]),.95)]])
    dt=cKDTree(zd).query(z[target],k=1)[0]
    eligible=np.zeros(len(X),bool);eligible[target]=dt<=limit
    return donor,eligible,{"donor_cells":int(donor.sum()),"target_cells":int(target.sum()),"eligible":int(eligible.sum()),"distance_limit":limit,"target_distance_quantiles":np.quantile(dt,[0,.25,.5,.75,.95,1]).tolist()}
def score(X,y,rc,reg,r,g,donor,target):
    blocks=np.unique(rc//g,axis=0,return_inverse=True)[1]
    assert not set(blocks[donor])&set(blocks[target]) and not set(reg[donor])&set(reg[target])
    ww=balanced_weights(reg[donor],blocks[donor])
    raw=prior.ridge(X,y[:,None],donor,target,ww,.1,False).ravel()
    yt=y[target];xt=X[target];rt=rc[target];rg=reg[target];bt=blocks[target]
    residual=(yt-raw)[:,None]
    f=native_block_folds(rt,g);err=np.full((len(yt),len(MOD)),np.nan);folds=[]
    for k in range(5):
        te=f==k;tr=~te;assert not set(bt[tr])&set(bt[te])
        w=balanced_weights(rg[tr],bt[tr]);wt=balanced_weights(rg[te],bt[te])
        mean=w@yt[tr];offset=w@residual[tr,0]
        e=prior.ridge(xt[:,:-1],residual,tr,te,w,.1,False).ravel()
        p=prior.ridge(xt[:,-1:],residual,tr,te,w,.1,False).ravel()
        j=prior.ridge(xt,residual,tr,te,w,.1,False).ravel()
        loc=prior.ridge(xt,yt[:,None],tr,te,w,.1,False).ravel()
        pred=np.column_stack([np.full(te.sum(),mean),raw[te]+offset,raw[te]+e,raw[te]+p,raw[te]+j,loc])
        err[te]=(np.clip(pred,0,1)-yt[te,None])**2
        mm=wt@err[te]
        folds.append({"fold":k,"cells":int(te.sum()),"MSE":dict(zip(MOD,mm.tolist())),"calibration_offset":float(offset)})
    assert np.isfinite(err).all()
    mm=balanced_weights(rg,bt)@err
    bb={str(int(b)):dict(zip(MOD,err[bt==b].mean(0).tolist())) for b in np.unique(bt)}
    return {"cells":len(yt),"blocks":len(bb),"MSE":dict(zip(MOD,mm.tolist())),"folds":folds,"block_scores":bb}
def main():
    o={"status":"START","scope":"profile-specific local adaptation; no biological response","series":{}};save(o)
    try:
        check_overlap();shape,T,crs=grid(o);a=archive();d=sensor_archive(o)["gedi"]
        rc=np.array(np.unravel_index(np.arange(np.prod(shape)),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        whole=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        for v in (a,d):
            assert np.array_equal(rc,v["rc"]) and np.allclose(lon,v["lon"],equal_nan=True) and np.allclose(lat,v["lat"],equal_nan=True)
        o["status"]="GEDI_2339_REPLAY";save(o)
        veg,vc=gedi(o,*edges(T,shape))
        assert {k:x["sha256"] for k,x in o["GEDI"]["metrics"].items()}==ENV_HASH
        assert o["GEDI"]["common_native_pixels"]==749456
        h1=d["rh98"];h2=veg[:,0];f=d["valid_fraction"];c=a["tree_cover_pct"];y=veg[:,3]
        ratio=np.divide(d["rh50"],h1,out=np.full_like(h1,np.nan),where=np.isfinite(h1)&(h1>=5))
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,u,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=u)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        land=(a["land_fraction"]>=.5)&np.isfinite(c)&(reg!="other")
        X=np.c_[abs(lat),np.log1p(h1),np.log1p(h2),veg[:,1],c,np.log1p(veg[:,2]),vc,f,ratio]
        o["features"]=["abs_lat","log1p_RH98_2294","log1p_RH98_2339","cover_2339","VCF_cover_pct","log1p_PAI","support_2339","support_2294","ratio_2294"]
        old=json.loads((ROOT/"V38_STRUCTURE_PROXY_RESULT.json").read_text())
        ref=json.loads((ROOT/"V39_PROXY_TRANSFER_RESULT.json").read_text())
        finite=np.isfinite(X).all(1)&np.isfinite(y)
        for t in (.5,.25):
            label=str(int(t*100));q=land&whole&finite&(f>=t)&(vc>=t)
            x,yy,rr,rg=X[q],y[q],rc[q],reg[q]
            assert len(x)==old["series"][label]["candidate_cells"]
            assert all(int((rg==r).sum())==old["series"][label]["support"][r]["cells"] for r in REGIONS)
            rec={"candidate_cells":len(x),"regions":{},"scores":{}};o["series"][label]=rec;admitted=[];masks={}
            o["status"]="OVERLAP_"+label;save(o)
            for r in REGIONS:
                donors={};valid=rg==r;rep={}
                for g in GRAINS:
                    donors[g],ok,rep[str(g)]=overlap(x,rr,rg,r,g);valid&=ok
                sup=support(rr[valid],rg[valid],[r])[r]
                cov=float(valid.sum()/(rg==r).sum())
                good=bool(sup["admitted"] and cov>=.5)
                rec["regions"][r]={"overlap":rep,"common_cells":int(valid.sum()),"coverage":cov,"support":sup,"admitted":good}
                if good:admitted.append(r);masks[r]=(donors,valid)
            rec["admitted"]=admitted
            assert admitted==ref["series"][label]["admitted"]
            for r in REGIONS:assert rec["regions"][r]["common_cells"]==ref["series"][label]["regions"][r]["common_cells"]
            if len(admitted)<4:
                rec["status"]="SUPPORT_STOP";save(o);continue
            rec["status"]="SCORED";o["status"]="SCORING_"+label;save(o)
            for g in GRAINS:
                by={r:score(x,yy,rr,rg,r,g,masks[r][0][g],masks[r][1]) for r in admitted}
                for r,z in by.items():
                    prior_mse=ref["series"][label]["scores"][str(g)]["regions"][r]["MSE"]
                    assert abs(z["MSE"]["C"]-prior_mse["C_V"])<1e-10 and abs(z["MSE"]["L"]-prior_mse["L_V"])<1e-10, (label,g,r,z["MSE"],prior_mse)
                m={k:np.array([z["MSE"][k] for z in by.values()]) for k in MOD}
                pairs=[("J","E"),("P","C"),("E","C"),("J","C"),("L","J"),("J","N")]
                rec["scores"][str(g)]={"regions":by,"mean_MSE":{k:float(v.mean()) for k,v in m.items()},"comparisons":{f"{a}_vs_{b}":compare(m[b],m[a]) for a,b in pairs}}
                save(o)
        p=o["series"]["50"]
        o["primary_pass"]=bool(p["status"]=="SCORED" and all(s["comparisons"]["J_vs_E"]["percent_lower_mse"]>0 and s["comparisons"]["J_vs_E"]["regions_improved"]>=4 and s["comparisons"]["J_vs_E"]["min_omit_one_mean_gain"]>0 and s["comparisons"]["J_vs_C"]["percent_lower_mse"]>0 and s["comparisons"]["J_vs_N"]["percent_lower_mse"]>0 for s in p["scores"].values()))
        o["status"]="COMPLETE";save(o)
        print("V40_RESULT="+json.dumps({k:o[k] for k in ("sensor_archive","GEDI","features","series","primary_pass")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
