"""V41: nested environmental cross-fitting and biological prediction."""
import json,sys,math
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT),str(ROOT/"v32_latitude")]
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import REGIONS,META,blob
from macro_fd_v37_sensor_stratum import sensor_archive,prior,support
from macro_fd_v40_profile_adaptation import overlap,score as replay_env
from macro_fd_v33a_cover import archive
from macro_fd_v33_environment_gradient import grid
from macro_fd_v5_structure import gedi,edges,check_overlap
from macro_fd_v16_batamp_structure import ENV_HASH
from latitude_control import balanced_weights,native_block_folds,compare
OUT=Path("v41_crossfit_ecological.json")
GRAINS=(5,10)
MOD=("N","H","R","E","J","M")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V41_STAGE="+o["status"],flush=True)
def block_ids(rc,g):
    return np.unique(rc//g,axis=0,return_inverse=True)[1]
def bio_support(rc,eligible,g):
    f=native_block_folds(rc,g);b=block_ids(rc,g)
    folds=[{"cells":int((eligible&(f==k)).sum()),"blocks":len(set(b[eligible&(f==k)]))} for k in range(5)]
    n=int(eligible.sum());nb=len(set(b[eligible]))
    return {"cells":n,"blocks":nb,"folds":folds,"admitted":bool(n>=100 and nb>=10 and all(a["cells"]>=10 and a["blocks"]>=2 for a in folds))}
def correction(X,res,reg,b,raw,tr,te):
    assert tr.any() and te.any() and not set(b[tr])&set(b[te])
    w=balanced_weights(reg[tr],b[tr])
    return np.column_stack([np.clip(raw[te]+prior.ridge(X[:,:n],res[:,None],tr,te,w,.1,False).ravel(),0,1) for n in (X.shape[1]-1,X.shape[1])])
def calibrated(X,y,rc,reg,donor,target,g):
    b=block_ids(rc,g)
    assert not set(b[donor])&set(b[target]) and not set(reg[donor])&set(reg[target])
    w=balanced_weights(reg[donor],b[donor])
    raw=prior.ridge(X,y[:,None],donor,target,w,.1,False).ravel()
    xt=X[target];yt=y[target];rr=rc[target];rg=reg[target];bt=b[target]
    residual=yt-raw
    f=native_block_folds(rr,g)
    out=[];sizes=[]
    for k in range(5):
        train=f!=k;test=~train
        a=np.full((len(xt),2),np.nan)
        a[test]=correction(xt,residual,rg,bt,raw,train,test)
        z=[]
        for j in range(5):
            if j==k:continue
            itr=train&(f!=j);ite=f==j
            assert not np.any(itr&test) and not set(bt[itr])&set(bt[test])
            a[ite]=correction(xt,residual,rg,bt,raw,itr,ite)
            z.append({"inner_holdout":j,"fit_cells":int(itr.sum()),"feature_cells":int(ite.sum())})
        assert np.isfinite(a).all() and np.all((a>=0)&(a<=1))
        out.append(a)
        sizes.append({"outer_holdout":k,"fit_cells":int(train.sum()),"held_cells":int(test.sum()),"inner":z})
    return out,sizes
def score_bio(X,y,measured,rc,reg,g,eligible,cal,project):
    assert X.shape[1]==18
    f=native_block_folds(rc,g)[eligible];b=block_ids(rc,g)[eligible]
    x=X[eligible];yy=y[eligible];me=measured[eligible];rg=reg[eligible]
    assert np.isfinite(x).all() and np.isfinite(yy).all()
    loss=np.full((len(yy),len(MOD)),np.nan);folds=[]
    for k in range(5):
        te=f==k;tr=~te
        assert not set(b[tr])&set(b[te])
        w=balanced_weights(rg[tr],b[tr]);wt=balanced_weights(rg[te],b[te])
        p=[np.broadcast_to(w@yy[tr],yy[te].shape)]
        a=cal[k][eligible]
        features=(x[:,:-1],x,np.c_[x,a[:,0]],np.c_[x,a[:,1]],np.c_[x,me])
        assert [z.shape[1] for z in features]==[17,18,19,19,19]
        for z in features:p.append(prior.ridge(z,yy,tr,te,w,.1,project))
        for i,z in enumerate(p):loss[te,i]=((z-yy[te])**2).sum(1)
        fold=wt@loss[te];folds.append({"fold":k,"cells":int(te.sum()),"MSE":dict(zip(MOD,fold.tolist()))})
    assert np.isfinite(loss).all()
    means=balanced_weights(rg,b)@loss
    bs=[loss[b==k].mean(0) for k in np.unique(b)]
    assert np.allclose(np.mean(bs,axis=0),means)
    return {"cells":len(yy),"MSE":dict(zip(MOD,means.tolist())),"folds":folds,"block_scores":[dict(zip(MOD,z.tolist())) for z in bs]}
def summarize(by):
    m={k:np.array([z["MSE"][k] for z in by.values()]) for k in MOD}
    pairs=[("J","E"),("J","R"),("J","N"),("E","R"),("R","H"),("M","R"),("J","M")]
    comp={f"{k}_vs_{j}":compare(m[j],m[k]) for k,j in pairs}
    def passed(c):
        return c["percent_lower_mse"]>0 and c["regions_improved"]>=math.ceil(len(by)*2/3) and c["min_omit_one_mean_gain"]>0
    return {"MSE":{k:float(x.mean()) for k,x in m.items()},"regions":by,"comparisons":comp,"pass":bool(passed(comp["J_vs_E"]) and passed(comp["J_vs_R"]) and comp["J_vs_N"]["percent_lower_mse"]>0)}
def main():
    o={"status":"START","scope":"nested cross-fit calibration, potential mapped assemblage stratum composition; no altitude/occupancy inference","series":{}};save(o)
    try:
        check_overlap();shape,T,crs=grid(o);a=archive();d=sensor_archive(o)["gedi"]
        rc=np.array(np.unravel_index(np.arange(np.prod(shape)),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        whole=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        for z in (a,d):
            assert np.array_equal(rc,z["rc"]) and np.allclose(lon,z["lon"],equal_nan=True) and np.allclose(lat,z["lat"],equal_nan=True)
        o["status"]="GEDI_2339_REPLAY";save(o)
        veg,vc=gedi(o,*edges(T,shape))
        assert {k:x["sha256"] for k,x in o["GEDI"]["metrics"].items()}==ENV_HASH and o["GEDI"]["common_native_pixels"]==749456
        h1=d["rh98"];h2=veg[:,0];f=d["valid_fraction"];c=a["tree_cover_pct"];y=veg[:,3]
        ratio=np.divide(d["rh50"],h1,out=np.full_like(h1,np.nan),where=np.isfinite(h1)&(h1>=5))
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,u,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=u)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        land=(a["land_fraction"]>=.5)&np.isfinite(c)&(reg!="other")
        X=np.c_[abs(lat),np.log1p(h1),np.log1p(h2),veg[:,1],c,np.log1p(veg[:,2]),vc,f,ratio]
        ref39=json.loads((ROOT/"V39_PROXY_TRANSFER_RESULT.json").read_text())
        ref40=json.loads((ROOT/"V40_PROFILE_ADAPTATION_RESULT.json").read_text())
        finite=np.isfinite(X).all(1)&np.isfinite(y)
        # Environmental replay and common support frozen before ecological fits.
        prepared={}
        for t in (.5,.25):
            label=str(int(t*100));q=land&whole&finite&(f>=t)&(vc>=t)
            x,yy,rr,rg=X[q],y[q],rc[q],reg[q]
            assert len(x)==ref39["series"][label]["candidate_cells"]
            rec={"environment_candidates":len(x),"regions":{},"replay_max_error":0.}
            o["series"][label]=rec;prepared[label]=(q,{})
            o["status"]="ENVIRONMENT_REPLAY_"+label;save(o)
            for r in REGIONS:
                donors={};valid=rg==r;rp={}
                for g in GRAINS:
                    donors[g],ok,rp[str(g)]=overlap(x,rr,rg,r,g);valid&=ok
                old=ref39["series"][label]["regions"][r]
                assert int(valid.sum())==old["common_cells"] and int((rg==r).sum())==old["overlap"]["5"]["target_cells"]
                for g in GRAINS:
                    assert rp[str(g)]["donor_cells"]==old["overlap"][str(g)]["donor_cells"] and rp[str(g)]["eligible"]==old["overlap"][str(g)]["eligible"]
                    z=replay_env(x,yy,rr,rg,r,g,donors[g],valid)
                    m=ref40["series"][label]["scores"][str(g)]["regions"][r]["MSE"]
                    err=max(abs(z["MSE"][k]-m[k]) for k in ("C","E","J","L"))
                    assert err<1e-10,(r,g,err)
                    rec["replay_max_error"]=max(rec["replay_max_error"],err)
                rec["regions"][r]={"environment_cells":int(valid.sum())}
                prepared[label][1][r]=(donors,valid)
            save(o)
        o["status"]="BIOLOGICAL_REPLAY";save(o)
        names,R,sh,cr,T2=v.read_ranges(o);assert len(names)==1141 and sh==shape and T2==T and cr==crs
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index();assert len(tab)==1034
        clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META);fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        rows=R[[names.index(n) for n in tab.index]];full=R.sum(0);cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
        sub=tab[tab.dphy_invertebrate>=1.];M=rows[tab.dphy_invertebrate>=1.];cnt=M.sum(0)
        base=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(c)&np.isfinite(clim).all(1)&(cov>=.8)&(cnt>=5)
        assert len(sub)==682 and base.sum()==7464
        S=np.eye(4)[[v.STRATA.index(s) for s in sub.stratum]]
        F=np.array([fam[n] for n in sub.index]);_,fg=np.unique(F,return_inverse=True)
        fm=np.zeros((fg.max()+1,4));np.add.at(fm,fg,S);fm/=np.bincount(fg)[:,None]
        p=M[:,base].T.astype(float);p/=p.sum(1)[:,None]
        Y=np.full((len(rc),4),np.nan);res=Y.copy();Y[base]=p@S;res[base]=Y[base]-p@fm[fg]
        assert np.allclose(Y[base].sum(1),1) and np.allclose(res[base].sum(1),0,atol=1e-12)
        o["biological_replay"]={"species":682,"cells":7464,"families":int(fg.max()+1),"strata":list(v.STRATA)}
        bioX=np.c_[X[:,:-1],lat,np.sin(np.radians(lon)),np.cos(np.radians(lon)),clim,X[:,-1]]
        assert bioX.shape[1]==18
        for label,(q,masks) in prepared.items():
            rec=o["series"][label];eligible_regions=[];x,yy,rr,rg=X[q],y[q],rc[q],reg[q];bio=base[q]
            o["status"]="BIOLOGICAL_SUPPORT_"+label;save(o)
            for r,(donors,valid) in masks.items():
                ok=bio[valid];sup={str(g):bio_support(rr[valid],ok,g) for g in GRAINS}
                good=all(z["admitted"] for z in sup.values())
                rec["regions"][r].update(biological_cells=int(ok.sum()),support=sup,admitted=good)
                if good:eligible_regions.append(r)
            rec["admitted"]=eligible_regions
            rec["scored_cells"]=sum(rec["regions"][r]["biological_cells"] for r in eligible_regions)
            if len(eligible_regions)<4:rec["status"]="SUPPORT_STOP";save(o);continue
            rec["status"]="SCORED";rec["composition"]={};rec["family_residual"]={};rec["crossfit_sizes"]={}
            for g in GRAINS:
                o["status"]="BIOLOGICAL_SCORING_"+label+"_"+str(g);save(o)
                by={"composition":{},"family_residual":{}};rec["crossfit_sizes"][str(g)]={}
                for r in eligible_regions:
                    donors,valid=masks[r];ok=bio[valid]
                    cal,sizes=calibrated(x,yy,rr,rg,donors[g],valid,g)
                    rec["crossfit_sizes"][str(g)][r]=sizes
                    for name,outcome,proj in (("composition",Y,True),("family_residual",res,False)):
                        by[name][r]=score_bio(bioX[q][valid],outcome[q][valid],yy[valid],rr[valid],rg[valid],g,ok,cal,proj)
                for name in by:rec[name][str(g)]=summarize(by[name])
                save(o)
            for name in ("composition","family_residual"):rec[name+"_pass"]=all(z["pass"] for z in rec[name].values())
            save(o)
        p=o["series"]["50"];o["primary_pass"]=p.get("composition_pass",False);o["family_residual_pass"]=p.get("family_residual_pass",False)
        o["status"]="COMPLETE";save(o)
        # Full folds and blocks retained in artifact. Compact log for review.
        s={}
        for label,rec in o["series"].items():
            s[label]={k:rec[k] for k in ("status","environment_candidates","replay_max_error","regions","admitted","scored_cells")}
            for name in ("composition","family_residual"):
                if name in rec:
                    s[label][name]={g:{"MSE":z["MSE"],"comparisons":z["comparisons"],"pass":z["pass"],"regions":{r:a["MSE"] for r,a in z["regions"].items()}} for g,z in rec[name].items()}
        print("V41_RESULT="+json.dumps({"sensor_archive":o["sensor_archive"],"biological_replay":o["biological_replay"],"series":s,"primary_pass":o["primary_pass"],"family_residual_pass":o["family_residual_pass"]},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
