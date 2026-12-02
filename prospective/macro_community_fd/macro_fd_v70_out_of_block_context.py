"""V70: cross-fitted environmental prediction of F=B+W, no species in model."""
import hashlib,json,math
from pathlib import Path
import numpy as np
import pandas as pd
import macro_fd_v69_cell_marginal_context_exposure as v69
v66,v67,v68=v69.v66,v69.v67,v69.v68
REGS=v66.REGS
DESIGNS=v66.DESIGNS
OUT=Path("v70_context_calibration");OUT.mkdir(exist_ok=True)
MODELS=["N","G","E"]
R={"status":"START","design":"7b4ba1651309eec444bb8a03879767635fda02af","scope":"held-out environmental calibration of additive fine structural exposure; no species in prediction fitting","axis_order":list(v66.AXES),"feature_order":v69.FEATURES,"limits":["Same sources and V67 short cohort, not independent replication.","Interpolation support is not the V68/V69 matching reference.","Fine GEDI variance is not navigable air volume, flight altitude, or occupancy.","A residual may reflect omitted geography, prediction error, map construction, or measurement error."]}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V70_STAGE="+R["status"],flush=True)
def sha(s):return hashlib.sha256(str(s).encode()).hexdigest()[:20]
def check(x,msg):
    if not x:raise ValueError(msg)
def std(a,b,w):
    mu=w@a;sd=np.sqrt(w@((a-mu)**2));keep=sd>1e-12
    return (a[:,keep]-mu[keep])/sd[keep],(b[:,keep]-mu[keep])/sd[keep]
def geo(a):
    return np.c_[a,a*a,np.prod(a,axis=1)] if a.shape[1]==2 else np.c_[a,a*a]
def features(rc,X,tr,te,p):
    u,v=std(rc[tr].astype(float),rc[te].astype(float),p)
    z,t=std(X[tr],X[te],p)
    g,h=geo(u),geo(v)
    return [std(g,h,p),std(np.c_[g,z,z*z],np.c_[h,t,t*t],p)]
def fit(a,b,y,p):
    mu=p@y
    beta=np.linalg.solve(a.T@(p[:,None]*a)+.1*np.eye(a.shape[1]),a.T@(p[:,None]*(y-mu)))
    err=float(np.max(abs(a.T@(p[:,None]*(a@beta+mu-y))+.1*beta))) if len(beta) else 0.
    check(err<1e-7,"ridge gradient")
    return mu+b@beta,err
def support(X,rc,tr,te):
    sd=X[tr].std(0);keep=sd>1e-12
    check(keep.any(),"all constant support features")
    z=(X[tr][:,keep][None,:,:]-X[te][:,keep][:,None,:])/sd[keep]
    rms=np.sqrt(np.mean(z*z,axis=2));mx=np.max(abs(z),axis=2)
    q=(rms<=.75+1e-12)&(mx<=2.5+1e-12)
    cnt=q.sum(1);blocks=rc[tr]//5
    nb=np.array([len(np.unique(blocks[k],axis=0)) for k in q])
    return (cnt>=5)&(nb>=2),cnt,nb,rms.min(1)
def selftest():
    rng=np.random.default_rng(20261202);a=rng.normal(size=(50,4));p=rng.random(50);p/=p.sum()
    a-=p@a;y=rng.random((50,2));b=rng.normal(size=(9,4))
    pred,err=fit(a,b,y,p)
    u=np.c_[np.ones(len(a)),a];pen=np.c_[np.zeros((4,1)),np.sqrt(.1)*np.eye(4)]
    beta=np.linalg.lstsq(np.r_[np.sqrt(p)[:,None]*u,pen],np.r_[np.sqrt(p)[:,None]*y,np.zeros((4,2))],rcond=None)[0]
    e=float(abs(np.c_[np.ones(len(b)),b]@beta-pred).max());check(e<1e-11,"independent ridge toy")
    return e
def replay(Rmap,rc,reg,eligible,V,family,genus):
    prior=json.loads((Path(__file__).parent/"V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json").read_text())
    old={};v67.evaluate(Rmap,rc,reg,eligible,V,family,genus,old)
    check(old["primary_pass"]==prior["primary_pass"]==True and old["outside_pass"]==prior["outside_pass"]==True,"V67 screens")
    errs=[]
    for d in DESIGNS:
        a=old["results"][d];b=prior["results"][d]
        for k in ("primary_short","outside_screen"):
            check(a[k]["screen"]==b[k]["screen"],"V67 screen")
            errs.append(v68.diff(a[k]["aggregate"],b[k]["aggregate"]))
        for r in REGS:
            for band in v66.BANDS:
                x=a["regions"][r][band];y=b["regions"][r][band]
                check((x["species"],x["families"],x["genera"])==(y["species"],y["families"],y["genera"]),"V67 support")
                errs.append(v68.diff(x["weighted_mean"],y["weighted_mean"]))
            x=a["outside_short"][r];y=b["outside_short"][r]
            check(x["retained_rows"]==y["retained_rows"],"V67 outside support")
            errs.append(v68.diff(x["summary"]["weighted_mean"],y["summary"]["weighted_mean"]))
    check(max(errs)<1e-10,"V67 replay")
    return {"max_relative_error":max(errs),"source_replay":old["replay"]}
def predict_region(rc,X,Y,g):
    block,inv=np.unique(rc//g,axis=0,return_inverse=True)
    pred=np.full((len(Y),3,2),np.nan);ok=np.zeros(len(Y),bool)
    cnt=np.zeros(len(Y),int);nb=cnt.copy();near=np.full(len(Y),np.nan)
    folds=[];clip=np.zeros((3,2),int);maxgrad=0.
    for k,b in enumerate(block):
        te=inv==k
        lo=b*g-1;hi=(b+1)*g
        tr=~np.all((rc>=lo)&(rc<=hi),axis=1)
        n=len(np.unique(inv[tr]))
        rec={"block":sha(tuple(b)),"train_cells":int(tr.sum()),"train_blocks":n,"test_cells":int(te.sum()),"test_supported":0}
        folds.append(rec)
        if tr.sum()<80 or n<6:continue
        check(not (tr&te).any(),"held block leakage")
        good,ct,bl,nr=support(X,rc,tr,te);cnt[te]=ct;nb[te]=bl;near[te]=nr
        rec["test_supported"]=int(good.sum())
        p=v66.weights(rc[tr],"block"+str(g))
        vals=[np.repeat((p@Y[tr])[None,:],te.sum(),axis=0)]
        for a,b in features(rc,X,tr,te,p):
            f,err=fit(a,b,Y[tr],p);maxgrad=max(maxgrad,err);vals.append(f)
        vals=np.stack(vals,axis=1);clip+=(vals<0).sum(0);pred[te]=np.maximum(vals,0);ok[te]=good
    check(np.isfinite(pred[ok]).all(),"common support")
    p=v66.weights(rc,"block"+str(g));bg=p@Y;check(np.all(bg>0),"positive bg")
    rec={"cells":len(Y),"blocks":len(block),"scored_cells":int(ok.sum()),"scored_blocks":len(np.unique(inv[ok])),"coverage_weight":float(p[ok].sum()),"coverage_cells":float(ok.mean()),"folds":folds,"clipped_prediction_counts_all_test":clip.tolist(),"max_gradient":maxgrad,"background":bg.tolist()}
    if not ok.any():return rec,pred,ok,inv,cnt,nb,near
    err=((pred[ok]-Y[ok,None,:])/bg)**2
    w=v66.weights(rc[ok],"block"+str(g));ms=np.einsum("i,ijk->jk",w,err)
    bscore=np.stack([err[inv[ok]==k].mean(0) for k in np.unique(inv[ok])])
    check(np.max(abs(bscore.mean(0)-ms))<1e-12,"score grouping")
    rng=np.random.default_rng(20261202);draw=rng.integers(0,len(bscore),size=(9999,len(bscore)))
    boot=bscore[draw].mean(1)
    rec.update(mse=ms.tolist(),gain_N_E=(ms[0]-ms[2]).tolist(),gain_G_E=(ms[1]-ms[2]).tolist(),donor_count_quantiles=np.quantile(cnt[ok],[0,.25,.5,.75,1]).tolist(),support_block_quantiles=np.quantile(nb[ok],[0,.25,.5,.75,1]).tolist())
    return rec,pred,ok,inv,cnt,nb,near,boot
def main():
    R["toy_error"]=selftest();save()
    names,Rmap,shape,crs,T=v69.read_ranges(R);check(len(names)==1141 and int((Rmap.sum(0)>0).sum())==15206,"range counts")
    raw=(Path("phylacine")/v69.META).read_bytes();check(v69.blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1","range metadata")
    meta=pd.read_csv(Path("phylacine")/v69.META)
    fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
    family=np.array([fam[n] for n in names]);genus=np.array([n.split("_")[0] for n in names])
    rc=np.array(np.unravel_index(np.arange(Rmap.shape[1]),shape)).T
    pj=v69.Transformer.from_crs(crs,4326,always_xy=True)
    lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
    la=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
    domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
    reg=np.full(len(rc),"other",dtype="U24")
    for r,(l,h,b,t) in v69.REGIONS.items():
        q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);check(np.all(reg[q]=="other"),"region overlap");reg[q]=r
    tx,ty=v69.v5.edges(T,shape)
    R["status"]="CLIMATE";save();clim,cc=v69.v5.climate(R,tx,ty);check(R["climate"]["sha256"]==v69.CLIM_HASH,"climate hash")
    old,oc,V,vc=v69.v65.gedi(R,tx,ty)
    check(R["GEDI"]["original_joint_native_pixels"]==R["GEDI"]["joint_sd_native_pixels"]==749456,"GEDI support")
    R["status"]="V65_REPLAY";save();v66.replay_v65(names,Rmap,rc,reg,lat,domain,clim,cc,old,oc,V,vc,T,R)
    eligible=(Rmap.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(V).all(1)&np.isin(reg,REGS)
    check(int(eligible.sum())==2487,"coarse frame")
    R["status"]="V67_REPLAY";save();R["V67_replay"]=replay(Rmap,rc,reg,eligible,V,family,genus)
    R["model_results"]={};cache={};cellrows=[];shortcount={}
    for g in (5,10):
        R["status"]="FIT_ENVIRONMENT_"+str(g);save()
        out={};boots=[]
        for r in REGS:
            ids=np.flatnonzero(eligible&(reg==r));coords=rc[ids];Y=V[ids,4:6]+V[ids,6:8]
            X=np.c_[clim[ids],np.log1p(V[ids,0]),V[ids,1],np.log1p(V[ids,2]),V[ids,3],V[ids,8:10],cc[ids],vc[ids]]
            check(X.shape[1]==14 and np.isfinite(X).all() and np.isfinite(Y).all() and np.all(Y>=0),"features")
            short=[]
            for s in range(len(Rmap)):
                ix=np.flatnonzero(Rmap[s,ids])
                if 5<=len(ix)<=31 and len(np.unique(coords[ix]//5,axis=0))>=3 and len(np.unique(coords[ix]//10,axis=0))>=2:short.append((s,ix))
            shortcount[r]=len(short)
            ret=predict_region(coords,X,Y,g)
            rec,pred,ok,inv,cnt,nb,near=ret[:7]
            if len(ret)==8:boots.append(ret[7])
            out[r]=rec;cache[g,r]=(coords,Y,pred,ok,short)
            for i in np.flatnonzero(ok):
                row={"grain":g,"region":r,"cell":sha((r,int(i))),"block":sha((r,int(inv[i]))),"matched_train_cells":int(cnt[i]),"matched_train_blocks5":int(nb[i]),"nearest_training_RMS":float(near[i])}
                for a,name in enumerate(v66.AXES):
                    bg=rec["background"][a];row["observed_"+name]=float(Y[i,a]/bg)
                    for k,m in enumerate(MODELS):row[m+"_"+name]=float(pred[i,k,a]/bg)
                cellrows.append(row)
            print("V70_REGION",g,r,rec["scored_cells"],rec["coverage_weight"],rec.get("mse"),flush=True)
        check(list(shortcount.values())==[43,41,40,35],"short roster")
        a={"regions":out,"support_pass":all(x["coverage_weight"]>=.7 for x in out.values()),"screen":False}
        if all("mse" in x for x in out.values()):
            ms=np.stack([np.array(out[r]["mse"]) for r in REGS]);m=ms.mean(0)
            posN=((ms[:,0]-ms[:,2])>0).sum(0);posG=((ms[:,1]-ms[:,2])>0).sum(0)
            a.update(mean_mse=m.tolist(),gain_N_E=(m[0]-m[2]).tolist(),gain_G_E=(m[1]-m[2]).tolist(),positive_regions_N_E=posN.tolist(),positive_regions_G_E=posG.tolist())
            boot=np.mean(boots,axis=0);a["conditional_block_reference_95"]={k:np.quantile(boot[:,j]-boot[:,2],[.025,.975],axis=0).T.tolist() for j,k in [(0,"N_E"),(1,"G_E")]}
            a["screen"]=bool(a["support_pass"] and np.all(m[0]>m[2]) and np.all(m[1]>m[2]) and np.all(posN>=3) and np.all(posG>=3))
        R["model_results"][str(g)]=a;save()
    pd.DataFrame(cellrows).to_csv(OUT/"held_cell_scores.csv",index=False)
    R["model_pass"]=all(x["screen"] for x in R["model_results"].values())
    R["short_roster"]=shortcount;R["range_residual_status"]="MODEL_GATE_STOP";R["range_residual_pass"]=False
    if R["model_pass"]:
        R["status"]="RANGE_RESIDUAL";save()
        rows=[];results={}
        for g in (5,10):
            results[str(g)]={}
            for d in DESIGNS:
                sums={};rr=[]
                for r in REGS:
                    coords,Y,pred,ok,short=cache[g,r]
                    p=v66.weights(coords,d);bg=p@Y
                    p0=p[ok]/p[ok].sum()
                    center=p0@(Y[ok]-pred[ok,2])
                    z=[]
                    for s,ix in short:
                        q=v66.weights(coords[ix],d);keep=ok[ix];mass=q[keep].sum()
                        if mass<.8-1e-12:continue
                        k=ix[keep];w=q[keep]/mass
                        obs=w@Y[k];predicted=w@pred[k,2]
                        res=(obs-predicted-center)/bg
                        row={"grain":g,"weight":d,"region":r,"species":names[s],"family":family[s],"genus":genus[s],"retained_mass":float(mass),"height_residual":float(res[0]),"pavd_residual":float(res[1])}
                        rows.append(row);z.append({**row,"value":res})
                    if z:
                        wt=v68.taxweights(z);mu=wt@np.stack([x["value"] for x in z])
                        sums[r]={"species":len(z),"families":len({x["family"] for x in z}),"mean":mu.tolist(),"mean_mass":float(wt@np.array([x["retained_mass"] for x in z]))}
                        rr.append(mu)
                    else:sums[r]={"species":0,"families":0}
                gate=all(x["species"]>=20 and x["families"]>=5 for x in sums.values())
                rec={"regions":sums,"support_pass":gate,"screen":False}
                if len(rr)==4:
                    x=np.stack(rr);mu=x.mean(0);loo=np.stack([np.delete(x,i,axis=0).mean(0) for i in range(4)])
                    rec.update(mean=mu.tolist(),positive_regions=(x>0).sum(0).tolist(),omit_region=dict(zip(REGS,loo.tolist())),screen=bool(gate and np.all((x>0).sum(0)>=3) and np.all(mu>0) and np.all(loo>0)))
                results[str(g)][d]=rec
        R["range_results"]=results
        R["range_residual_pass"]=all(x["screen"] for z in results.values() for x in z.values())
        R["range_residual_status"]="SCORED" if all(x["support_pass"] for z in results.values() for x in z.values()) else "RANGE_SUPPORT_STOP"
        pd.DataFrame(rows).to_csv(OUT/"range_residuals.csv",index=False)
    R["status"]="COMPLETE";save()
    compact={k:R[k] for k in ["status","toy_error","V67_replay","short_roster","model_pass","range_residual_status","range_residual_pass"]}
    compact["model_results"]={g:{**{k:v for k,v in a.items() if k!="regions"},"regions":{r:{k:v for k,v in z.items() if k!="folds"} for r,z in a["regions"].items()}} for g,a in R["model_results"].items()}
    if "range_results" in R:compact["range_results"]=R["range_results"]
    print("V70_RESULT="+json.dumps(compact,allow_nan=False),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:160] if isinstance(e,(ValueError,AssertionError)) else None);save();raise
