"""V52: deterministic injection into the frozen V37 composition design, not a biological fit."""
import hashlib,io,json,os,sys,zipfile,math,importlib.util
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
ROOT=Path(__file__).resolve().parent
sys.path[:0]=[str(ROOT),str(ROOT/"v32_latitude")]
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import REGIONS,META,blob
from macro_fd_v33a_cover import archive
from latitude_control import balanced_weights,native_block_folds,compare
spec=importlib.util.spec_from_file_location("insect_strata_gedi_prior",ROOT/"insect_strata_gedi/run.py")
prior=importlib.util.module_from_spec(spec);spec.loader.exec_module(prior)
OUT=Path("v52_structure_signal_injection.json")
GRAINS=(5,10)
MODELS=("N","B","H","V")
NORTH=("Europe","North_America","East_Asia")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V52_STAGE="+o["status"],flush=True)
def sensor_archive(o):
    url="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15317996052/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status();buf=bytearray()
        for x in r.iter_content(65536):
            buf.extend(x);assert len(buf)<10*1024**2
    digest=hashlib.sha256(buf).hexdigest()
    assert digest=="5dbfc083fc070c68ea08615d0985f6e5d9b6f5cbffd36d0589630ca070d7377b"
    data={};o["sensor_archive"]={"artifact":15317996052,"sha256":digest,"members":{}}
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        assert sum(i.file_size for i in z.infolist())<30*1024**2 and z.testzip() is None
        for s in ("gedi","icesat"):
            name="v36_"+s+"_cells.npz";f=[i for i in z.infolist() if Path(i.filename).name==name];assert len(f)==1
            raw=z.read(f[0]);o["sensor_archive"]["members"][name]=hashlib.sha256(raw).hexdigest()
            with np.load(io.BytesIO(raw),allow_pickle=False) as a:data[s]={k:a[k] for k in a.files}
    assert (data["gedi"]["valid_fraction"]>=.5).sum()==4515 and (data["icesat"]["valid_fraction"]>=.5).sum()==20
    return data
def support(rc,reg,regions):
    out={}
    for r in regions:
        q=reg==r;rec={"cells":int(q.sum()),"grains":{}}
        for g in GRAINS:
            rr=rc[q];f=native_block_folds(rr,g)
            b=np.unique(rr//g,axis=0,return_inverse=True)[1]
            folds=[{"cells":int((f==k).sum()),"blocks":len(set(b[f==k]))} for k in range(5)]
            rec["grains"][str(g)]={"blocks":len(set(b)),"folds":folds,"admitted":bool(len(rr)>=100 and len(set(b))>=10 and all(t["cells"]>=10 and t["blocks"]>=2 for t in folds))}
        rec["admitted"]=all(z["admitted"] for z in rec["grains"].values());out[r]=rec
    return out
def score(X,Y,rc,reg,admitted,g,project):
    by={};foldout={};blockout={}
    for r in admitted:
        q=reg==r;x=X[q];y=Y[q];rr=rc[q];rg=reg[q]
        b=np.unique(rr//g,axis=0,return_inverse=True)[1]
        f=native_block_folds(rr,g);sc=np.full((len(y),4),np.nan);folds=[]
        for k in range(5):
            te=f==k;tr=~te;assert not set(b[tr])&set(b[te])
            w=balanced_weights(rg[tr],b[tr]);wt=balanced_weights(rg[te],b[te])
            ps=[np.broadcast_to(w@y[tr],y[te].shape)]
            ps.extend(prior.ridge(x[:,:n],y,tr,te,w,.1,project) for n in (10,13,14))
            for i,p in enumerate(ps):sc[te,i]=((p-y[te])**2).sum(1)
            foldmean=wt@sc[te]
            folds.append({"fold":k,"cells":int(te.sum()),"V_H":float(foldmean[2]-foldmean[3]),"V_N":float(foldmean[0]-foldmean[3])})
        assert np.isfinite(sc).all()
        a=balanced_weights(rg,b)@sc
        by[r]=dict(zip(MODELS,a.tolist()));foldout[r]=folds
        vals=[float((sc[b==k,2]-sc[b==k,3]).mean()) for k in np.unique(b)]
        blockout[r]={"blocks":len(vals),"positive":sum(x>0 for x in vals),"V_H":vals}
        assert np.isclose(np.mean(vals),a[2]-a[3])
    m={k:np.array([z[k] for z in by.values()]) for k in MODELS}
    comparisons={f"{k}_vs_{j}":compare(m[j],m[k]) for k,j in (("H","B"),("V","H"),("V","N"))}
    s=comparisons["V_vs_H"]
    ok=bool(s["percent_lower_mse"]>0 and comparisons["V_vs_N"]["percent_lower_mse"]>0 and s["regions_improved"]>=math.ceil(len(admitted)*2/3) and s["min_omit_one_mean_gain"]>0)
    return {"MSE":{k:float(z.mean()) for k,z in m.items()},"regions":by,"folds":foldout,"blocks":blockout,"comparisons":comparisons,"pass":ok}
def main():
    o={"status":"START","scope":"synthetic sensitivity only; observed V37 results unchanged","series":{},"original_sdm_admitted":False};save(o)
    try:
        sources=sensor_archive(o);a=archive()
        names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index();assert len(tab)==1034
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        whole=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        for d in [a,*sources.values()]:
            assert np.array_equal(rc,d["rc"]) and np.allclose(lon,d["lon"],equal_nan=True) and np.allclose(lat,d["lat"],equal_nan=True)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META);fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        rows=R[[names.index(n) for n in tab.index]];full=R.sum(0);cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
        sub=tab[tab.dphy_invertebrate>=1.];M=rows[tab.dphy_invertebrate>=1.];cnt=M.sum(0)
        base=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)&(cov>=.8)&(cnt>=5)
        assert len(sub)==682 and base.sum()==7464
        S=np.eye(4)[[v.STRATA.index(s) for s in sub.stratum]]
        F=np.array([fam[n] for n in sub.index]);_,g=np.unique(F,return_inverse=True)
        fm=np.zeros((g.max()+1,4));np.add.at(fm,g,S);fm/=np.bincount(g)[:,None]
        p=M[:,base].T.astype(float);p/=p.sum(1)[:,None]
        Y=p@S;res=Y-p@fm[g]
        assert np.allclose(Y.sum(1),1) and np.allclose(res.sum(1),0,atol=1e-12)
        o["replay"]={"species":682,"cells":7464,"families":int(g.max()+1),"stratum_order":list(v.STRATA)}
        o["status"]="REPLAY_V37";save(o)
        assert list(v.STRATA)==["A","Ar","G","S"]
        d=sources["gedi"];h=d["rh98"];m=d["rh50"];f=d["valid_fraction"]
        ratio=np.divide(m,h,out=np.full_like(h,np.nan),where=np.isfinite(h)&(h>=5))
        env=np.c_[lat,abs(lat),np.sin(np.radians(lon)),np.cos(np.radians(lon)),clim,a["tree_cover_pct"],np.log1p(h),f,ratio]
        assert env.shape[1]==14
        q=base&whole&np.isin(reg,list(REGIONS))&(f>=.5)&np.isfinite(env).all(1)
        rr=rc[q];rg=reg[q];X=env[q];yy=Y[q[base]]
        sup=support(rr,rg,list(REGIONS));admitted=[r for r in REGIONS if sup[r]["admitted"]]
        ref=json.loads((ROOT/"V37_SENSOR_STRATUM_RESULT.json").read_text())["series"]["gedi_50"]
        assert int(q.sum())==ref["cells"]==3773
        assert admitted==ref["admitted"] and len(admitted)==5
        o["support"]={"candidate_cells":int(q.sum()),"admitted":admitted,"regions":sup}
        err=[]
        for g in GRAINS:
            a0=score(X,yy,rr,rg,admitted,g,True)
            b0=ref["Y"][str(g)]
            assert a0["pass"]==b0["pass"]
            for k in MODELS:err.append(abs(a0["MSE"][k]-b0["MSE"][k]))
            for r in admitted:
                for k in MODELS:err.append(abs(a0["regions"][r][k]-b0["regions"][r][k]))
            o["series"].setdefault("original",{})[str(g)]=compact(a0)
        assert max(err)<1e-10,max(err)
        o["max_original_replay_error"]=max(err)
        keep=np.isin(rg,admitted)
        X=X[keep];yy=yy[keep];rr=rr[keep];rg=rg[keep]
        assert np.allclose(yy.sum(1),1) and (yy>=0).all()
        z=np.empty(len(X));o["injection_axis"]={}
        for r in admitted:
            k=rg==r;x=X[k,:13];y=X[k,13];b=np.unique(rr[k]//5,axis=0,return_inverse=True)[1]
            w=balanced_weights(rg[k],b)
            mu=w@x;sd=np.sqrt(w@((x-mu)**2));sd[sd<1e-12]=1.
            t=(x-mu)/sd;A=np.c_[np.ones(len(t)),t,t*t]
            coef,_,rank,_=np.linalg.lstsq(A*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)
            residual=y-A@coef;residual-=w@residual
            s=float(np.sqrt(w@(residual**2)));assert s>1e-10
            z[k]=residual/s
            assert abs(w@z[k])<1e-10 and abs(w@(z[k]**2)-1)<1e-10
            o["injection_axis"][r]={"cells":int(k.sum()),"residual_SD":s,"rank":int(rank),"max_abs_standardized_residual":float(np.max(abs(z[k])))}
        o["support"]["scored_cells"]=len(X)
        o["status"]="INJECTION";save(o)
        for label,d0 in (("A_vs_S",np.array([1.,0,0,-1.])),("Ar_vs_G",np.array([0.,1.,-1.,0]))):
            for sign in (-1,1):
                group=label+("_positive" if sign==1 else "_negative")
                o["series"][group]={}
                first=None
                for beta in (.125,.25,.5,1.,2.):
                    shift=beta*z[:,None]*d0[None,:]*sign
                    # Subtract the largest shift among categories with nonzero probability.
                    shift-=np.max(np.where(yy>0,shift,-np.inf),axis=1)[:,None]
                    # Never exponentiate large shifts in absent categories.
                    altered=yy*np.exp(np.where(yy>0,shift,0.))
                    altered/=altered.sum(1)[:,None]
                    assert np.isfinite(altered).all() and np.allclose(altered.sum(1),1)
                    assert np.array_equal(altered==0,yy==0)
                    tv=.5*np.abs(altered-yy).sum(1)
                    eligible=(yy[:,d0!=0]>0).all(1)
                    rec={"beta":beta,"grains":{}}
                    for g in GRAINS:
                        a1=score(X,altered,rr,rg,admitted,g,True)
                        b=np.unique(rr//g,axis=0,return_inverse=True)[1]
                        w=balanced_weights(rg,b)
                        rec["grains"][str(g)]={**compact(a1),"mean_total_variation":float(w@tv),
                            "both_categories_weight_fraction":float(w@eligible),
                            "region_total_variation":{r:float(balanced_weights(rg[rg==r],b[rg==r])@tv[rg==r]) for r in admitted}}
                    rec["joint_pass"]=all(a["pass"] for a in rec["grains"].values())
                    if rec["joint_pass"] and first is None:first={"beta":beta,"mean_total_variation":{g:a["mean_total_variation"] for g,a in rec["grains"].items()}}
                    o["series"][group][str(beta)]=rec;save(o)
                o.setdefault("first_tested_pass",{})[group]=first
        o["status"]="COMPLETE";save(o)
        print("V52_RESULT="+json.dumps({k:o[k] for k in ("status","scope","support","max_original_replay_error","injection_axis","series","first_tested_pass","original_sdm_admitted")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
def compact(a):
    return {k:a[k] for k in ("MSE","comparisons","pass","regions")}
if __name__=="__main__":main()
