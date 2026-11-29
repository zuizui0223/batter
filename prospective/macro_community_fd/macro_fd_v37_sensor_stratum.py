"""V37: within-sensor blocked prediction; no ecological fit on stitched series."""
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
OUT=Path("v37_sensor_stratum.json")
GRAINS=(5,10)
MODELS=("N","B","H","V")
NORTH=("Europe","North_America","East_Asia")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V37_STAGE="+o["status"],flush=True)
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
    o={"status":"START","scope":"relative return-height proxy, potential assemblage composition, not measured flight altitude","series":{}};save(o)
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
        o["status"]="SCORING";save(o)
        for s,d in sources.items():
            h=d["rh98"];m=d["rh50"];f=d["valid_fraction"]
            ratio=np.divide(m,h,out=np.full_like(h,np.nan),where=np.isfinite(h)&(h>=5))
            assert np.all((ratio[np.isfinite(ratio)]>=0)&(ratio[np.isfinite(ratio)]<=1+1e-8))
            env=np.c_[lat,abs(lat),np.sin(np.radians(lon)),np.cos(np.radians(lon)),clim,a["tree_cover_pct"],np.log1p(h),f,ratio]
            assert env.shape[1]==14
            regions=list(REGIONS) if s=="gedi" else list(NORTH)
            for threshold in (.5,.25):
                tag=s+"_"+str(int(threshold*100))
                q=base&(whole if s=="gedi" else (lat>=51))&np.isin(reg,regions)&(f>=threshold)&np.isfinite(env).all(1)
                rr=rc[q];rg=reg[q];X=env[q];yy=Y[q[base]];rrr=res[q[base]]
                sup=support(rr,rg,regions);admitted=[r for r in regions if sup[r]["admitted"]]
                rec={"cells":int(q.sum()),"support":sup,"admitted":admitted,"minimum_regions":4 if s=="gedi" else 3}
                o["series"][tag]=rec
                if len(admitted)<rec["minimum_regions"]:
                    rec["status"]="SUPPORT_STOP";save(o);continue
                rec["status"]="SCORED"
                for label,ys,proj in [("Y",yy,True),("family_residual",rrr,False)]:
                    rec[label]={str(gr):score(X,ys,rr,rg,admitted,gr,proj) for gr in GRAINS}
                    rec[label+"_pass"]=all(z["pass"] for z in rec[label].values())
                save(o)
        o["primary_pass"]=o["series"]["gedi_50"].get("Y_pass",False)
        o["family_residual_pass"]=o["series"]["gedi_50"].get("family_residual_pass",False)
        o["status"]="COMPLETE";save(o)
        print("V37_RESULT="+json.dumps({k:o[k] for k in ("sensor_archive","replay","series","primary_pass","family_residual_pass")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
