"""V33a exploratory cover-only common-support and zero-shot transfer."""
import hashlib,io,json,os,sys,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from pyproj import Transformer
from scipy.optimize import minimize
from scipy.special import expit
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import META,REGIONS,blob
from macro_fd_v33_environment_gradient import stats
OUT=Path("v33a_cover_result.json")
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V33A_STAGE="+o["status"],flush=True)
def archive():
    url="https://api.github.com/repos/zuizui0223/batter/actions/artifacts/15311103838/zip"
    with requests.get(url,headers={"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"},stream=True,timeout=(20,90)) as r:
        r.raise_for_status();buf=bytearray()
        for chunk in r.iter_content(1024**2):
            buf.extend(chunk);assert len(buf)<5*1024**2
    assert hashlib.sha256(buf).hexdigest()=="105034012e1037733a4c211af34f09e1c670752c6d376e4ae422c0bc3e5491e3"
    with zipfile.ZipFile(io.BytesIO(buf)) as z:
        f=[i for i in z.infolist() if Path(i.filename).name=="v33_environment_cells.npz"]
        assert len(f)==1 and f[0].file_size<10*1024**2
        b=z.read(f[0])
    with np.load(io.BytesIO(b),allow_pickle=False) as a:
        return {k:a[k] for k in a.files}
def weighted_fit(X,y,train,test,w):
    x=X[train];xt=X[test];mu=w@x;sd=np.sqrt(w@((x-mu)**2));sd[sd<1e-12]=1
    z=np.c_[np.ones(len(x)),(x-mu)/sd];zt=np.c_[np.ones(len(xt)),(xt-mu)/sd]
    pen=np.r_[0.,np.repeat(.1,x.shape[1])]
    def objective(b):
        eta=z@b;loss=w@(np.logaddexp(0,eta)-y[train]*eta)+.5*np.sum(pen*b*b)
        return loss,z.T@(w*(expit(eta)-y[train]))+pen*b
    sol=minimize(objective,np.zeros(z.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-8,"maxiter":500})
    assert sol.success and np.linalg.norm(objective(sol.x)[1],ord=np.inf)<1e-5
    return np.clip(expit(zt@sol.x),1e-9,1-1e-9)
def transfer(X,y,reg,rc,lat):
    out={}
    models={"L":[0],"C":list(range(1,7)),"S":[7],"LC":list(range(7)),"LCS":list(range(8))}
    for g in (5,10):
        b=v.block_ids(rc//g);by={}
        for r in REGIONS:
            te=reg==r;tr=(~te)&~np.isin(b,b[te]);nblocks=len(set(b[te]))
            if te.sum()<100 or nblocks<10 or len(set(reg[tr]))!=5:
                by[r]={"status":"SUPPORT_STOP","cells":int(te.sum()),"blocks":nblocks};continue
            wt=v.weights(reg,b,te)[te];w=v.weights(reg,b,tr)[tr];row={}
            for k,j in models.items():
                p=weighted_fit(X[:,j],y,tr,te,w)
                row[k]={"MSE":float(wt@((p-y[te])**2)),"cross_entropy":float(wt@(-y[te]*np.log(p)-(1-y[te])*np.log1p(-p))),"predicted_slope":stats(abs(lat[te])/10,100*p,rc[te],g,20261129+g)["slope_per_10deg"],"outside_donor_marginal_range_fraction":float(np.mean(np.any((X[te][:,j]<X[tr][:,j].min(0))|(X[te][:,j]>X[tr][:,j].max(0)),axis=1)))}
            row["observed_slope"]=stats(abs(lat[te])/10,100*y[te],rc[te],g,20261129+g)["slope_per_10deg"]
            by[r]=row
        out[str(g)]={"regions":by}
        if all("LCS" in row for row in by.values()):
            out[str(g)]["mean_scores"]={k:{m:float(np.mean([row[k][m] for row in by.values()])) for m in ("MSE","cross_entropy")} for k in models}
    return out
def main():
    o={"status":"START","scope":"exploratory cover only, potential range composition, not full V33"};save(o)
    try:
        a=archive();o["status"]="RANGE_REPLAY";save(o)
        names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index()
        matched=tab.loc[tab.index.intersection(w.index)]
        assert len(tab)==1034 and len(matched)==234
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        assert np.array_equal(rc,a["rc"]) and np.allclose(lon,a["lon"],equal_nan=True) and np.allclose(lat,a["lat"],equal_nan=True)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META);fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        cover=a["tree_cover_pct"];land=a["land_fraction"];base=(reg!="other")&(land>=.5)&(cc>=.5)&np.isfinite(cover)&np.isfinite(clim).all(1)
        full=R.sum(0);o["cohorts"]={}
        for tag,tt,threshold,mincov,only in [("broad_strict",tab,1.,.8,None),("matched_strict",matched,1.,.2,None),("broad_ge80",tab,.8,.8,None),("broad_vespertilionidae",tab,1.,.8,"vespertilionidae")]:
            rows=R[[names.index(n) for n in tt.index]];coverage=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
            keep=tt["dphy_invertebrate"].to_numpy(float)>=threshold
            if only:keep&=np.array([fam[n]==only for n in tt.index])
            cnt=rows[keep].sum(0);aerial=rows[keep&(tt.stratum.to_numpy()=="A")].sum(0)
            mask=base&(coverage>=mincov)&(cnt>=5)
            y=np.divide(aerial,cnt,out=np.zeros(len(cnt)),where=cnt>0)
            record={"cells":int(mask.sum()),"roster":int(keep.sum()),"regions":{}}
            for r in REGIONS:
                q=mask&(reg==r)
                record["regions"][r]={str(g):{"cover":stats(abs(lat[q])/10,cover[q],rc[q],g,20261129+g),"aerial":stats(abs(lat[q])/10,100*y[q],rc[q],g,20261129+g)} for g in (5,10)}
            o["cohorts"][tag]=record;save(o)
            if tag=="broad_strict":
                X=np.c_[abs(lat[mask]),clim[mask],cover[mask]]
                record["transfer"]=transfer(X,y[mask],reg[mask],rc[mask],lat[mask]);save(o)
        o["status"]="COMPLETE";save(o)
        print("V33A_RESULT="+json.dumps(o["cohorts"],allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
