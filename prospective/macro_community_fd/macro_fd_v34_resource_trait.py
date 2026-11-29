"""V34: water availability x critical feeding habitat, conditional adjacent mapped labels."""
import hashlib,io,json,sys,zipfile
from pathlib import Path,PurePosixPath
import numpy as np
import pandas as pd
import requests,rasterio
from rasterio.windows import Window
from pyproj import Transformer,CRS
from scipy.optimize import minimize
from scipy.special import expit
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
import macro_fd_v32_regional_pool_transfer as v
from macro_fd_v4_global_ranges import REGIONS
from macro_fd_v5_structure import axis_overlap,download,edges
from macro_fd_v33a_cover import archive
from macro_fd_v33d2_trait_extract import api,download as figdownload
OUT=Path("v34_resource_trait.json")
URL="https://c402277.ssl.cf1.rackcdn.com/publications/18/files/original/GLWD-level3.zip?1343838716"
def save(o):
    OUT.write_text(json.dumps(o,allow_nan=False,indent=2)+"\n")
    print("V34_STAGE="+o["status"],flush=True)
def water(o,tx,ty):
    p=Path("v34_glwd3.zip")
    rec=download(requests,URL,p,80*1024**2);rec["url"]=URL;rec["version"]="GLWD-3 v1 (2004)"
    root=Path("v34_glwd3")
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None and sum(x.file_size for x in z.infolist())<500*1024**2
        for i in z.infolist():
            q=PurePosixPath(i.filename.replace("\\","/"))
            assert not q.is_absolute() and ".." not in q.parts
        z.extractall(root)
    fs=list(root.rglob("hdr.adf"));assert len(fs)==1,"expected one ArcInfo raster"
    with rasterio.open(fs[0].parent) as ds:
        rec.update(shape=list(ds.shape),crs=str(ds.crs),transform=list(ds.transform),bounds=list(ds.bounds),nodata=ds.nodata,driver=ds.driver)
        o["water_source"]=rec;save(o)
        print("V34_WATER_METADATA="+json.dumps(rec,allow_nan=False),flush=True)
        assert ds.count==1 and (ds.crs is None or ds.crs.is_geographic)
        assert abs(ds.transform.a-1/120)<1e-7 and abs(ds.transform.e+1/120)<1e-7 and ds.transform.b==ds.transform.d==0
        sx,sy=edges(ds.transform,ds.shape)
        assert sx.min()>=-180.01 and sx.max()<=180.01 and sy.min()>=-90.01 and sy.max()<=90.01
        pj=Transformer.from_crs(4326,6933,always_xy=True)
        sx=np.asarray(pj.transform(np.clip(sx,-180,180),np.zeros_like(sx))[0])
        sy=np.asarray(pj.transform(np.zeros_like(sy),np.clip(sy,-90,90))[1])
        wx=axis_overlap(sx,tx);wy=axis_overlap(sy,ty)
        ans=np.zeros((2,len(ty)-1,len(tx)-1));counts=np.zeros(13,dtype=np.int64);masked=0
        for start in range(0,ds.height,128):
            end=min(start+128,ds.height)
            a=ds.read(1,window=Window(0,start,ds.width,end-start),masked=True)
            good=~np.ma.getmaskarray(a);valid=a.data[good]
            assert np.isin(valid,np.arange(13)).all()
            counts+=np.bincount(valid.astype(int),minlength=13);masked+=int((~good).sum())
            for j,c in enumerate(((1,2,3),(4,5,8,9))):
                z=(wx@(good&np.isin(a.data,c)).astype(float).T).T
                ans[j]+=wy[:,ds.height-end:ds.height-start]@z[::-1]
        denom=np.outer(np.diff(ty),np.diff(tx))
        frac=(ans/denom)[...,::-1,:] if False else (ans/denom)[:,::-1,:]
        overlap=np.outer(np.asarray(wy.sum(1)).ravel(),np.asarray(wx.sum(1)).ravel())/denom
        assert np.isfinite(frac).all() and frac.min()>=-1e-9 and frac.max()<=1+1e-8
        rec.update(class_pixels=counts.tolist(),masked_pixels=masked,coordinate_assumption="nominal geographic longitude/latitude; no exact datum change if source undefined",denominator="whole equal-area cell footprint; no mapped wetland treated as zero, not measured absence")
        return frac.reshape(2,-1).T,overlap[::-1].ravel()
def trait(o):
    art=api("https://api.figshare.com/v2/articles/21777161/versions/1")
    fs=[f for f in art["files"] if f["id"]==38642870];assert len(fs)==1
    raw,rec=figdownload(fs[0]);assert rec["sha256"]=="ab7b4c67d7e4328e5ae4bf9ce2421b153fdd2894d5508dff9041aff4b32c3a61"
    t=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
    t["name"]=t.verbatimScientificName.str.strip().str.replace(r"\s+","_",regex=True).str.casefold()
    traits=["CriticalFeedingAreasWaterBodies","CriticalFeedingAreasForest"]
    res={}
    for k in traits:
        q=t[t.verbatimTraitName==k];by=q.groupby("name").verbatimTraitValue.agg(lambda x:sorted(set(x)))
        res[k]={s:int(x[0]=="Y") for s,x in by.items() if x in (["Y"],["N"])}
    d=pd.DataFrame(res).dropna().astype(int);d.columns=["water","forest"]
    o["trait_source"]={"receipt":rec,"explicit_both":len(d),"coding":"Y=1,N=0; no conflict resolution","names":d.index.tolist()}
    return d
def build(M,rc,env,water,forest,genus,g):
    _,b=np.unique(rc//g,axis=0,return_inverse=True)
    lookup={tuple(x):i for i,x in enumerate(rc)}
    xx=[];yy=[];ss=[];bb=[]
    for i,xy in enumerate(rc):
        for delta in ((1,0),(0,1)):
            j=lookup.get((xy[0]+delta[0],xy[1]+delta[1]))
            if j is None or b[i]!=b[j]:continue
            ids=np.flatnonzero(M[i]!=M[j])
            if not len(ids):continue
            d=env[j]-env[i]
            # env: lat+six climate+cover, water, wetland
            base=d[:8];w=d[8]
            for s in ids:
                xx.append(np.r_[base,base*water[s],base*forest[s],w,w*forest[s],w*water[s]])
                yy.append(int(M[j,s]));ss.append(s);bb.append(b[i])
    X=np.asarray(xx);y=np.asarray(yy);s=np.asarray(ss);bl=np.asarray(bb)
    assert X.shape==(len(y),27)
    return X,y,s,bl
def weights(gen,s,b):
    w=np.zeros(len(s))
    groups=np.unique(gen)
    for k in groups:
        a=np.flatnonzero(gen==k);species=np.unique(s[a])
        for j in species:
            c=a[s[a]==j];blocks,inv,n=np.unique(b[c],return_inverse=True,return_counts=True)
            w[c]=1/(len(groups)*len(species)*len(blocks)*n[inv])
    assert np.isclose(w.sum(),1)
    return w
def fit(x,y,w,xt):
    scale=np.sqrt(w@(x*x));scale[scale<1e-12]=1.
    z=x/scale;zt=xt/scale
    def objective(beta):
        eta=z@beta
        return float(w@(np.logaddexp(0,eta)-y*eta)+.05*(beta@beta)),z.T@(w*(expit(eta)-y))+.1*beta
    ans=minimize(objective,np.zeros(z.shape[1]),jac=True,method="L-BFGS-B",options={"ftol":1e-13,"gtol":1e-8,"maxiter":500})
    assert ans.success and np.max(abs(objective(ans.x)[1]))<1e-5
    return zt@ans.x,ans.x
def assess(X,y,s,b,gen,water,rc,g,strict):
    gname=gen[s];fold_lookup={k:i%5 for i,k in enumerate(sorted(set(b),key=lambda k:hashlib.sha256(str(int(k)).encode()).hexdigest()))};f=np.array([fold_lookup[k] for k in b])
    out={"pairs":len(y),"species":len(set(s)),"genera":len(set(gname)),"blocks":len(set(b)),"trait_class_species":{str(k):len(set(s[water[s]==k])) for k in (0,1)}}
    if out["species"]<15 or out["genera"]<4 or out["blocks"]<10 or min(out["trait_class_species"].values())<4:
        out["status"]="SUPPORT_STOP";return out
    dims=(24,26,27);models=("B","W","I");pred=np.full((len(y),3),np.nan);folds=[]
    for k in range(5):
        for j in (sorted(set(gname)) if strict else [None]):
            te=(f==k)&((gname==j) if strict else True)
            if not te.any():continue
            tr=(f!=k)&((gname!=j) if strict else True)
            if len(set(gname[tr]))<3 or len(set(water[s[tr]]))<2:
                out.update(status="FOLD_SUPPORT_STOP",fold=k,genus=j);return out
            assert not set(b[te])&set(b[tr])
            if strict:assert not set(gname[te])&set(gname[tr])
            w=weights(gname[tr],s[tr],b[tr]);wt=weights(gname[te],s[te],b[te])
            co=None
            for z,n in enumerate(dims):
                p,coef=fit(X[tr,:n],y[tr],w,X[te,:n])
                pred[te,z]=np.logaddexp(0,p)-y[te]*p
                if z==2:co=float(coef[-1])
            folds.append({"fold":k,"genus":j,"pairs":int(te.sum()),"I_W":float(wt@(pred[te,1]-pred[te,2])),"coef":co})
    assert np.isfinite(pred).all()
    w=weights(gname,s,b);mean=w@pred;gain=pred[:,1]-pred[:,2];by={};byblock={}
    for k in sorted(set(gname)):
        q=gname==k;by[k]=float(weights(gname[q],s[q],b[q])@gain[q])
    for k in sorted(set(b)):
        q=b==k;byblock[str(int(k))]=float(weights(gname[q],s[q],b[q])@gain[q])
    _,coef=fit(X,y,w,X[:1])
    om=[float(np.mean([z for a,z in by.items() if a!=k])) for k in by]
    out.update(status="SCORED",loss=dict(zip(models,mean.tolist())),I_W=float(mean[1]-mean[2]),W_B=float(mean[0]-mean[1]),genus_gains=by,block_gains=byblock,positive_genera=sum(x>0 for x in by.values()),positive_blocks=sum(x>0 for x in byblock.values()),omit_one_genus_min=min(om),full_interaction_coef=float(coef[-1]),folds=folds)
    out["pass"]=bool(out["I_W"]>0 and out["positive_genera"]/len(by)>=.6 and min(om)>0 and coef[-1]>0)
    return out
def main():
    o={"status":"START","scope":"conditional mapped range label; not realized occupancy","tests":{}};save(o)
    try:
        d=trait(o);a=archive();names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index();assert len(tab)==1034
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        assert np.array_equal(rc,a["rc"]) and np.allclose(lon,a["lon"],equal_nan=True) and np.allclose(lat,a["lat"],equal_nan=True)
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        l,h,bot,top=REGIONS["Europe"];reg=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top)
        rows=R[[names.index(n) for n in tab.index]];full=R.sum(0);cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
        sub=tab[tab.dphy_invertebrate>=1.];M=rows[tab.dphy_invertebrate>=1.];cnt=M.sum(0)
        mask=reg&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)&(cov>=.8)&(cnt>=5)
        assert len(sub)==682 and mask.sum()==551
        mm=sub.index.isin(d.index);sp=sub.index[mm].to_numpy();tr=d.loc[sp];gen=np.array([n.split("_")[0] for n in sp])
        o["match"]={"species":len(sp),"names":sp.tolist(),"water_class_counts":tr.water.value_counts().to_dict(),"forest_class_counts":tr.forest.value_counts().to_dict()}
        o["status"]="WATER_ACQUISITION";save(o);wet,support=water(o,*edges(T,shape))
        assert np.all(support[mask]>=.99)
        o["water_summary"]={"min":wet[mask].min(0).tolist(),"median":np.median(wet[mask],axis=0).tolist(),"max":wet[mask].max(0).tolist()}
        # Run fixed primary open water and secondary freshwater wetland proxy separately.
        o["status"]="SCORING";save(o)
        for endpoint in (0,1):
            x=np.c_[abs(lat[mask]),clim[mask],a["tree_cover_pct"][mask],np.log1p(100*wet[mask,endpoint]),np.log1p(100*wet[mask,1-endpoint])]
            for g in (5,10):
                X,y,s,bl=build(M[mm][:,mask].T,rc[mask],x,tr.water.to_numpy(),tr.forest.to_numpy(),gen,g)
                k=("water" if endpoint==0 else "wetland_sensitivity")+"_"+str(g)
                o["tests"][k]={str(strict):assess(X,y,s,bl,gen,tr.water.to_numpy(),rc[mask],g,strict) for strict in (False,True)}
                save(o)
        o["primary_pass"]=all(o["tests"]["water_"+str(g)]["True"].get("pass",False) for g in (5,10));o["status"]="COMPLETE";save(o)
        print("V34_RESULT="+json.dumps({k:o[k] for k in ("match","water_source","water_summary","tests","primary_pass")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
