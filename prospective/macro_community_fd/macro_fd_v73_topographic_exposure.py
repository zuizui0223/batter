"""V73 fixed-frame macro terrain test. See frozen V73 protocol."""
import hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests,rasterio
from pyproj import Transformer
import macro_fd_v71_variance_opportunity as v
OUT=Path("v73_topography");OUT.mkdir(exist_ok=True);v.OUT=OUT
R={"status":"START","protocol":"a4ed3d3812869df19da94d85277d05f1a8f12d67"}
def sha(x):return hashlib.sha256(x).hexdigest()
def ck(x,m):
    if not x:raise ValueError(m)
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V73_STAGE="+R["status"],flush=True)
def archived(path,h,member,mh):
    raw=Path(path).read_bytes();ck(sha(raw)==h,"archive hash "+path)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ck(z.testzip() is None,"archive CRC")
        b=z.read(member);ck(sha(b)==mh,"member hash")
    return pd.read_csv(io.BytesIO(b))
def dem(res,tx,ty):
    name=f"wc2.1_{res}m_elev";p=Path(name+".zip")
    rec=v.v5.download(requests,"https://geodata.ucdavis.edu/climate/worldclim/2_1/base/"+p.name,p,50*1024**2)
    with zipfile.ZipFile(p) as z:
        ck(z.testzip() is None,"DEM CRC");files=[n for n in z.namelist() if Path(n).name==name+".tif"];ck(len(files)==1,"DEM member");raw=z.read(files[0])
    rec["member_sha256"]=sha(raw)
    with rasterio.MemoryFile(raw) as mf:
        with mf.open() as s:
            ck(s.crs.to_epsg()==4326 and s.count==1 and abs(s.transform.a-res/60)<1e-8 and abs(s.transform.e+res/60)<1e-8 and s.scales[0]==1 and s.offsets[0]==0,"DEM grid")
            a=s.read(1,masked=True).astype(float).filled(np.nan);sx,sy=v.v5.edges(s.transform,s.shape)
            rec.update(shape=list(s.shape),nodata=s.nodata,transform=list(s.transform))
    ok=np.isfinite(a);ck(ok.any() and a[ok].min()>-1000 and a[ok].max()<10000,"DEM physical range")
    rec["valid_pixels"]=int(ok.sum());rec["range_m"]=[float(a[ok].min()),float(a[ok].max())]
    pj=Transformer.from_crs(4326,6933,always_xy=True)
    sx=pj.transform(sx,np.zeros_like(sx))[0];sy=pj.transform(np.zeros_like(sy),sy)[1]
    moment,area=v.v5.aggregate([a,a*a],ok,sx,sy,tx,ty);mu=moment[:,:,0];var=moment[:,:,1]-mu**2
    ck(np.nanmin(var)>-1e-5,"DEM variance")
    rec["minimum_variance"]=float(np.nanmin(var));R.setdefault("DEM",{})[str(res)]=rec;p.unlink()
    return mu.ravel(),np.sqrt(np.maximum(var,0)).ravel(),area.ravel()
def wts(d,kind):
    # Equal weighting at each nested hierarchy level, including recomputation in training subsets.
    p=np.ones(len(d),float);parent=[]
    for k in (["region","block"] if kind=="A" else ["region","family","genus"]):
        if parent:n=d.groupby(parent,sort=False)[k].transform("nunique").to_numpy()
        else:n=np.full(len(d),d[k].nunique())
        p/=n;parent.append(k)
    p/=d.groupby(parent,sort=False)[parent[0]].transform("size").to_numpy()
    ck(abs(p.sum()-1)<1e-10,"weights")
    return p
def fit(x,y,w,xt):
    mu=w@x;sd=np.sqrt(w@((x-mu)**2));sd=np.where(sd>1e-10,sd,1)
    z=(x-mu)/sd;ym=w@y
    b=np.linalg.solve(z.T@(w[:,None]*z)+.1*np.eye(z.shape[1]),z.T@(w*(y-ym)))
    return ym+(xt-mu)/sd@b,float(b[-1])
def interval(d,gain,w,kind):
    # Conditional resampling of fixed scores; region equalized in every draw.
    rng=np.random.default_rng(20261202);regions=sorted(d.region.unique());parts=[]
    key="block" if kind=="A" else "genus"
    groups=sorted(d[key].unique());lookup={k:i for i,k in enumerate(groups)}
    for r in regions:
        m=d.region.to_numpy()==r;k=np.array([lookup[x] for x in d.loc[m,key]])
        den=np.bincount(k,weights=w[m],minlength=len(groups));num=np.bincount(k,weights=w[m]*gain[m],minlength=len(groups))
        parts.append((den,num))
    if kind=="B":
        draws=rng.multinomial(len(groups),np.full(len(groups),1/len(groups)),size=9999)
        vals=[]
        for den,num in parts:
            ds=draws@den;ns=draws@num
            vals.append(np.divide(ns,ds,out=np.full_like(ds,np.nan,dtype=float),where=ds>0))
    else:
        vals=[]
        for den,num in parts:
            m=den>0;nn=int(m.sum());draws=rng.multinomial(nn,np.full(nn,1/nn),size=9999)
            vals.append((draws@num[m])/(draws@den[m]))
    q=np.mean(vals,axis=0);q=q[np.isfinite(q)];ck(len(q)>=9500,"bootstrap support")
    return np.quantile(q,[.025,.975]).tolist()
def assess(d,kind,base,extra,target,tag):
    d=d.reset_index(drop=True).copy();y=d[target].to_numpy();X=d[base].to_numpy(float)
    if kind=="B":X=np.c_[X,pd.get_dummies(d.family,dtype=float).to_numpy()]
    Xt=np.c_[X,d[extra].to_numpy()]
    ck(np.isfinite(Xt).all() and np.isfinite(y).all(),"finite model frame")
    r=d.region.to_numpy()
    if kind=="A":
        block=d.block.to_numpy();fold=np.zeros(len(d),int)
        for reg in sorted(set(r)):
            bs=sorted(set(block[r==reg]),key=lambda s:sha(s.encode()))
            for i,b in enumerate(bs):fold[block==b]=i%5
        schemes={"block":[(fold!=i,fold==i) for i in range(5)],"region":[(r!=q,r==q) for q in sorted(set(r))]}
    else:
        g=d.genus.to_numpy();gs=sorted(set(g))
        schemes={"genus":[(g!=h,g==h) for h in gs],"region_genus":[((r!=q)&(g!=h),(r==q)&(g==h)) for q in sorted(set(r)) for h in sorted(set(g[r==q]))]}
    result={}
    for scheme,folds in schemes.items():
        pred=np.full((len(d),3),np.nan);coeff=[]
        for tr,te in folds:
            if not te.any():continue
            if kind=="B" and (tr.sum()<30 or d.loc[tr,"genus"].nunique()<12 or d.loc[tr,"region"].nunique()<2):continue
            wt=wts(d.loc[tr],kind);pred[te,0]=wt@y[tr]
            pred[te,1],_=fit(X[tr],y[tr],wt,X[te]);pred[te,2],b=fit(Xt[tr],y[tr],wt,Xt[te]);coeff.append(b)
        m=np.isfinite(pred).all(1);orig=wts(d,kind)
        coverage={q:float(orig[m&(r==q)].sum()/orig[r==q].sum()) for q in sorted(set(r))}
        if min(coverage.values())<.8:
            result[scheme]={"support":False,"coverage":coverage};continue
        dd=d.loc[m].copy();w=wts(dd,kind);loss=(pred[m]-y[m,None])**2
        scores=w@loss;gain=loss[:,1]-loss[:,2]
        reggain={q:float(w[dd.region==q]@gain[dd.region==q]/w[dd.region==q].sum()) for q in sorted(set(r))}
        ci=interval(dd,gain,w,kind)
        result[scheme]={"support":True,"coverage":coverage,"N_B_T_MSE":scores.tolist(),"gain_T_B":float(scores[1]-scores[2]),"gain_T_N":float(scores[0]-scores[2]),"relative_T_B_pct":float(100*(1-scores[2]/scores[1])),"regions":reggain,"conditional_interval":ci,"positive_coeff_fraction":float(np.mean(np.array(coeff)>0)),"fits":len(coeff),"screen":bool(scores[2]<min(scores[0],scores[1]) and sum(a>0 for a in reggain.values())>=3 and ci[0]>0 and np.mean(np.array(coeff)>0)>=.8)}
        out=dd[["region"]+(["block"] if kind=="A" else ["species","genus"])].copy();out["y"]=y[m];out["weight"]=w
        for j,k in enumerate(["N","B","T"]):out["pred_"+k]=pred[m,j]
        out.to_csv(OUT/f"held_{tag}_{scheme}.csv",index=False)
    return result
def main():
    old=archived("v71.zip","e752d04f05e187ec392ca411b4fdb579cf4b746fca5bb233025cec70ff83de24","species_reference.csv","f1fee6208f841e084392b40b7f06deb4b0e7a03952c5382749b1fe6bfe287406")
    prior=archived("v72.zip","ff880d4e6426109384efc78e7c9c6af06129682f164347fce2039429f691ece0","exposure.csv","63cfbf197901e11cdba45bdec21a02c5bc1e1493172506598536ba4a82f92835")
    ck(len(old)==940 and len(prior)==2004,"archived rows");v.selftest()
    names,M,shape,crs,T=v.v69.read_ranges(R);ck(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"range counts")
    raw=(Path("phylacine")/v.v69.META).read_bytes();ck(v.v69.blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1","range metadata")
    meta=pd.read_csv(Path("phylacine")/v.v69.META);f=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
    family=np.array([f[n] for n in names]);genus=np.array([n.split("_")[0] for n in names])
    rc=np.array(np.unravel_index(np.arange(M.shape[1]),shape)).T;pj=Transformer.from_crs(crs,4326,always_xy=True)
    lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
    la=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
    domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6);reg=np.full(len(rc),"other",dtype="U24")
    for r,(l,h,b,t) in v.v69.REGIONS.items():
        q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);ck(np.all(reg[q]=="other"),"region overlap");reg[q]=r
    tx,ty=v.v5.edges(T,shape)
    R["status"]="CLIMATE";save();clim,cc=v.v5.climate(R,tx,ty);ck(R["climate"]["sha256"]==v.CLIM_HASH,"climate")
    original,oc,V,vc,ex=v.gedi(R,tx,ty);ck(R["GEDI"]["original_joint_native_pixels"]==R["GEDI"]["joint_sd_native_pixels"]==749456,"GEDI support")
    eligible=(M.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(original[:,0]>5)&(original[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(V).all(1)&np.isin(reg,v.REGS)
    ck(eligible.sum()==2487,"exact frame")
    R["status"]="DEM";save();e5,s5,a5=dem(5,tx,ty);e10,s10,a10=dem(10,tx,ty)
    R["terrain_support"]={r:{"total":int((eligible&(reg==r)).sum()),"area5":int((eligible&(reg==r)&(a5>=.5)).sum()),"area10":int((eligible&(reg==r)&(a10>=.5)).sum())} for r in v.REGS};save()
    if not (np.isfinite(np.c_[e5,s5,e10,s10][eligible]).all() and (a5[eligible]>=.5).all() and (a10[eligible]>=.5).all()):
        R["status"]="TERRAIN_SUPPORT_STOP";save();return
    D=V[:,3]*(1-V[:,3]);F=V[:,5]+ex[:,1]
    Y=np.c_[D,F,e5+1000,s5,e10+1000,s10];ck(np.isfinite(Y[eligible]).all() and (Y[eligible]>=0).all() and D[eligible].min()>0,"moments")
    features=v.v69.FEATURES;rows=[];cells=[]
    R["status"]="REPLAY";save()
    for r in v.REGS:
        ids=np.flatnonzero(eligible&(reg==r));coords=rc[ids];y=Y[ids];geom=v.geometry(coords,y)
        X=np.c_[clim[ids],np.log1p(V[ids,0]),V[ids,1],np.log1p(V[ids,2]),V[ids,3],V[ids,8:10],cc[ids],vc[ids]]
        for j,i in enumerate(ids):
            cells.append({"region":r,"block":f"{r}:{rc[i,0]//5}:{rc[i,1]//5}","row":rc[i,0],"col":rc[i,1],"eta":F[i]/D[i],"mean5":e5[i],"sd5":s5[i],"mean10":e10[i],"sd10":s10[i],**dict(zip(features,X[j]))})
        roster=[]
        for s in range(len(M)):
            ix=np.flatnonzero(M[s,ids])
            if 5<=len(ix)<=31 and len(np.unique(coords[ix]//5,axis=0))>=3 and len(np.unique(coords[ix]//10,axis=0))>=2:roster.append((s,ix))
        for design in v.DESIGNS:
            p=v.v66.weights(coords,design);ref=v.v67.reference(geom,p)
            for s,ix in roster:
                q=v.v66.weights(coords[ix],design);(O,G),mass=v.v67.pair_stats(geom,ref[2],ix,q)
                ck(abs(mass-1)<1e-10 and np.max(abs(O[:3].ravel()-q@y[ix]))<1e-8,"pair marginal")
                cases=[("primary",O,G,mass)]
                out,nc,_=v.v67.outside(geom,ref,ix,False);ret,mm=v.v67.pair_stats(geom,out,ix,q,nc)
                if mm>=.95-1e-12:cases.append(("outside",*ret,mm))
                for refname,O,G,mass in cases:
                    o=O[:3].ravel();g=G[:3].ravel()
                    rows.append({"region":r,"species":names[s],"design":design,"reference":refname,"family":family[s],"genus":genus[s],"mass":mass,"eta_delta":o[1]/o[0]-g[1]/g[0],"mean5":o[2]-g[2],"sd5":o[3]-g[3],"mean10":o[4]-g[4],"sd10":o[5]-g[5]})
        print("V73_REGION",r,len(ids),len(roster),flush=True)
    df=pd.DataFrame(rows);keys=["region","species","design","reference"];ck(len(df)==940 and not df.duplicated(keys).any(),"roster")
    z=df.merge(old[keys+["eta_delta","mass"]],on=keys,validate="one_to_one",suffixes=("","_old"))
    err=max(abs(z.eta_delta-z.eta_delta_old).max(),abs(z.mass-z.mass_old).max());ck(len(z)==940 and err<1e-10,"V71 replay")
    R["replay_max_error"]=float(err)
    add=["supported_cells","global_map_cells","regional_coverage","centroid_row","centroid_col"]+features
    df=df.merge(prior[["region","species","design"]+add],on=["region","species","design"],validate="many_to_one");ck(len(df)==940,"V72 join")
    df["log_supported_cells"]=np.log(df.supported_cells);df["log_global_map_cells"]=np.log(df.global_map_cells)
    df.to_csv(OUT/"range_terrain.csv",index=False);cell=pd.DataFrame(cells);cell.to_csv(OUT/"cell_terrain.csv",index=False)
    R["status"]="FIT";save()
    baseA=features[:10]+["climate_area","GEDI_area","row","col"]
    baseB=["log_supported_cells","log_global_map_cells","regional_coverage","centroid_row","centroid_col"]+features
    A={};B={}
    for scale in [5,10]:
        A[str(scale)]=assess(cell,"A",baseA+[f"mean{scale}"],f"sd{scale}","eta",f"A{scale}")
        for (design,refname),d in df.groupby(["design","reference"]):
            k=f"{scale}_{design}_{refname}";B[k]=assess(d,"B",baseB+[f"mean{scale}"],f"sd{scale}","eta_delta","B"+k)
    def yes(x):return all(a.get("screen",False) for a in x.values())
    def direction(x):return all(a.get("gain_T_B",0)>0 for a in x.values())
    R.update(A=A,B=B,screen_A=yes(A["5"]) and direction(A["10"]),screen_B=yes(B["5_cell_outside"]) and all(direction(a) for a in B.values()),status="COMPLETE");save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:200]);save();raise
