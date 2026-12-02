"""V72 all-band exposure extraction. Fit no trait model until roster audited."""
import hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
import macro_fd_v71_variance_opportunity as v
OUT=Path("v72_exposure");OUT.mkdir(exist_ok=True);v.OUT=OUT
R={"status":"START","design":"fbc69a26632e34ff7424e36499c3caa21733f1f6","scope":"All original V66 mapped-range rows; V71 normalized PAVD exposure, exact displacement reference","limits":["Primary donor includes focal footprint; size-dependent reference overlap persists.","No realized niche, selection, flight altitude or causal effects."]}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n");print("V72_STAGE="+R["status"],flush=True)
def check(x,msg):
    if not x:raise ValueError(msg)
def sha(b):return hashlib.sha256(b).hexdigest()
def old_short():
    b=Path("v71.zip").read_bytes();check(sha(b)=="e752d04f05e187ec392ca411b4fdb579cf4b746fca5bb233025cec70ff83de24","V71 archive")
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        check(z.testzip() is None,"V71 CRC")
        raw=z.read("species_reference.csv");check(sha(raw)=="f1fee6208f841e084392b40b7f06deb4b0e7a03952c5382749b1fe6bfe287406","V71 CSV")
    d=pd.read_csv(io.BytesIO(raw));d=d[d.reference=="primary"].copy()
    check(len(d)==477 and not d.duplicated(["region","species","design"]).any(),"V71 short rows")
    return d
def main():
    short=old_short();R["toy_error"]=v.selftest();save()
    names,M,shape,crs,T=v.v69.read_ranges(R);check(len(names)==1141 and int((M.sum(0)>0).sum())==15206,"range counts")
    raw=(Path("phylacine")/v.v69.META).read_bytes();check(v.v69.blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1","range metadata")
    meta=pd.read_csv(Path("phylacine")/v.v69.META)
    f=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
    family=np.array([f[n] for n in names]);genus=np.array([n.split("_")[0] for n in names])
    rc=np.array(np.unravel_index(np.arange(M.shape[1]),shape)).T
    pj=Transformer.from_crs(crs,4326,always_xy=True)
    lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
    la=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
    domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
    reg=np.full(len(rc),"other",dtype="U24")
    for r,(l,h,b,t) in v.v69.REGIONS.items():
        q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);check(np.all(reg[q]=="other"),"region overlap");reg[q]=r
    tx,ty=v.v5.edges(T,shape)
    R["status"]="CLIMATE";save();clim,cc=v.v5.climate(R,tx,ty);check(R["climate"]["sha256"]==v.CLIM_HASH,"climate")
    old,oc,V,vc,extra=v.gedi(R,tx,ty)
    check(R["GEDI"]["original_joint_native_pixels"]==R["GEDI"]["joint_sd_native_pixels"]==749456,"GEDI support")
    R["status"]="V65_REPLAY";save();v.v66.replay_v65(names,M,rc,reg,lat,domain,clim,cc,old,oc,V,vc,T,R)
    eligible=(M.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(V).all(1)&np.isin(reg,v.REGS)
    check(int(eligible.sum())==2487,"frame")
    R["status"]="V67_REPLAY";save();R["V67_replay"]=v.v70.replay(M,rc,reg,eligible,V,family,genus)
    m=V[:,3];D=m*(1-m);B=V[:,5];W=extra[:,1];WR=V[:,7];Y=np.c_[D,B,W,WR,B+W,B+WR]
    z=Y[eligible];check(np.isfinite(z).all() and (z>=0).all() and z[:,0].min()>1e-10,"opportunity")
    check(not (extra[eligible,2]>0).any() and not (z[:,4]>z[:,0]+1e-7).any() and np.max(z[:,2]-extra[eligible,0])<=1e-7,"bounded envelope")
    prior=json.loads((Path(__file__).parent/"V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json").read_text())
    features=v.v69.FEATURES
    R["status"]="ALL_BANDS";save();rows=[];errs=[];tot=M.sum(1)
    for r in v.REGS:
        ids=np.flatnonzero(eligible&(reg==r));coords=rc[ids];y=Y[ids];geom=v.geometry(coords,y)
        X=np.c_[clim[ids],np.log1p(V[ids,0]),V[ids,1],np.log1p(V[ids,2]),V[ids,3],V[ids,8:10],cc[ids],vc[ids]]
        check(X.shape[1]==len(features)==14 and np.isfinite(X).all(),"features")
        roster=[]
        for s in range(len(M)):
            ix=np.flatnonzero(M[s,ids]);n=len(ix)
            if n<5 or len(np.unique(coords[ix]//5,axis=0))<3 or len(np.unique(coords[ix]//10,axis=0))<2:continue
            roster.append((s,ix,"short" if n<=31 else "middle" if n<=127 else "long"))
        for d in v.DESIGNS:
            p=v.v66.weights(coords,d);bg=p@y;ref=v.v67.reference(geom,p)
            for s,ix,band in roster:
                q=v.v66.weights(coords[ix],d);(O,G),mass=v.v67.pair_stats(geom,ref[2],ix,q)
                O=O[:3].ravel();G=G[:3].ravel();e=float(np.max(abs(O-q@y[ix])));check(e<1e-10 and abs(mass-1)<1e-10,"marginal");errs.append(e)
                check(O[4]<=O[0]+1e-7 and G[4]<=G[0]+1e-7,"conditional bound")
                val=v.decompose(O,G,bg[4],bg[5])
                row={"region":r,"species":names[s],"family":family[s],"genus":genus[s],"band":band,"design":d,"supported_cells":len(ix),"global_map_cells":int(tot[s]),"regional_coverage":len(ix)/len(ids),"centroid_row":float(q@coords[ix,0]),"centroid_col":float(q@coords[ix,1]),"bg_corrected_F":float(bg[4]),"bg_raw_F":float(bg[5]),**dict(zip(features,(q@X[ix]).tolist())),**{f"O_{k}":float(a) for k,a in zip(v.FIELDS,O)},**{f"G_{k}":float(a) for k,a in zip(v.FIELDS,G)},**dict(zip(v.METRICS,val.tolist()))}
                rows.append(row)
            for band in ["short","middle","long"]:
                rr=[a for a in rows if a["region"]==r and a["design"]==d and a["band"]==band]
                pr=prior["results"][d]["regions"][r][band];check(len(rr)==pr["species"],"original band")
                wt=v.v68.taxweights(rr);mu=wt@np.array([a["raw_v67_delta"] for a in rr])
                err=abs(mu-pr["weighted_mean"][v.v67.METRICS.index("fine_residual")][1]);check(err<1e-10,"raw V67 band");errs.append(float(err))
        print("V72_REGION",r,len(ids),len(roster),flush=True)
    df=pd.DataFrame(rows)
    check(len(df)==2004 and df.species.nunique()==581 and not df.duplicated(["region","species","design"]).any(),"all original roster")
    q=df[df.band=="short"].merge(short,on=["region","species","design"],suffixes=("_new","_old"),validate="one_to_one")
    check(len(q)==477,"short replay")
    olderr=max(float(np.max(abs(q[k+"_new"]-q[k+"_old"]))) for k in v.METRICS+[f"{a}_{k}" for a in ["O","G"] for k in v.FIELDS])
    check(olderr<1e-10,"short V71 replay")
    df.to_csv(OUT/"exposure.csv",index=False)
    R.update(status="COMPLETE_EXPOSURE",rows=len(df),species=df.species.nunique(),unique_species_region=df[df.design=="cell"].shape[0],max_V71_short_abs_error=olderr,max_raw_band_and_marginal_error=max(errs),support=df[df.design=="cell"].groupby(["region","band"]).size().unstack(fill_value=0).to_dict(),features=features)
    save()
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,(AssertionError,ValueError)) else None);save();raise
