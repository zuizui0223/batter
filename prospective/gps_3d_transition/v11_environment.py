#!/usr/bin/env python3
"""Full candidate endpoint environment increments beyond an empirical heading kernel."""
import argparse,csv,json,math,hashlib
from pathlib import Path
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp,stdtr
import v10_heading as v10
import arcgis_wall_to_wall as arc
import rasterio
from rasterio.io import MemoryFile
from pyproj import Transformer
v9=v10.v9;v7=v10.v7;v1=v10.v1;v2=v10.v2;wall=v10.wall;need=v10.need
H=v10.H;U=v10.U;J=v10.J;BINS=v10.BINS
PANELS=v10.PANELS
FEATURES=["log_speed","forward_speed","absolute_side_speed","delta_ground","absolute_delta_ground","canopy_cache"]
def groups(key):
    order=np.argsort(key,kind="stable");s=key[order]
    starts=np.r_[0,np.flatnonzero(s[1:]!=s[:-1])+1,len(s)]
    for a,b in zip(starts[:-1],starts[1:]):
        if b>a:yield int(s[a]),order[a:b]
def native_ground(xy,r):
    lon=np.floor(xy[:,0]).astype(np.int64);lat=np.floor(xy[:,1]).astype(np.int64)
    key=(lat+90)*360+(lon+180);ks=np.unique(key)
    r["tile_count"]=len(ks);r["query_count"]=len(xy)
    need(len(ks)<=60,"candidate ground tile budget")
    out=np.full(len(xy),np.nan,np.float32);tiles=[]
    for k,i in groups(key):
        y=k//360-90;x=k%360-180
        q={"tile":wall.tile(y,x)}
        try:
            raw=wall.get(wall.faburl(y,x),120);q["sha256"]=hashlib.sha256(raw).hexdigest();q["bytes"]=len(raw)
            with MemoryFile(raw) as mem,mem.open() as src:
                p=src.transform
                need(src.count==1 and src.crs.to_epsg()==4326 and p.b==p.d==0 and p.a>0 and p.e<0,"FABDEM grid")
                xx=(xy[i,0]-p.c)/p.a;yy=(xy[i,1]-p.f)/p.e
                c=np.floor(xx).astype(int);rr=np.floor(yy).astype(int)
                good=(rr>=0)&(rr<src.height)&(c>=0)&(c<src.width);ii=i[good]
                a=src.read(1,masked=True);z=a[rr[good],c[good]].astype(float).filled(np.nan)*src.scales[0]+src.offsets[0]
                z[(z< -500)|(z>9000)]=np.nan
                out[ii]=z
                q.update(crs=str(src.crs),scale=src.scales[0],offset=src.offsets[0],finite=int(np.isfinite(z).sum()),queries=len(i))
        except Exception as e:q.update(error_type=type(e).__name__,reason=str(e)[:140],queries=len(i))
        tiles.append(q)
    r["tiles"]=tiles;r["finite_fraction"]=float(np.isfinite(out).mean())
    return out
def coarse_canopy(xy,r):
    out=np.full(len(xy),np.nan,np.float32)
    try:
        item=arc.json_get(arc.ITEM_URL);service=item.get("url","").rstrip("/")
        need(service.lower()==arc.EXPECTED_SERVICE.lower(),"official service")
        meta=arc.json_get(service);ti=meta["tileInfo"];desc=" ".join(str(item.get(k,"")) for k in ["title","description","snippet","accessInformation"]).lower()
        need("canopy" in desc and "2020" in desc and ("eth" in desc or "ecovision" in desc),"product metadata")
        need("LERC" in ti["format"].upper() and meta.get("bandCount",1)==1,"numeric canopy cache")
        wk=int(ti["spatialReference"].get("latestWkid",ti["spatialReference"].get("wkid",0)));wk=3857 if wk==102100 else wk
        need(wk in (3857,4326),"cache CRS")
        scale=111195 if wk==4326 else 1
        lod=min(ti["lods"],key=lambda z:abs(float(z["resolution"])*scale-1000))
        res=float(lod["resolution"]);lev=int(lod["level"]);need(500<=res*scale<=2000,"coarse numeric LOD support")
        nr,nc=int(ti["rows"]),int(ti["cols"])
        x,y=Transformer.from_crs(4326,wk,always_xy=True).transform(xy[:,0],xy[:,1]) if wk!=4326 else xy.T
        gx=np.floor((np.asarray(x)-float(ti["origin"]["x"]))/res).astype(np.int64)
        gy=np.floor((float(ti["origin"]["y"])-np.asarray(y))/res).astype(np.int64)
        tx=gx//nc;ty=gy//nr
        # dense nonnegative group labels rather than assume CRS tile origins
        tmin=int(tx.min());tmax=int(tx.max());stride=tmax-tmin+1;ym=int(ty.min())
        key=(ty-ym)*stride+(tx-tmin);keys=np.unique(key);need(len(keys)<=400,"canopy tile budget")
        r.update(status="CACHE_READY",item=arc.ITEM,service=service,title=item.get("title"),wkid=wk,level=lev,resolution=res,nominal_projected_spacing_m=res*scale,tiles_requested=len(keys),interpretation="numeric coarse cache; aggregation unverified, not native canopy or measured mean")
        def gettile(k):
            row=int(k//stride+ym);col=int(k%stride+tmin)
            q={"row":row,"col":col}
            try:
                raw=wall.get(service+f"/tile/{lev}/{row}/{col}",45);a=arc.decode(raw,nr,nc);q.update(sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw));return int(k),a,q
            except Exception as e:q.update(error_type=type(e).__name__,reason=str(e)[:120]);return int(k),None,q
        with ThreadPoolExecutor(max_workers=6) as ex:
            cache={k:(a,q) for k,a,q in ex.map(gettile,keys)}
        tiles=[]
        for k,i in groups(key):
            a,q=cache[k]
            if a is not None:out[i]=a[gy[i]%nr,gx[i]%nc]
            q["queries"]=len(i);q["finite"]=int(np.isfinite(out[i]).sum());tiles.append(q)
        r["tiles"]=tiles;r["tiles_valid"]=sum("sha256" in x for x in tiles);r["finite_fraction"]=float(np.isfinite(out).mean())
        if not np.isfinite(out).any():r["status"]="CANOPY_NO_FINITE_CACHE"
    except Exception as e:r.update(status="CANOPY_SOURCE_STOP",error_type=type(e).__name__,reason=str(e)[:180])
    return out
def candidate_data(d,prep,r):
    z=prep["grids"]["speed"];n=len(d["ids"]);g=z["horizons"][0]["grid"];vel=g["vel"];nc=len(vel)
    need(nc==853 and all(np.array_equal(q["grid"]["vel"],vel) for q in z["horizons"]),"V10 candidate grid replay")
    # one exact geographic candidate array; ordering horizon, anchor, cell
    xy=np.empty((3,n,nc,2),float)
    for h,t in enumerate(H):
        off=vel*t
        for i in range(0,n,64):
            k=min(n,i+64);xy[h,i:k]=v2.geocenter(np.repeat(d["xy"][i:k,1],nc,axis=0),np.tile(off,(k-i,1))).reshape(k-i,nc,2)
    flat=xy.reshape(-1,2);rr={};G=native_ground(flat,rr).reshape(3,n,nc).transpose(1,0,2);r["ground"]=rr
    cr={};can=coarse_canopy(flat,cr).reshape(3,n,nc).transpose(1,0,2);r["canopy"]=cr
    del xy,flat
    k=np.column_stack([q["cell"] for q in z["horizons"]]);ii=np.arange(n)[:,None];hh=np.arange(3)[None,:]
    obs=G[ii,hh,k];old=np.column_stack([q["ground"] for q in z["horizons"]]);keep=prep["keep"]
    valid=np.isfinite(obs)&np.isfinite(old);need(valid[keep].all(),"observed terrain replay missing")
    err=float(np.max(abs(obs[valid]-old[valid])));r["observed_center_replay_max_error_m"]=err;need(err<=1e-5,"observed center terrain replay")
    dg=G-d["G"][:,1,None,None]
    rel=v10.rotate(vel[None,:,:],prep["theta"][:,None])
    F=np.empty((n,3,nc,6),np.float32)
    F[:,:,:,0]=np.log1p(np.linalg.norm(vel,axis=1))[None,None,:]
    F[:,:,:,1]=rel[:,None,:,1];F[:,:,:,2]=abs(rel[:,None,:,0])
    F[:,:,:,3]=dg;F[:,:,:,4]=abs(dg);F[:,:,:,5]=can
    r["candidate_rows"]=int(n*3*nc);r["cells_per_horizon"]=nc;r["feature_names"]=FEATURES
    return {"X":F,"ground":G,"canopy":can,"choice":k,"grid":g,"z":z}
def all_R(d,prep,c,fit):
    n=len(d["ids"]);nc=len(c["grid"]["vel"]);p=np.empty((n,3,nc),float)
    for h,m in enumerate(fit["h"]):
        for i in range(0,n,64):
            k=min(n,i+64);p[i:k,h]=v10.rotated_mass(c["grid"],m["raw"],prep["theta"][i:k])
    need(np.max(abs(p.sum(-1)-1))<1e-12,"R normalization")
    return p
def centered(F,R):
    f=np.isfinite(F);clean=np.where(f,F,0.)
    denom=np.einsum("ij,ijk->ik",R,f,optimize=True)
    numer=np.einsum("ij,ijk->ik",R,clean,optimize=True)
    mean=np.divide(numer,denom,out=np.zeros_like(numer),where=denom>0)
    return np.where(f,F-mean[:,None,:],0.)
def transform(F,R,tr,ids):
    # Row-centered features, then scale only from training choice sets.
    n,h,k,p=F.shape;P=R.reshape(n*h,k);Z=centered(F.reshape(n*h,k,p),P)
    mask=np.repeat(tr,h);w=v1.wt(np.repeat(ids[tr],h))
    rms=np.sqrt(np.einsum("i,ij,ijk->k",w,P[mask],Z[mask]**2,optimize=True));rms[rms<1e-10]=1
    return np.clip(Z/rms,-4,4).reshape(n,h,k,p),rms
def objective(b,Z,logR,choice,w):
    logp=logR+np.einsum("ijk,k->ij",Z,b,optimize=True)
    z=logsumexp(logp,axis=1);p=np.exp(logp-z[:,None]);ix=np.arange(len(choice))
    val=float(w@(z-logp[ix,choice])+.01*(b@b))
    p[ix,choice]-=1
    g=np.einsum("ij,ijk->k",w[:,None]*p,Z,optimize=True)+.02*b
    return val,g
def fit_choice(Z,R,k,ids):
    n,h,nc,p=Z.shape
    X=np.ascontiguousarray(Z.reshape(n*h,nc,p));lp=np.log(R.reshape(n*h,nc));y=k.ravel();w=v1.wt(np.repeat(ids,h))
    fun=lambda b:objective(b,X,lp,y,w)
    opt=minimize(fun,np.zeros(p),jac=True,method="L-BFGS-B",bounds=[(-5.,5.)]*p,options={"maxiter":300,"ftol":1e-11,"gtol":1e-8})
    need(opt.success and np.isfinite(opt.x).all(),"choice optimizer")
    _,g=fun(opt.x)
    g[(opt.x<=-5+1e-7)&(g>0)]=0;g[(opt.x>=5-1e-7)&(g<0)]=0
    err=float(np.max(abs(g)));need(err<1e-4,"choice gradient")
    return {"b":opt.x,"gradient":err}
def tilt(R,Z,b):
    z=np.log(R)+np.einsum("...k,k->...",Z,b,optimize=True);z-=logsumexp(z,axis=-1,keepdims=True)
    p=np.exp(z);need(np.max(abs(p.sum(-1)-1))<1e-12,"tilt normalization")
    return p
def cover(R,c,mask,ids,kind):
    f=np.isfinite(c["ground"]) if kind=="ground" else np.isfinite(c["ground"])&np.isfinite(c["canopy"])
    p=(R*f).sum(-1);k=c["choice"]
    actual=f[np.arange(len(f))[:,None],np.arange(3)[None,:],k]
    w=v1.wt(ids[mask]);a=w@(p[mask]>=.8);b=w@actual[mask];m=w@p[mask]
    return {"row_fraction_R_mass_ge80":a.tolist(),"observed_center_finite":b.tolist(),"mean_R_covered_mass":m.tolist(),"gate":bool((a>=.8-1e-12).all() and (b>=.8-1e-12).all())}
def score_summary(a,names,boot,contrasts):
    m=a.mean(1)
    def gain(x):
        return {"gain":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(x)}
    return {"loss":dict(zip(names,m.mean(0).tolist())),"by_horizon":{str(int(t)):dict(zip(names,a[:,h].mean(0).tolist())) for h,t in enumerate(H)},"gains":{a+"_minus_"+b:gain(m[:,names.index(a)]-m[:,names.index(b)]) for a,b in contrasts}}
def evaluate(d,prep,c,old):
    ids=d["ids"];keep=prep["keep"];z=c["z"];has_forest=bool(np.isfinite(c["canopy"]).any());names=["R","B","T"]+(["F"] if has_forest else [])
    contrasts=[("R","B"),("B","T"),("R","T")]+([("T","F"),("R","F")] if has_forest else [])
    out={};anchor=None
    for mode,ff in v7.folds(d).items():
        held=np.zeros(len(ids),bool);loss=np.full((len(ids),3,len(names)),np.nan);vertical=np.full((len(ids),3),np.nan);coverage=np.full((len(ids),3,4),np.nan);rows=[];stops=Counter()
        for f,(tr,te) in enumerate(ff):
            tr=tr&keep;te=te&keep
            if tr.sum()<50 or te.sum()<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"holdout leakage")
            try:
                m=v10.fit_grid(d,z,prep["theta"],prep["v"],tr);R=all_R(d,prep,c,m)
                Z,scales=transform(c["X"],R,tr,ids)
                fits={name:fit_choice(Z[tr,:,:,:p],R[tr],c["choice"][tr],ids[tr]) for name,p in [("B",3),("T",5)]+([("F",6)] if has_forest else [])}
                kk=c["choice"][te];a=np.arange(te.sum())[:,None];h=np.arange(3)[None,:]
                probs=[R[te]]+[tilt(R[te],Z[te,:,:,:len(fits[k]["b"])],fits[k]["b"]) for k in names[1:]]
                v=v10.predict_grid(d,z,prep["theta"],te,m)["vertical"][:,:,1]
                ll=-np.log(np.stack([p[a,h,kk] for p in probs],axis=-1));need(np.isfinite(ll).all(),"finite losses")
                finite=np.isfinite(c["ground"]);forest=finite&np.isfinite(c["canopy"])
                rr=(R*finite).sum(-1);ffr=(R*forest).sum(-1)
                ia=np.arange(len(ids))[:,None];hh=np.arange(3)[None,:];ch=c["choice"]
                cov=np.stack([rr,finite[ia,hh,ch],ffr,forest[ia,hh,ch]],axis=-1)
            except ValueError as e:stops[str(e)[:140]]+=1;continue
            loss[te]=ll;vertical[te]=v;coverage[te]=cov[te];held[te]=True
            rows.append({"fold":f,"train":int(tr.sum()),"test":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te])),"feature_scales":scales.tolist(),"betas":{k:q["b"].tolist() for k,q in fits.items()},"max_gradient":max(q["gradient"] for q in fits.values()),"ground_coverage":cover(R,c,te,ids,"ground"),"forest_coverage":cover(R,c,te,ids,"forest")})
            if mode=="individual" and anchor is None:
                ix=np.flatnonzero(te);xy=d["xy"][ix,1];j=ix[np.argmin(np.linalg.norm(xy-np.median(xy,axis=0),axis=1))]
                pp={"R":R[j].copy()}
                for k in names[1:]:pp[k]=tilt(R[j],Z[j,:,:,:len(fits[k]["b"])],fits[k]["b"])
                anchor=(int(j),tr.copy(),m,pp)
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops),"folds":rows};continue
        uid=sorted(set(ids[held]));groups0=[held&(ids==i) for i in uid]
        avg=lambda z:np.array([z[g].mean(0) for g in groups0])
        rng=np.random.default_rng(20261203);boot=rng.integers(len(uid),size=(1999,len(uid)))
        hs=score_summary(avg(loss),names,boot,contrasts);js=score_summary(avg(loss+vertical[:,:,None]),names,boot,contrasts)
        v=avg(vertical).mean(0)
        for k,x in hs["gains"].items():need(abs(x["gain"]-js["gains"][k]["gain"])<1e-12,"joint contrast")
        cov=float(held.sum()/keep.sum());support=cov==1 if mode=="individual" else cov>=.7 and len(uid)>=5
        cv={}
        for kind,i in [("ground",0),("forest",2)]:
            a=avg(coverage[:,:,i]>=.8).mean(0);b=avg(coverage[:,:,i+1]).mean(0);mass=avg(coverage[:,:,i]).mean(0)
            cv[kind]={"row_fraction_R_mass_ge80":a.tolist(),"observed_center_finite":b.tolist(),"mean_R_covered_mass":mass.tolist(),"gate":bool((a>=.8-1e-12).all() and (b>=.8-1e-12).all())}
        prev=old["validation"][mode];same=prev.get("anchors")==int(held.sum()) and [x["fold"] for x in rows]==[x["fold"] for x in prev.get("folds",[])]
        replay={"same_support":same}
        if same:
            err=max(abs(hs["by_horizon"][str(int(t))]["R"]-prev["grids"]["speed"]["horizontal"]["by_horizon"][str(int(t))]["R"]) for t in H)
            replay["max_error"]=err
            if err>=1e-10:support=False
        def gate(k):
            x=hs["gains"][k];return x["gain"]>0 and x["interval"][0]>0 and x["positive"]>=math.ceil(2*len(uid)/3)
        tg=support and cv["ground"]["gate"] and gate("B_minus_T") and gate("R_minus_T")
        fg=support and has_forest and cv["forest"]["gate"] and gate("T_minus_F") and gate("R_minus_F")
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_OR_REPLAY_LIMITED","coverage":cov,"anchors":int(held.sum()),"individuals":len(uid),"horizontal":hs,"joint":js,"vertical_C_by_horizon":v.tolist(),"candidate_coverage":cv,"terrain_gate":bool(tg),"forest_gate":bool(fg),"V10_R_replay":replay,"folds":rows,"stops":dict(stops)}
    return out,anchor
def map_out(d,prep,c,anchor,out,gates):
    j,tr,m,pp=anchor;g=c["grid"];vel=g["vel"];z=c["z"]
    fallback=v9.fit_shared_rows(z["X"][:,:,:7],z["Y"],d["ids"],tr,[0,1,2],())
    n=len(vel);prior=d["Z"][j,1]-d["G"][j,1];report={};rows=0
    with (out/"voxel_mass.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["duration_s","model","east_m","north_m","ground_relative_start_m","canopy_cache_m","recorded_height_lo_relative_start_m","recorded_height_hi_relative_start_m","probability"])
        for h,t in enumerate(H):
            off=vel*t;dg=c["ground"][j,h]-d["G"][j,1];can=c["canopy"][j,h];good=np.isfinite(dg)
            D=np.linalg.norm(off,axis=1);L=np.log1p(D)
            X=np.column_stack([np.broadcast_to(d["B"][j],(n,4)),L,L*L,np.full(n,prior)])
            loc,sd=v9.spredict(fallback,X,U[h])
            if good.any():loc[good],sd[good]=v9.spredict(m["C"],np.column_stack([X[good],dg[good]]),U[h])
            pz=v9.probs(loc,sd);report[str(int(t))]={}
            for name,prob in pp.items():
                p=prob[h];mass=p[:,None]*pz
                err=max(abs(mass.sum()-1),np.max(abs(mass.sum(1)-p)));need(err<1e-12,"map normalization")
                for i in range(n):
                    for k in range(J):w.writerow([int(t),name,round(off[i,0],3),round(off[i,1],3),float(dg[i]) if good[i] else "",float(can[i]) if np.isfinite(can[i]) else "",float(BINS[k]),float(BINS[k+1]),float(mass[i,k])])
                rows+=n*J
                report[str(int(t))][name]={"mass":float(mass.sum()),"max_normalization_error":float(err),"TV_to_R":float(.5*abs(p-pp["R"][h]).sum()),"missing_ground_mass":float(p[~good].sum()),"missing_canopy_mass":float(p[~np.isfinite(can)].sum()),"below_local_mapped_ground_mass":float(p[good]@stdtr(4,(dg[good]-loc[good])/sd[good])),"height_marginal":mass.sum(0).tolist()}
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    names=list(pp);fig,ax=plt.subplots(3,len(names),figsize=(3.5*len(names),9),squeeze=False,layout="constrained")
    for h,t in enumerate(H):
        off=vel*t/1000
        for i,name in enumerate(names):
            p=pp[name][h];q=ax[h,i];sc=q.scatter(off[:,0],off[:,1],c=np.log10(p),s=11,cmap="viridis",norm=Normalize(-5,-1));q.scatter([0],[0],marker="+",c="black",s=35)
            q.set_aspect("equal");q.set_title(f"{int(t)//60} min | {name}");q.set_xlabel("East km");q.set_ylabel("North km")
    fig.colorbar(sc,ax=ax.ravel().tolist(),label="log10 horizontal cell probability",shrink=.7);fig.suptitle("Empirical heading kernel + candidate environment | terrain gate "+str(gates["terrain"])+" | canopy gate "+str(gates["forest"]))
    fig.savefig(out/"horizontal_view.png",dpi=150);plt.close(fig)
    return {"status":"MAP_GENERATED","rows":rows,"models":list(pp),"distributions":report,"gates":gates,"reference":"recorded elevation relative to start mapped ground; not calibrated AGL"}
def selftest():
    rng=np.random.default_rng(17);R=np.full((400,8),1/8);Z=rng.normal(size=(400,8,2));Z=centered(Z,R)
    b0=np.array([.8,-.6]);p=tilt(R,Z,b0);k=np.array([rng.choice(8,p=a) for a in p]);w=np.full(400,1/400)
    b=np.array([.3,-.1]);_,g=objective(b,Z,np.log(R),k,w);fd=[]
    for i in range(2):
        e=np.zeros(2);e[i]=1e-5;fd.append((objective(b+e,Z,np.log(R),k,w)[0]-objective(b-e,Z,np.log(R),k,w)[0])/2e-5)
    er=float(np.max(abs(g-fd)));need(er<1e-7,"choice finite difference")
    fit=fit_choice(Z.reshape(400,1,8,2),R.reshape(400,1,8),k.reshape(400,1),np.arange(400))
    need(fit["b"][0]>.2 and fit["b"][1]<-.2,"synthetic selection recovery")
    z=np.array([[[1.],[np.nan],[3.]]]);r=np.array([[.2,.4,.4]]);cc=centered(z,r)
    need(cc[0,1,0]==0 and abs(np.sum(r*cc[:,:,0]))<1e-12,"neutral missing")
    zz=np.zeros((2,3,8,6));rr=np.full((2,3,8),1/8)
    for p in [3,5,6]:need(tilt(rr[0],zz[0,:,:,:p],np.zeros(p)).shape==(3,8),"anchor axis")
    return {"gradient_error":er,"recovered_beta":fit["b"].tolist(),"missing_neutral":True,"anchor_axis_test":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=PANELS,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==a.panel)
    r={"panel":a.panel,"status":"START","estimand":"incremental endpoint prediction beyond empirical heading kernel; not availability identification"}
    try:
        r["synthetic"]=selftest();sr={};d,st=v7.prep(s,sr);need(d is not None,"V7 prep "+st)
        old=json.loads((v1.HERE/("v10_"+a.panel+"_receipt.json")).read_text());old7=json.loads((v1.HERE/("v7_"+a.panel+"_receipt.json")).read_text())
        need(sr["raw_sha256"]==old7["raw_sha256"]==old["raw_sha256"] and sr["anchor_attrition"]==old7["anchor_attrition"] and len(d["ids"])==old["original_anchors"] and len(set(d["ids"]))==old["original_individuals"] and np.max(abs(np.asarray(sr["delta_terrain_sd_m"])-old7["delta_terrain_sd_m"]))<1e-8,"V7/V10 source replay")
        r.update(raw_sha256=sr["raw_sha256"],source_replay=True)
        ss={};prep,st=v10.prep_cells(d,ss);need(prep is not None,"V10 prep "+st)
        need(int(prep["keep"].sum())==old["common_support"]["eligible_anchors"],"V10 roster replay")
        r.update(anchors=int(prep["keep"].sum()),individuals=len(set(d["ids"][prep["keep"]])))
        cr={};r["candidates"]=cr;c=candidate_data(d,prep,cr)
        r["validation"],anchor=evaluate(d,prep,c,old)
        gates={k:all(r["validation"].get(mode,{}).get(k+"_gate",False) for mode in ["individual","joint"]) for k in ["terrain","forest"]}
        r["gates"]=gates
        if a.panel=="eidolon" and anchor is not None and r["validation"]["individual"]["status"]=="SCORED":r["map"]=map_out(d,prep,c,anchor,a.out,gates)
        r["status"]="ENVIRONMENT_ENDPOINT_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:220])
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n",encoding="utf8");print("GPS_3D_V11_RESULT "+payload,flush=True)
if __name__=="__main__":main()
