#!/usr/bin/env python3
"""GPS 3D endpoint model v2: separate latent nonnegative height from recorded elevation."""
import argparse,csv,hashlib,io,json,math,zipfile
from pathlib import Path
from collections import Counter
import numpy as np
from scipy.special import ndtr,softmax
from scipy.optimize import minimize
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree
from pyproj import Geod,Transformer
import run as v1
wall=v1.wall
need=v1.need
v1.PANELS["eidolon"]=(150,5,3250)
GEO=Geod(ellps="WGS84")
LB=np.array([0,25,50,100,150,200,300,500,1000,2000.])
OB=v1.BINS.copy()
K=len(LB)-1
J=len(OB)-1
MID=(LB[:-1]+LB[1:])/2
TILT=np.log1p(MID);TILT=(TILT-TILT.mean())/TILT.std()
MODELS=["E","T0","L0","LS","LG"]
GRAINS=(4,2,1)
SETTINGS=[("primary",2,30),("coarse4",4,30),("fine1",1,30),("sigma15",2,15),("sigma60",2,60)]
def kernel(sigma):
    """Rows observed bins, columns latent uniform intervals."""
    def F(z,s):
        if np.isneginf(z):return np.zeros(K)
        if np.isposinf(z):return np.ones(K)
        a=(z-LB[:-1])/s;b=(z-LB[1:])/s
        def A(x):return x*ndtr(x)+np.exp(-x*x/2)/np.sqrt(2*np.pi)
        return np.clip(s*(A(a)-A(b))/np.diff(LB),0,1)
    out=.9*np.diff(np.array([F(z,sigma) for z in OB]),axis=0)+.1*np.diff(np.array([F(z,4*sigma) for z in OB]),axis=0)
    need(out.min()>-1e-10,"negative kernel")
    out=np.maximum(out,0)+1e-12;out/=out.sum(0)
    need(np.max(abs(out.sum(0)-1))<1e-12,"kernel normalization")
    return out
def grid(w):
    a=np.arange(-60,60+w,w,dtype=float);x,y=np.meshgrid(a,a,indexing="ij")
    mn=np.hypot(np.maximum(abs(x)-w/2,0),np.maximum(abs(y)-w/2,0));mx=np.hypot(abs(x)+w/2,abs(y)+w/2)
    mask=(mn<=60)&(mx>=2);ix,iy=np.nonzero(mask);idx=np.full(mask.shape,-1,int);idx[ix,iy]=np.arange(len(ix))
    return dict(w=w,a=a,mask=mask,ix=ix,iy=iy,idx=idx,vel=np.column_stack([x[mask],y[mask]]))
def geocenter(start,offs):
    az=np.rad2deg(np.arctan2(offs[:,0],offs[:,1]));dd=np.linalg.norm(offs,axis=1)
    x,y,_=GEO.fwd(start[:,0],start[:,1],az,dd)
    return np.column_stack([x,y])
def prep(panel,r):
    xy,z,ids,t,dt=v1.source(panel,r)
    az,_,dist=GEO.inv(xy[:,0,0],xy[:,0,1],xy[:,1,0],xy[:,1,1])
    speed=dist/dt
    v=np.column_stack([np.sin(np.deg2rad(az))*speed,np.cos(np.deg2rad(az))*speed])
    grids={w:grid(w) for w in GRAINS};cells={};centers={};ok=np.ones(len(xy),bool)
    for w,g in grids.items():
        ij=np.floor(v/w+.5).astype(int)+60//w
        inside=(ij>=0).all(1)&(ij<len(g["a"])).all(1)
        c=np.full(len(ij),-1,int);c[inside]=g["idx"][ij[inside,0],ij[inside,1]]
        cells[w]=c;ok&=c>=0
    r["geodesic_outside_grid"]=int((~ok).sum())
    xy,z,ids,t,dt=[a[ok] for a in (xy,z,ids,t,dt)]
    need(len(ids)>0,"no grid support")
    for w,g in grids.items():
        cells[w]=cells[w][ok]
        centers[w]=geocenter(xy[:,0],g["vel"][cells[w]]*dt[:,None])
    qxy=np.stack([xy[:,0],xy[:,1],*[centers[w] for w in GRAINS]],axis=1)
    u,inv=np.unique(qxy.reshape(-1,2),axis=0,return_inverse=True)
    ntiles=len({tuple(a) for a in np.floor(u).astype(int)})
    r.update(query_unique=len(u),query_terrain_tiles=ntiles)
    if ntiles>30:return None,"TILE_BUDGET_STOP"
    sr={};ground=wall.raster_join(u,"G",sr)[:,0][inv].reshape(-1,5);r["terrain"]=sr
    gr={};z=z-wall.geoid(xy.reshape(-1,2),"us_nga_egm08_25.tif",gr).reshape(-1,2);r["geoid"]=gr
    complete=np.isfinite(ground).all(1)
    r.update(grid_pairs=len(ids),complete_pairs=int(complete.sum()),map_coverage=float(complete.mean()))
    if complete.mean()<.8:return None,"GROUND_SUPPORT_STOP"
    n=Counter(ids[complete]);keep=complete&np.isin(ids,[i for i,c in n.items() if c>=10])
    r.update(eligible_pairs=int(keep.sum()),eligible_individuals=len(set(ids[keep])))
    if keep.sum()<150 or len(set(ids[keep]))<8:return None,"INDIVIDUAL_SUPPORT_STOP"
    xy,z,ids,t,dt,ground=[a[keep] for a in (xy,z,ids,t,dt,ground)]
    y=z[:,1]-ground[:,1];q0=z[:,0]-ground[:,0];phase=(t+xy[:,0,0]*240)%86400/86400*2*np.pi
    yb=np.searchsorted(OB,y,side="right")-1
    need((yb>=0).all() and (yb<J).all(),"height bin")
    diag={"exact_negative":float(np.mean(y<0)),"exact_quantiles_m":np.quantile(y,[0,.05,.5,.95,1]).tolist(),"exact_counts":np.bincount(yb,minlength=J).tolist(),"grains":{}}
    X={}
    for i,w in enumerate(GRAINS):
        cells[w]=cells[w][keep]
        dc=ground[:,2+i]-ground[:,1];cy=z[:,1]-ground[:,2+i]
        diag["grains"][str(w)]={"center_minus_exact_rmse_m":float(np.sqrt(np.mean(dc*dc))),"center_minus_exact_mae_m":float(np.mean(abs(dc))),"center_minus_exact_quantiles_m":np.quantile(dc,[.05,.5,.95]).tolist(),"center_negative_fraction":float(np.mean(cy<0)),"median_width_m":float(np.median(dt*w)),"grid_cells":len(grids[w]["vel"])}
        X[w]=np.column_stack([q0,np.sin(phase),np.cos(phase),np.linalg.norm(grids[w]["vel"][cells[w]],axis=1),ground[:,0],ground[:,2+i]-ground[:,0]])
    r["height_reference_diagnostics"]=diag
    return dict(xy=xy,ids=ids,dt=dt,y=y,yb=yb,X=X,cells=cells,grids=grids,ground=ground), "READY"
def design_x(x,w):
    mu=w@x;sd=np.sqrt(w@((x-mu)**2));sd[sd<1e-9]=1
    return mu,sd,np.clip((x-mu)/sd,-4,4)
def latent_fg(theta,X,obsK,w):
    a=np.r_[theta[:K-1],0.];b=theta[K-1:]
    eta=a[None,:]+(X@b)[:,None]*TILT[None,:]
    p=softmax(eta,axis=1);m=np.sum(p*obsK,axis=1)
    need(np.min(m)>0,"latent likelihood")
    d=(p-p*obsK/m[:,None])*w[:,None]
    value=-float(w@np.log(m))+.001*float(a@a)+.005*float(b@b)
    grad=np.r_[d.sum(0)[:-1]+.002*a[:-1],X.T@(d@TILT)+.01*b]
    return value,grad
def fit_lat(x,yb,w,ker):
    mu,sd,X=design_x(x,w);ok=ker[yb]
    theta=np.zeros(K-1+X.shape[1])
    def fg(t):return latent_fg(t,X,ok,w)
    opt=minimize(fg,theta,jac=True,method="L-BFGS-B",options={"maxiter":600,"ftol":1e-12,"gtol":1e-8})
    need(opt.success and np.isfinite(opt.x).all(),"latent optimizer")
    _,grad=fg(opt.x);err=float(np.max(abs(grad)));need(err<.001,"latent gradient")
    return {"mu":mu,"sd":sd,"a":np.r_[opt.x[:K-1],0.],"b":opt.x[K-1:],"gradient":err}
def latprob(m,x,ker):
    X=(x-m["mu"])/m["sd"]
    clip=float(np.mean(abs(X)>4)) if X.size else 0.
    p=softmax(m["a"][None,:]+(np.clip(X,-4,4)@m["b"])[:,None]*TILT,axis=1)
    obs=p@ker.T
    need(np.max(abs(p.sum(1)-1))<1e-12 and np.max(abs(obs.sum(1)-1))<1e-12,"latent/observed normalization")
    return p,obs,clip
def fit(d,tr,grain,sigma):
    w=v1.wt(d["ids"][tr]);g=d["grids"][grain];c=d["cells"][grain][tr];hist=np.zeros(g["mask"].shape)
    np.add.at(hist,(g["ix"][c],g["iy"][c]),w)
    h=gaussian_filter(hist,4/grain,mode="constant")[g["mask"]]
    h=.95*h/h.sum()+.05/len(h)
    E=np.bincount(d["yb"][tr],weights=w,minlength=J)+.01;E/=E.sum()
    x=d["X"][grain][tr];y=d["y"][tr];yb=d["yb"][tr];ker=kernel(sigma)
    # observed t baseline uses the same six features, with train-only clipped covariates
    tmu,tsd,tX=design_x(x,w);T0=v1.fit_t(tX,y,w)
    m={a:fit_lat(x[:,:k],yb,w,ker) for a,k in [("L0",0),("LS",4),("LG",6)]}
    return dict(h=h,E=E,ker=ker,T0=T0,tmu=tmu,tsd=tsd,**m)
def predict(d,te,grain,m):
    x=d["X"][grain][te];n=len(x);pr={"E":np.broadcast_to(m["E"],(n,J))}
    tX=np.clip((x-m["tmu"])/m["tsd"],-4,4)
    pr["T0"]=v1.probs(m["T0"],tX)
    clip={}
    for a,k in [("L0",0),("LS",4),("LG",6)]:
        _,pr[a],clip[a]=latprob(m[a],x[:,:k],m["ker"])
    b=d["yb"][te];vert=np.column_stack([-np.log(np.maximum(1e-15,pr[a][np.arange(n),b])) for a in MODELS])
    h=-np.log(m["h"][d["cells"][grain][te]])
    neg=np.column_stack([pr[a][:,:3].sum(1) for a in MODELS])
    need(np.isfinite(vert).all() and np.isfinite(h).all(),"score")
    return vert,h,neg,clip
def folds_for(d):
    ids=d["ids"];uid=sorted(set(ids),key=v1.digest);im={v:i%5 for i,v in enumerate(uid)}
    f=np.array([im[i] for i in ids])
    xy=d["xy"];x,y=Transformer.from_crs(4326,6933,always_xy=True).transform(xy[:,1,0],xy[:,1,1])
    rc=np.floor(np.column_stack([x,y])/2000).astype(int);sf=(rc[:,0]+2*rc[:,1])%3
    lon=np.deg2rad(xy[:,:,0]);lat=np.deg2rad(xy[:,:,1])
    xyz=6371000*np.stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)],axis=-1)
    ff={"individual":[(f!=i,f==i) for i in range(5)],"joint":[]}
    for s in range(3):
        loc=sf==s
        if not loc.any():continue
        dd=cKDTree(xyz[loc].reshape(-1,3)).query(xyz.reshape(-1,3))[0].reshape(-1,2)
        tr=(~loc)&(dd>500).all(1)
        for i in range(5):ff["joint"].append((tr&(f!=i),loc&(f==i)))
    return ff
def stats(V,H,N,actual,ids,grain):
    u=sorted(set(ids));W=np.array([V[ids==i].mean(0) for i in u]);hh=np.array([H[ids==i].mean() for i in u])
    nn=np.array([N[ids==i].mean(0) for i in u]);obs=np.array([actual[ids==i].mean() for i in u])
    rng=np.random.default_rng(20261203);b=rng.integers(len(u),size=(1999,len(u)))
    gains={}
    for a,z in [("E","LG"),("LS","LG"),("T0","LG"),("L0","LS"),("E","L0")]:
        v=W[:,MODELS.index(a)]-W[:,MODELS.index(z)];bb=v[b].mean(1)
        gains[a+"_minus_"+z]={"gain_nats":float(v.mean()),"interval":np.quantile(bb,[.025,.975]).tolist(),"positive":int((v>0).sum()),"individuals":len(u)}
    return {"vertical_loss":dict(zip(MODELS,W.mean(0).tolist())),"joint_loss":dict(zip(MODELS,(W.mean(0)+hh.mean()).tolist())),"horizontal_loss":float(hh.mean()),"horizontal_uniform_loss":float(np.log(len(grid(grain)["vel"]))),"negative_recorded_fraction":float(obs.mean()),"expected_negative_recorded":dict(zip(MODELS,nn.mean(0).tolist())),"contrasts":gains}
def validate(d,grain,sigma,ff):
    ids=d["ids"];report={};anchor=None
    for mode,folds in ff.items():
        V=np.full((len(ids),len(MODELS)),np.nan);H=np.full(len(ids),np.nan);N=V.copy();held=np.zeros(len(ids),bool);stops=Counter();rows=[]
        for tr,te in folds:
            if te.sum()<10 or tr.sum()<50 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (tr&te).any() and not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"fold leakage")
            try:m=fit(d,tr,grain,sigma);v,h,ng,cl=predict(d,te,grain,m)
            except ValueError as e:stops[str(e)]+=1;continue
            V[te]=v;H[te]=h;N[te]=ng;held[te]=True
            rows.append({"train":int(tr.sum()),"test":int(te.sum()),"train_ids":len(set(ids[tr])),"test_ids":len(set(ids[te])),"max_gradient":max(m[k]["gradient"] for k in ["T0","L0","LS","LG"]),"clipped_fraction":cl})
            if mode=="individual" and anchor is None:
                ti=np.flatnonzero(te);xy=d["xy"][ti,0];med=np.median(xy,axis=0);j=ti[np.argmin(np.linalg.norm(xy-med,axis=1))];anchor=(int(j),m)
        if not held.any():report[mode]={"status":"SUPPORT_STOP","stops":dict(stops)};continue
        o=stats(V[held],H[held],N[held],d["y"][held]<0,ids[held],grain)
        cov=float(held.mean());ni=len(set(ids[held]));eligible=(cov==1 if mode=="individual" else cov>=.7 and ni>=5)
        def gate(k):
            c=o["contrasts"][k]
            return bool(eligible and c["gain_nats"]>0 and c["interval"][0]>0 and c["positive"]>=math.ceil(2*c["individuals"]/3))
        report[mode]={"status":"SCORED" if eligible else "SCORED_SUPPORT_LIMITED","coverage":cov,"pairs":int(held.sum()),"individuals":ni,"folds":rows,"stops":dict(stops),**o,"LG_vs_E_pass":gate("E_minus_LG"),"terrain_pass":gate("LS_minus_LG")}
    return report,anchor
def land_labels(xy):
    out=np.full(len(xy),"unknown",dtype="U24");rec={}
    try:
        import shapefile
        import shapely
        from shapely.geometry import shape,box
        raw=wall.get("https://naturalearth.s3.amazonaws.com/10m_physical/ne_10m_land.zip",90);rec["sha256"]=hashlib.sha256(raw).hexdigest()
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            need(z.testzip() is None,"land zip CRC")
            ns=z.namelist();parts={ext:next(k for k in ns if k.lower().endswith("."+ext)) for ext in ["shp","shx","dbf"]}
            ver=[k for k in ns if "version" in k.lower()]
            rec["version"]=z.read(ver[0]).decode(errors="replace").strip() if ver else "unverified"
            rd=shapefile.Reader(**{k:io.BytesIO(z.read(v)) for k,v in parts.items()})
            lo=xy.min(0)-.1;hi=xy.max(0)+.1;bb=box(*lo,*hi)
            polys=[]
            for sh in rd.iterShapes():
                if sh.bbox[2]<lo[0] or sh.bbox[0]>hi[0] or sh.bbox[3]<lo[1] or sh.bbox[1]>hi[1]:continue
                geom=shapely.make_valid(shape(sh.__geo_interface__));g=geom.intersection(bb)
                if not g.is_empty:polys.append(g)
            geom=shapely.union_all(polys)
            inside=shapely.contains_xy(geom,xy[:,0],xy[:,1])
            out[:]="outside_mapped_land";out[inside]="mapped_land"
            rec["status"]="COARSE_LABEL_ONLY"
    except Exception as e:rec.update(status="MASK_UNAVAILABLE",error_type=type(e).__name__)
    return out,rec
def map_out(d,anchor,out,primary_status):
    j,m=anchor;g=d["grids"][2];vel=g["vel"];off=vel*d["dt"][j]
    xy=geocenter(np.repeat(d["xy"][j,0][None,:],len(vel),axis=0),off)
    sr={};gs=wall.raster_join(xy,"G",sr)[:,0]
    a=d["X"][2][j];X=np.column_stack([np.full(len(vel),a[0]),np.full(len(vel),a[1]),np.full(len(vel),a[2]),np.linalg.norm(vel,axis=1),np.full(len(vel),a[4]),gs-a[4]])
    good=np.isfinite(gs);lat,obs,_=latprob(m["LS"],X[:,:4],m["ker"])
    if good.any():lat[good],obs[good],_=latprob(m["LG"],X[good],m["ker"])
    L=m["h"][:,None]*lat;O=m["h"][:,None]*obs
    er=max(abs(L.sum()-1),abs(O.sum()-1),np.max(abs(L.sum(1)-m["h"])),np.max(abs(O.sum(1)-m["h"])))
    need(er<1e-12,"joint mass")
    labels,lr=land_labels(xy)
    with (out/"voxel_mass.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["kind","east_m","north_m","ground_egm2008_m","coarse_land_label","height_lo_m","height_hi_m","probability","model"])
        for typ,mat,bins in [("latent",L,LB),("recorded",O,OB)]:
            for i in range(len(vel)):
                for k in range(mat.shape[1]):w.writerow([typ,round(off[i,0],3),round(off[i,1],3),float(gs[i]) if good[i] else "",labels[i],float(bins[k]),float(bins[k+1]),float(mat[i,k]),"LG" if good[i] else "LS_fallback"])
    gi=np.flatnonzero(good)
    need(len(gi)>0,"no mapped candidate cells")
    i,k=np.meshgrid(gi,np.arange(K),indexing="ij");i=i.ravel();k=k.ravel();p=L[i,k]
    order=np.argsort(-p,kind="stable");n=int(np.searchsorted(np.cumsum(p[order]),.95*p.sum())+1);sel=order[:min(n,12000)]
    ii=i[sel];kk=k[sel];pv=p[sel];px=off[ii,0]/1000;py=off[ii,1]/1000;pz=gs[ii]+MID[kk]
    import plotly.graph_objects as go
    fig=go.Figure(go.Scatter3d(x=px,y=py,z=pz,mode="markers",marker=dict(size=3,color=np.log10(np.maximum(pv,1e-15)),colorscale="Viridis",opacity=.78,colorbar=dict(title="log10 cell mass")),customdata=np.column_stack([pv,MID[kk]]),hovertemplate="E=%{x:.2f} km<br>N=%{y:.2f} km<br>elev=%{z:.1f} m<br>relative height=%{customdata[1]:.1f} m<br>mass=%{customdata[0]:.7f}<extra></extra>"))
    fig.add_trace(go.Scatter3d(x=off[good,0]/1000,y=off[good,1]/1000,z=gs[good],mode="markers",marker=dict(size=1,color="gray",opacity=.35),name="mapped ground"))
    title="Latent height scenario, sigma=30m; spatial gate "+primary_status
    fig.update_layout(title=title,scene=dict(xaxis_title="East offset (km)",yaxis_title="North offset (km)",zaxis_title="Elevation (m EGM2008)",aspectmode="manual",aspectratio=dict(x=1,y=1,z=.55)),margin=dict(l=0,r=0,b=0,t=45))
    fig.write_html(out/"voxel_view.html",include_plotlyjs=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig=plt.figure(figsize=(9,7));ax=fig.add_subplot(projection="3d");o=np.argsort(pv)
    sc=ax.scatter(px[o],py[o],pz[o],c=np.log10(np.maximum(pv[o],1e-15)),s=7,alpha=.75)
    ax.scatter(off[good,0]/1000,off[good,1]/1000,gs[good],s=1,c="gray",alpha=.25)
    ax.set(xlabel="E offset (km)",ylabel="N offset (km)",zlabel="Elevation (m EGM2008)",title=title);fig.colorbar(sc,ax=ax,shrink=.6,label="log10 cell mass")
    fig.savefig(out/"voxel_view.png",dpi=160,bbox_inches="tight");plt.close(fig)
    return {"grid_cells":len(vel),"latent_rows":int(L.size),"recorded_rows":int(O.size),"latent_mass":float(L.sum()),"recorded_mass":float(O.sum()),"normalization_error":float(er),"latent_below_zero_mass":0.,"recorded_below_zero_mass":float(O[:,:3].sum()),"unlocated_ground_mass":float(m["h"][~good].sum()),"plotted_mass":float(pv.sum()),"plotted_points":len(pv),"horizontal_cell_width_m":float(d["dt"][j]*2),"land_mass":{k:float(m["h"][labels==k].sum()) for k in sorted(set(labels))},"terrain_receipt":sr,"land_receipt":lr}
def selftest():
    ker=kernel(30);need(np.all(ker[:3].sum(0)>0),"recorded negative mass")
    rng=np.random.default_rng(237);X=rng.normal(size=(1000,1));w=np.ones(len(X))/len(X)
    p=softmax(np.linspace(1,-1,K)[None,:]+1.3*X*TILT,axis=1);o=p@ker.T
    y=np.array([rng.choice(J,p=a) for a in o]);theta=rng.normal(0,.1,K)
    f,g=latent_fg(theta,X,ker[y],w);fd=[]
    for i in range(len(theta)):
        v=np.zeros_like(theta);v[i]=1e-5;fd.append((latent_fg(theta+v,X,ker[y],w)[0]-latent_fg(theta-v,X,ker[y],w)[0])/2e-5)
    err=float(np.max(abs(g-fd)));need(err<1e-7,"latent finite difference")
    m=fit_lat(X,y,w,ker);need(m["b"][0]>.2,"synthetic positive recovery")
    p,o,c=latprob(m,X,ker);need(np.all(p>=0) and o[:,:3].sum()>0,"synthetic mass")
    return {"gradient_fd_error":err,"synthetic_tilt":float(m["b"][0]),"kernel_column_sum_error":float(np.max(abs(ker.sum(0)-1)))}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=["hypsignathus","phyllostomus_2023","eidolon"],required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    r={"panel":a.panel,"status":"START","estimand":"conditional GPS endpoint distribution; nonnegative latent height scenario above modeled surface with assumed error"}
    try:
        r["synthetic"]=selftest();d,s=prep(a.panel,r);r["status"]=s
        if d is not None:
            ff=folds_for(d);r["settings"]=[]
            for name,grain,sigma in SETTINGS:
                rr,anchor=validate(d,grain,sigma,ff);r["settings"].append({"name":name,"grain":grain,"sigma":sigma,"validation":rr})
                if name=="primary":
                    primary_anchor=anchor;primary_joint=rr.get("joint",{}).get("LG_vs_E_pass",False)
            r["robust_joint"]=all(x["validation"].get("joint",{}).get("LG_vs_E_pass",False) and x["validation"].get("individual",{}).get("LG_vs_E_pass",False) for x in r["settings"])
            if primary_anchor is not None:
                r["map"]=map_out(d,primary_anchor,a.out,"PASS" if primary_joint else "FAIL")
                r["status"]="V2_MAP_GENERATED"
            else:r["status"]="VALIDATION_SUPPORT_STOP"
    except Exception as e:r.update(status="SOURCE_MODEL_OR_MAP_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    v1.write(a.out/"receipt.json",r)
    print("GPS_3D_V2_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
