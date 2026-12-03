#!/usr/bin/env python3
"""V9: duration-shared t4 endpoint height models, held-horizon and joint-cell scores."""
import argparse,json,csv,math
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.special import stdtr,gammaln,logsumexp
from scipy.optimize import minimize,minimize_scalar
from scipy.ndimage import gaussian_filter
import v7_temporal as v7
import v8_geometry as v8
v1=v7.v1;v2=v7.v2;wall=v1.wall;need=v1.need
H=np.array([300.,600.,1200.]);U=np.log2(H/600);NU=4.
BINS=v1.BINS;J=len(BINS)-1
PANELS=v8.PANELS
MODELS=["C","S","D","Q0","QG"]
IMODELS=["C","S","M","Q0","QG"]
CONST=.5*np.log(NU*np.pi)+gammaln(NU/2)-gammaln((NU+1)/2)
RIDGE=.01/100**2
def nll(loc,sd,y):
    e=(y-loc)/sd
    return np.log(sd)+CONST+(NU+1)/2*np.log1p(e*e/NU)
def probs(loc,sd):
    loc=np.asarray(loc);sd=np.broadcast_to(sd,loc.shape)
    p=np.diff(stdtr(NU,(BINS[None,:]-loc[:,None])/sd[:,None]),axis=1)
    need(np.min(p)>-1e-12,"cdf mass")
    p=np.maximum(0,p)*(1-1e-8)+1e-8/J
    p/=p.sum(1)[:,None]
    need(np.max(abs(p.sum(1)-1))<1e-12,"probability normalization")
    return p
def design(x,u,mu,sd,interaction):
    z=np.clip((x-mu)/sd,-4,4)
    return np.column_stack([np.ones(len(x)),u,z,*[u*z[:,j] for j in interaction]])
def objective(theta,X,V,y,w):
    b=theta[:-2];ls=V@theta[-2:];sd=np.exp(ls);z=(y-X@b)/sd
    val=float(w@(ls+(NU+1)/2*np.log1p(z*z/NU)))+.5*RIDGE*float(b[1:]@b[1:])
    g=-X.T@(w*(NU+1)*z/((NU+z*z)*sd));g[1:]+=RIDGE*b[1:]
    gs=V.T@(w*(1-(NU+1)*z*z/(NU+z*z)))
    return val,np.r_[g,gs]
def shared(x,y,u,ids,interaction):
    w=v1.wt(ids);mu=w@x;sd=np.sqrt(w@((x-mu)**2));sd[sd<1e-9]=1
    X=design(x,u,mu,sd,interaction);V=np.column_stack([(1-u)/2,(1+u)/2])
    # deterministic weighted least squares initialization only on training rows
    b=np.linalg.lstsq(X*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=1e-9)[0]
    ls=np.log(np.clip(np.median(abs(y-X@b))*1.5,10,500))
    start=np.r_[b,ls,ls]
    f=lambda t:objective(t,X,V,y,w)
    opt=minimize(f,start,jac=True,method="L-BFGS-B",bounds=[(None,None)]*len(b)+[(np.log(5),np.log(1000))]*2,options={"maxiter":2000,"ftol":1e-12,"gtol":1e-7})
    need(opt.success and np.isfinite(opt.x).all(),"shared optimizer")
    _,g=f(opt.x)
    for i in [-2,-1]:
        if opt.x[i]<=np.log(5)+1e-7:g[i]=min(0,g[i])
        if opt.x[i]>=np.log(1000)-1e-7:g[i]=max(0,g[i])
    err=float(np.max(abs(g)));need(err<.002,"shared gradient")
    return {"mu":mu,"sd":sd,"b":opt.x[:-2],"ls":opt.x[-2:],"interaction":tuple(interaction),"gradient":err}
def spredict(m,x,u):
    u=np.broadcast_to(u,len(x));X=design(x,u,m["mu"],m["sd"],m["interaction"])
    V=np.column_stack([(1-u)/2,(1+u)/2])
    return X@m["b"],np.exp(V@m["ls"])
def d_predict(m,x):
    mu,sd,p=m;z=np.clip((x-mu)/sd,-4,4)
    loc=p["b"][0]+((z-p["mu"])/p["scale"])@p["b"][1:]
    return loc,np.full(len(x),p["sd"])
def scale_fit(e,ids):
    w=v1.wt(ids)
    f=lambda l:float(w@nll(np.zeros(len(e)),np.exp(l),e))
    opt=minimize_scalar(f,method="bounded",bounds=(np.log(5),np.log(1000)),options={"xatol":1e-9})
    need(opt.success and np.isfinite(opt.fun),"fixed-scale fit")
    return float(np.exp(opt.x))
def inputs(d,D,G):
    L=np.log1p(D);P=d["Z"][:,1]-d["G"][:,1];Y=d["Z"][:,2:]-d["G"][:,1,None]
    X=np.stack([np.column_stack([d["B"],L[:,h],L[:,h]**2,P,G[:,h]]) for h in range(3)],axis=1)
    return X,Y
def fit_shared_rows(X,Y,ids,tr,hs,interaction):
    x=X[tr][:,hs,:].reshape(-1,X.shape[-1]);y=Y[tr][:,hs].reshape(-1)
    u=np.tile(U[hs],int(tr.sum()));i=np.repeat(ids[tr],len(hs))
    return shared(x,y,u,i,interaction)
def grid():
    a=np.arange(-64.,65.,4.);x,y=np.meshgrid(a,a,indexing="ij")
    mask=np.hypot(np.maximum(abs(x)-2,0),np.maximum(abs(y)-2,0))<=63
    ix,iy=np.nonzero(mask);idx=np.full(mask.shape,-1,int);idx[mask]=np.arange(mask.sum())
    return {"a":a,"mask":mask,"ix":ix,"iy":iy,"idx":idx,"vel":np.column_stack([x[mask],y[mask]])}
def cell_data(d,r):
    g=grid();xy=d["xy"];n=len(xy);lon=np.repeat(xy[:,1,0],3);lat=np.repeat(xy[:,1,1],3)
    az,_,dd=v2.GEO.inv(lon,lat,xy[:,2:,0].ravel(),xy[:,2:,1].ravel())
    v=np.column_stack([np.sin(np.deg2rad(az)),np.cos(np.deg2rad(az))])* (dd/np.tile(H,n))[:,None]
    ij=np.floor(v/4+.5).astype(int)+16
    inside=(ij>=0).all(1)&(ij<33).all(1);cell=np.full(len(ij),-1,int)
    cell[inside]=g["idx"][ij[inside,0],ij[inside,1]]
    need((cell>=0).all(),"V7 nominal speed outside frozen grid")
    cell=cell.reshape(n,3);off=g["vel"][cell]*H[None,:,None];centers=v2.geocenter(np.repeat(xy[:,1,:],3,axis=0),off.reshape(-1,2))
    u,inv=np.unique(centers,axis=0,return_inverse=True)
    r["candidate_terrain_tiles"]=len({tuple(x) for x in np.floor(u).astype(int)})
    if r["candidate_terrain_tiles"]>30:return None,"TILE_BUDGET_STOP"
    sr={};gg=wall.raster_join(u,"G",sr)[:,0][inv].reshape(n,3);r["terrain"]=sr
    finite=np.isfinite(gg).all(1);r["complete_anchors"]=int(finite.sum());r["coverage"]=float(finite.mean())
    if finite.mean()<.8:return None,"CELL_TERRAIN_SUPPORT_STOP"
    c=Counter(d["ids"][finite]);keep=finite&np.isin(d["ids"],[i for i,k in c.items() if k>=10])
    r.update(eligible_anchors=int(keep.sum()),eligible_individuals=len(set(d["ids"][keep])),grid_cells=len(g["vel"]))
    if keep.sum()<150 or len(set(d["ids"][keep]))<8:return None,"CELL_INDIVIDUAL_SUPPORT_STOP"
    dist=np.linalg.norm(off,axis=2);G=gg-d["G"][:,1,None]
    r["center_ground_rmse_m"]=np.sqrt(np.mean((gg[keep]-d["G"][keep,2:])**2,axis=0)).tolist()
    X,Y=inputs(d,dist,G)
    yb=np.searchsorted(BINS,Y,side="right")-1;need((yb>=0).all() and (yb<J).all(),"bin index")
    return {"grid":g,"cell":cell,"X":X,"Y":Y,"yb":yb,"keep":keep},"READY"
def horizontal(cell,tr,ids):
    g=cell["grid"];w=v1.wt(ids[tr]);hh=[];ee=[]
    for h in range(3):
        hist=np.zeros(g["mask"].shape);c=cell["cell"][tr,h]
        np.add.at(hist,(g["ix"][c],g["iy"][c]),w)
        p=gaussian_filter(hist,1,mode="constant")[g["mask"]];p=.95*p/p.sum()+.05/len(p)
        e=np.bincount(cell["yb"][tr,h],weights=w,minlength=J)+.01;e/=e.sum()
        need(abs(p.sum()-1)<1e-12 and abs(e.sum()-1)<1e-12,"horizontal/empirical mass")
        hh.append(p);ee.append(e)
    return np.array(hh),np.array(ee)
def fit_all(X,Y,ids,tr):
    c=fit_shared_rows(X,Y,ids,tr,[0,1,2],());s=fit_shared_rows(X,Y,ids,tr,[0,1,2],(6,7))
    ci=fit_shared_rows(X,Y,ids,tr,[0,2],());si=fit_shared_rows(X,Y,ids,tr,[0,2],(6,7))
    dd=[v7.model(np.ascontiguousarray(X[:,h,:])[tr],np.ascontiguousarray(Y[:,h])[tr],ids[tr]) for h in range(3)]
    fixed=np.array([[scale_fit(Y[tr,h]-X[tr,h,6]-(X[tr,h,7] if g else 0),ids[tr]) for h in range(3)] for g in [False,True]])
    return dict(C=c,S=s,CI=ci,SI=si,D=dd,fixed=fixed)
def infer(fit,X,Y,te,cell=None,hp=None,ep=None):
    n=int(te.sum());names=MODELS+(["E"] if cell is not None else [])
    inter=IMODELS+(["E"] if cell is not None else [])
    V=np.full((n,3,len(names)),np.nan);A=V.copy();B=V.copy()
    VI=np.full((n,len(inter)),np.nan);AI=VI.copy();BI=VI.copy()
    for h in range(3):
        x=X[te,h];y=Y[te,h];u=U[h]
        ps=[spredict(fit[k],x,u) for k in ["C","S"]]+[d_predict(fit["D"][h],x)]
        ps +=[(x[:,6]+(x[:,7] if j else 0),np.full(n,fit["fixed"][j,h])) for j in range(2)]
        for j,(loc,sd) in enumerate(ps):
            V[:,h,j]=nll(loc,sd,y);A[:,h,j]=abs(y-loc)
            if cell is not None:B[:,h,j]=-np.log(probs(loc,sd)[np.arange(n),cell["yb"][te,h]])
        if cell is not None:B[:,h,-1]=-np.log(ep[h,cell["yb"][te,h]])
    x=X[te,1];y=Y[te,1]
    ps=[spredict(fit[k],x,0) for k in ["CI","SI"]]
    a,b=[d_predict(fit["D"][h],x) for h in [0,2]]
    for j,(loc,sd) in enumerate(ps):
        VI[:,j]=nll(loc,sd,y);AI[:,j]=abs(y-loc)
        if cell is not None:BI[:,j]=-np.log(probs(loc,sd)[np.arange(n),cell["yb"][te,1]])
    VI[:,2]=-(np.logaddexp(-nll(*a,y),-nll(*b,y))-np.log(2))
    AI[:,2]=abs(y-(a[0]+b[0])/2)
    if cell is not None:BI[:,2]=-np.log(((probs(*a)+probs(*b))/2)[np.arange(n),cell["yb"][te,1]])
    for j in range(2):
        loc=x[:,6]+(x[:,7] if j else 0);sd=np.full(n,np.sqrt(fit["fixed"][j,0]*fit["fixed"][j,2]))
        VI[:,j+3]=nll(loc,sd,y);AI[:,j+3]=abs(y-loc)
        if cell is not None:BI[:,j+3]=-np.log(probs(loc,sd)[np.arange(n),cell["yb"][te,1]])
    out={"nll":V[:,:,:5],"mae":A[:,:,:5],"interp_nll":VI[:,:5],"interp_mae":AI[:,:5]}
    if cell is not None:
        BI[:,-1]=-np.log(((ep[0]+ep[2])/2)[cell["yb"][te,1]])
        k=cell["cell"][te];hv=np.column_stack([-np.log(hp[h,k[:,h]]) for h in range(3)])
        pooled=hp.mean(0);hvpool=-np.log(pooled[k]);unif=np.full_like(hv,np.log(hp.shape[1]))
        hi=-np.log(((hp[0]+hp[2])/2)[k[:,1]])
        out.update(bin=B,joint=B+hv[:,:,None],interp_bin=BI,interp_joint=BI+hi[:,None],horizontal=np.stack([hv,hvpool,unif],axis=2),interp_horizontal=np.column_stack([hi,hv[:,1]]))
    need(all(np.isfinite(x).all() for x in out.values()),"finite held scores")
    return out
def summaries(a,names,boot):
    # a is animal x horizon x model or animal x model
    def gain(x):
        return {"gain":float(x.mean()),"interval":np.quantile(x[boot].mean(1),[.025,.975]).tolist(),"positive":int((x>0).sum()),"individuals":len(x)}
    if a.ndim==3:
        mean=a.mean(1);by={str(int(h)):dict(zip(names,a[:,i].mean(0).tolist())) for i,h in enumerate(H)}
    else:mean=a;by=None
    pairs=[("C","S"),("D" if "D" in names else "M","S"),("Q0","S"),("QG","S")]
    if "E" in names:pairs.append(("E","S"))
    out={"loss":dict(zip(names,mean.mean(0).tolist())),"gains":{x+"_minus_"+y:gain(mean[:,names.index(x)]-mean[:,names.index(y)]) for x,y in pairs}}
    if by is not None:out["by_horizon"]=by
    return out
def evaluate(d,X,Y,mask,old,cell=None):
    ids=d["ids"];out={};anchor=None
    for mode,ff in v7.folds(d).items():
        held=np.zeros(len(ids),bool);store={};rows=[];stops=Counter()
        for f,(tr,te) in enumerate(ff):
            tr=tr&mask;te=te&mask
            if tr.sum()<50 or te.sum()<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"held leakage")
            try:
                fit=fit_all(X,Y,ids,tr)
                hp,ep=horizontal(cell,tr,ids) if cell is not None else (None,None)
                values=infer(fit,X,Y,te,cell,hp,ep)
            except ValueError as e:stops[str(e)[:100]]+=1;continue
            for k,z in values.items():
                if k not in store:store[k]=np.full((len(ids),*z.shape[1:]),np.nan)
                store[k][te]=z
            held[te]=True
            # Standardized slope with respect to standardized prior/terrain for unclipped values.
            m=fit["S"];slopes=np.array([[m["b"][2+j]+u*m["b"][-2+(j-6)] for j in [6,7]] for u in U])
            rows.append({"fold":f,"train":int(tr.sum()),"test":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te])),"S_standardized_P_G_slopes":slopes.tolist(),"S_scales_m":np.exp(np.interp(U,[-1,1],m["ls"])).tolist(),"max_gradient":max(fit[k]["gradient"] for k in ["C","S","CI","SI"])})
            if cell is not None and mode=="individual" and anchor is None:
                ix=np.flatnonzero(te);xy=d["xy"][ix,1];j=ix[np.argmin(np.linalg.norm(xy-np.median(xy,axis=0),axis=1))]
                anchor=(int(j),fit,tr.copy(),hp,ep)
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops)};continue
        uid=sorted(set(ids[held]));grp=[held&(ids==i) for i in uid]
        avg=lambda z:np.array([z[g].mean(0) for g in grp])
        rng=np.random.default_rng(20261203);boot=rng.integers(len(uid),size=(1999,len(uid)))
        results={}
        for k,z in store.items():
            if k=="horizontal":
                a=avg(z);results[k]={"models":["duration","pooled","uniform"],"loss_by_horizon":a.mean(0).tolist()}
            elif k=="interp_horizontal":
                results[k]={"models":["5_20_interpolated","trained10_oracle"],"loss":avg(z).mean(0).tolist()}
            else:
                names=IMODELS if k.startswith("interp") else MODELS
                if k in ["bin","joint","interp_bin","interp_joint"]:names=names+["E"]
                results[k]=summaries(avg(z),names,boot)
        cov=float(held.sum()/mask.sum());support=cov==1 if mode=="individual" else cov>=.7 and len(uid)>=5
        metric="joint" if cell is not None else "nll";im="interp_joint" if cell is not None else "interp_nll"
        p=results[metric]["gains"];q=results[im]["gains"]
        def positive(x):return x["gain"]>0 and x["interval"][0]>0 and x["positive"]>=math.ceil(2*len(uid)/3)
        sup=positive(p["C_minus_S"]);ni=p["D_minus_S"]["interval"][0]>=-.02
        ic=positive(q["C_minus_S"]);imix=positive(q["M_minus_S"])
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_LIMITED","coverage":cov,"anchors":int(held.sum()),"individuals":len(uid),"scores":results,"superiority_C":bool(sup),"noninferiority_D":bool(ni),"interp_superiority_C":bool(ic),"interp_superiority_M":bool(imix),"gate":bool(support and sup and ni and ic and imix),"folds":rows,"stops":dict(stops)}
        if cell is None:
            prev=old["distance_adjusted"][mode]
            same=[x["fold"] for x in rows]==[x["fold"] for x in prev.get("folds",[])] and int(held.sum())==prev.get("pairs")
            out[mode]["V8_D_fold_support_same"]=same
            if same:
                err=max(abs(results["nll"]["by_horizon"][str(int(h))]["D"]-prev["nll"]["loss"][str(int(h))]["PG"]) for h in H)
                out[mode]["V8_D_max_error"]=err
                if err>=1e-7:
                    out[mode]["gate"]=False
                    out[mode]["status"]="REPLAY_QC_STOP"
                    out[mode]["V8_D_expected"]={str(int(h)):prev["nll"]["loss"][str(int(h))]["PG"] for h in H}
    return out,anchor
def interp_prob(a,t):
    u=np.log2(t/600);need(-1<=u<=1,"duration range")
    i=0 if u<=0 else 1;f=u-U[i]
    p=(1-f)*a[i]+f*a[i+1]
    need(abs(p.sum()-1)<1e-12 and p.min()>=0,"interpolated probability")
    return p
def map_out(d,cell,anchor,out,passed):
    j,fit,tr,hp,ep=anchor;g=cell["grid"];vel=g["vel"];prior=d["Z"][j,1]-d["G"][j,1]
    X,Y=cell["X"],cell["Y"];fallback=fit_shared_rows(X[:,:,:7],Y,d["ids"],tr,[0,1,2],(6,))
    periods=[300,600,900,1200];maps={};report={}
    with (out/"voxel_mass.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["duration_s","east_m","north_m","ground_relative_start_m","recorded_height_lo_relative_start_m","recorded_height_hi_relative_start_m","probability","surface_model"])
        for t in periods:
            off=vel*t;xy=v2.geocenter(np.repeat(d["xy"][j,1][None,:],len(vel),axis=0),off)
            rr={};gs=wall.raster_join(xy,"G",rr)[:,0];dg=gs-d["G"][j,1];good=np.isfinite(dg);need(good.any(),"map ground support")
            D=np.linalg.norm(off,axis=1);L=np.log1p(D)
            base=np.column_stack([np.broadcast_to(d["B"][j],(len(vel),4)),L,L*L,np.full(len(vel),prior)])
            u=np.log2(t/600);loc,sd=spredict(fallback,base,u)
            loc[good],sd[good]=spredict(fit["S"],np.column_stack([base[good],dg[good]]),u)
            h=interp_prob(hp,t);mass=h[:,None]*probs(loc,sd);err=max(abs(mass.sum()-1),np.max(abs(mass.sum(1)-h)))
            need(err<1e-12,"joint map mass")
            for i in range(len(vel)):
                for k in range(J):w.writerow([t,round(off[i,0],3),round(off[i,1],3),float(dg[i]) if good[i] else "",float(BINS[k]),float(BINS[k+1]),float(mass[i,k]),"S" if good[i] else "prior_fallback"])
            maps[t]=(off,dg,mass,good)
            report[str(t)]={"mass":float(mass.sum()),"horizontal_cell_width_m":4*t,"normalization_error":float(err),"unlocated_ground_mass":float(h[~good].sum()),"negative_relative_start_mass":float(mass[:,:3].sum()),"recorded_below_local_mapped_ground_mass":float(h[good]@stdtr(NU,(dg[good]-loc[good])/sd[good])),"height_marginal":mass.sum(0).tolist(),"terrain_receipt":rr,"duration_interpolated":t==900}
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    title="Nominal-duration recorded-height endpoint distributions; gate "+("PASS" if passed else "FAIL")
    view=make_subplots(rows=2,cols=2,specs=[[{"type":"scene"},{"type":"scene"}],[{"type":"scene"},{"type":"scene"}]],subplot_titles=[f"{t//60} min"+(" (unvalidated interpolation)" if t==900 else "") for t in periods])
    fig=plt.figure(figsize=(12,10))
    for a,t in enumerate(periods):
        off,dg,mass,good=maps[t];ii,kk=np.meshgrid(np.flatnonzero(good),np.arange(1,J-1),indexing="ij");ii=ii.ravel();kk=kk.ravel()
        p=mass[ii,kk];order=np.argsort(-p,kind="stable");n=int(np.searchsorted(np.cumsum(p[order]),.95*p.sum())+1);sel=order[:min(n,12000)]
        x=off[ii[sel],0]/1000;y=off[ii[sel],1]/1000;z=(BINS[kk[sel]]+BINS[kk[sel]+1])/2;pv=p[sel];v=np.log10(np.maximum(pv,1e-15));report[str(t)]["plotted_mass"]=float(pv.sum())
        rr=a//2+1;cc=a%2+1
        view.add_trace(go.Scatter3d(x=x,y=y,z=z,mode="markers",marker=dict(size=3,color=v,colorscale="Viridis",cmin=-7,cmax=-1,showscale=a==3,colorbar=dict(title="log10 cell mass")),showlegend=False),row=rr,col=cc)
        view.add_trace(go.Scatter3d(x=off[good,0]/1000,y=off[good,1]/1000,z=dg[good],mode="markers",marker=dict(size=1,color="gray",opacity=.3),showlegend=False),row=rr,col=cc)
        ax=fig.add_subplot(2,2,a+1,projection="3d");o=np.argsort(v);sc=ax.scatter(x[o],y[o],z[o],c=v[o],vmin=-7,vmax=-1,s=6,alpha=.75);ax.scatter(off[good,0]/1000,off[good,1]/1000,dg[good],s=1,c="gray",alpha=.3);ax.set(xlabel="E offset (km)",ylabel="N offset (km)",zlabel="Recorded height rel. start (m)",title=f"{t//60} min"+(" scenario" if t==900 else ""));fig.colorbar(sc,ax=ax,shrink=.55)
    for i in range(1,5):
        view.update_layout(**{("scene" if i==1 else "scene"+str(i)):dict(xaxis_title="E offset km",yaxis_title="N offset km",zaxis_title="Height relative start m")})
    view.update_layout(title=title,margin=dict(l=0,r=0,b=0,t=85));view.write_html(out/"voxel_view.html",include_plotlyjs=True)
    fig.suptitle(title);fig.savefig(out/"voxel_view.png",dpi=160,bbox_inches="tight");plt.close(fig)
    return {"grid_cells":len(vel),"csv_rows":4*len(vel)*J,"distributions":report,"integrated_gate":bool(passed),"reference":"recorded elevation relative to start modeled ground; not AGL"}
def selftest():
    from scipy.stats import t
    rng=np.random.default_rng(19);x=rng.normal(size=(360,8));u=np.tile(U,120);ids=np.repeat(np.arange(12),30)
    y=20+(30-15*u)*x[:,6]+(15+10*u)*x[:,7]+rng.standard_t(4,size=len(x))*8
    m=shared(x,y,u,ids,(6,7));need(m["b"][-2]<-5 and m["b"][-1]>3,"synthetic interaction")
    w=v1.wt(ids);X=design(x,u,m["mu"],m["sd"],(6,7));V=np.column_stack([(1-u)/2,(1+u)/2]);th=np.r_[m["b"],m["ls"]];val,g=objective(th,X,V,y,w);fd=[]
    for i in range(len(th)):
        e=np.zeros(len(th));e[i]=1e-5;fd.append((objective(th+e,X,V,y,w)[0]-objective(th-e,X,V,y,w)[0])/2e-5)
    err=float(np.max(abs(g-fd)));need(err<1e-7,"gradient finite differences")
    loc,sd=spredict(m,x,u);er=float(np.max(abs(nll(loc,sd,y)+t.logpdf(y,4,loc=loc,scale=sd))));need(er<1e-10,"density replay")
    p=probs(loc,sd);need(np.max(abs(p.sum(1)-1))<1e-12,"synthetic bins")
    return {"gradient_error":err,"density_error":er,"interaction_signs":m["b"][-2:].tolist()}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=PANELS,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==a.panel)
    r={"panel":a.panel,"taxon":s["taxon"],"status":"START","primary_terrestrial_HAE":s["datum"]=="ellipsoid" and not s.get("marine_control",False)}
    try:
        r["synthetic"]=selftest();sr={};d,status=v7.prep(s,sr);need(d is not None,"V7 prep "+status)
        old=json.loads((v1.HERE/("v8_"+a.panel+"_receipt.json")).read_text());old7=json.loads((v1.HERE/("v7_"+a.panel+"_receipt.json")).read_text())
        need(sr["raw_sha256"]==old["raw_sha256"] and sr["eligible_anchors"]==old["eligible_anchors"] and sr["eligible_individuals"]==old["eligible_individuals"] and sr["anchor_attrition"]==old7["anchor_attrition"] and np.max(abs(np.asarray(sr["delta_terrain_sd_m"])-old7["delta_terrain_sd_m"]))<1e-8,"V7/V8 replay")
        r.update(source_replay=True,raw_sha256=sr["raw_sha256"],eligible_anchors=len(d["ids"]),eligible_individuals=len(set(d["ids"])))
        D,L,_=v8.geometry(d);X,Y=inputs(d,D,d["dG"]);mask=np.ones(len(d["ids"]),bool)
        r["exact"],_=evaluate(d,X,Y,mask,old)
        r["integrated_gate"]=False
        if r["primary_terrestrial_HAE"]:
            sr={};cell,st=cell_data(d,sr);r["cell_support"]={**sr,"status":st}
            if cell is not None:
                r["discrete"],anchor=evaluate(d,cell["X"],cell["Y"],cell["keep"],old,cell)
                r["integrated_gate"]=all(r[stage].get(mode,{}).get("gate",False) for stage in ["exact","discrete"] for mode in ["individual","joint"])
                if a.panel=="eidolon" and anchor is not None and r["discrete"]["individual"]["status"]=="SCORED":
                    r["map"]=map_out(d,cell,anchor,a.out,r["integrated_gate"])
        r["status"]="DURATION_MODEL_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:200])
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n",encoding="utf8");print("GPS_3D_V9_RESULT "+payload,flush=True)
if __name__=="__main__":main()
