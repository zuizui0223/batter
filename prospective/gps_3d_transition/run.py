#!/usr/bin/env python3
"""Normalized three-dimensional GPS endpoint distributions, conditional on moving steps."""
import argparse,csv,hashlib,io,json,math,sys
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from scipy.optimize import minimize
from scipy.ndimage import gaussian_filter
from scipy.special import stdtr
from scipy.spatial import cKDTree
from pyproj import Transformer
HERE=Path(__file__).resolve().parent
SRC=HERE.parent/"macro_community_fd/wing_call_transfer/functional_layer_manuscript/gps_reference_planes"
sys.path.insert(0,str(SRC))
import source_preflight as pre
import wall_to_wall as wall
import arcgis_wall_to_wall  # replaces C transport only, original numeric ETH map
PANELS={"hypsignathus":(300,15,1372),"phyllostomus_2023":(60,3,2576)}
BINS=np.array([-np.inf,-100,-50,0,50,100,150,200,300,500,np.inf])
LABELS=["below_-100","-100_-50","-50_0","0_50","50_100","100_150","150_200","200_300","300_500","above_500"]
MODELS=["U","H","S","G","GC"]
NU=4.
GRID=np.arange(-60,61,4,dtype=float)
VX,VY=np.meshgrid(GRID,GRID,indexing="ij")
MIND=np.hypot(np.maximum(abs(VX)-2,0),np.maximum(abs(VY)-2,0))
MAXD=np.hypot(abs(VX)+2,abs(VY)+2)
MASK=(MIND<=60)&(MAXD>=2)
IX,IY=np.nonzero(MASK); NV=len(IX); INDEX=np.full(MASK.shape,-1,int);INDEX[IX,IY]=np.arange(NV)
VEL=np.column_stack([GRID[IX],GRID[IY]])
def need(x,msg):
    if not x:raise ValueError(msg)
def write(path,x):
    path.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n",encoding="utf8")
def digest(x):return hashlib.sha256(str(x).encode()).hexdigest()
def wt(ids):
    c=Counter(ids);w=np.array([1/(len(c)*c[i]) for i in ids]);need(abs(w.sum()-1)<1e-10,"weights");return w
def source(panel,r):
    lag,tol,expected=PANELS[panel]
    s=next(x for x in json.loads((SRC/"sources.json").read_text())["sources"] if x["id"]==panel)
    need(s["datum"]=="ellipsoid" and s["height"]=="height-above-ellipsoid","HAE required")
    raw=wall.get(s["url"],180);inv=pre.inventory(raw,s)
    need(inv["counts"]["nonoverlapping_movement_candidate_pairs"]==expected,"original pair count replay")
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig"),newline=""))
    cols={pre.norm(k):k for k in reader.fieldnames}
    def val(a,k):return a.get(cols.get(pre.norm(k),""),"") or ""
    by=defaultdict(list)
    for a in reader:
        if val(a,"visible").strip().lower() in pre.FALSE or any(val(a,k).strip().lower() in pre.TRUE for k in ("algorithm-marked-outlier","manually-marked-outlier","import-marked-outlier")):continue
        who=val(a,s["iid"]).strip();t=pre.time(val(a,s["time"]))
        x,y=(pre.number(val(a,k)) for k in s["xy"]);z=val(a,s["height"])
        if not pre.present(who) or t is None or x is None or y is None or not(-180<=x<=180 and -90<=y<=90) or not pre.present(z):continue
        by[who].append((t,x,y,z))
    pairs=[];old=0
    for who,seq in sorted(by.items()):
        seq.sort();dup=Counter(a[0] for a in seq);k=0
        while k+1<len(seq):
            a,b=seq[k:k+2];dt=(b[0]-a[0]).total_seconds()
            if dup[a[0]]==dup[b[0]]==1 and 0<dt<=1800 and 2<=pre.distance(a[1:3],b[1:3])/dt<=60:
                old+=1;k+=2
                if abs(dt-lag)<=tol:pairs.append((who,a,b,dt))
            else:k+=1
    need(old==expected,"source replay")
    r.update(raw_sha256=inv["sha256"],raw_rows=inv["rows"],source_counts=inv["counts"],quality_columns=inv["quality_columns"],source_date=[inv["date_start"],inv["date_end"]],old_pairs=old,interval_pairs=len(pairs),lag_seconds=lag,tolerance_seconds=tol)
    need(len(pairs)>0,"no native interval pairs")
    xy=np.array([[a[1:3],b[1:3]] for _,a,b,_ in pairs],float)
    z=np.array([[pre.number(a[3]),pre.number(b[3])] for _,a,b,_ in pairs],float)
    ids=np.array([who for who,*_ in pairs]);times=np.array([a[0].timestamp() for _,a,_,_ in pairs]);dt=np.array([d for *_,d in pairs],float)
    valid=np.isfinite(z).all(1)
    r["nonfinite_height_pairs"]=int((~valid).sum())
    return xy[valid],z[valid],ids[valid],times[valid],dt[valid]
def xy_projection(xy):
    lon,lat=np.median(xy.reshape(-1,2),axis=0)
    zone=min(60,max(1,int((lon+180)//6)+1));epsg=(32600 if lat>=0 else 32700)+zone
    fwd=Transformer.from_crs(4326,epsg,always_xy=True);rev=Transformer.from_crs(epsg,4326,always_xy=True)
    a,b=fwd.transform(xy[:,:,0],xy[:,:,1]);p=np.stack([a,b],axis=-1)
    return p,rev,epsg
def surface(xy,r):
    # exact deduplication of geographic queries, no imputation of map failures
    u,i=np.unique(xy,axis=0,return_inverse=True);r["query_unique"]=len(u)
    need(len({tuple(v) for v in np.floor(u).astype(int)})<=30,"DEM tile budget")
    g=wall.raster_join(u,"G",r)[:,0];c=wall.raster_join(u,"C",r)[:,0]
    return g[i],c[i]
def prepare(panel,r):
    xy,z,ids,t,dt=source(panel,r);p,rev,epsg=xy_projection(xy)
    v=(p[:,1]-p[:,0])/dt[:,None];ij=np.floor(v/4+.5).astype(int)+15
    inside=(ij>=0).all(1)&(ij<len(GRID)).all(1);cell=np.full(len(ij),-1)
    cell[inside]=INDEX[ij[inside,0],ij[inside,1]]
    ok=cell>=0;r["outside_projected_grid"]=int((~ok).sum())
    xy,z,ids,t,dt,p,cell=[a[ok] for a in (xy,z,ids,t,dt,p,cell)]
    center=p[:,0]+VEL[cell]*dt[:,None];xx,yy=rev.transform(center[:,0],center[:,1])
    qxy=np.stack([xy[:,0],np.column_stack([xx,yy])],axis=1)
    surf={};g,c=surface(qxy.reshape(-1,2),surf);g=g.reshape(-1,2);c=c.reshape(-1,2)
    r["observed_surfaces"]=surf
    gg={};geoid=wall.geoid(xy.reshape(-1,2),"us_nga_egm08_25.tif",gg).reshape(-1,2);r["geoid"]=gg
    z=z-geoid
    complete=np.isfinite(g).all(1)&np.isfinite(c).all(1)
    r.update(projected_pairs=len(ids),complete_pairs=int(complete.sum()),map_coverage=float(complete.mean()),grid_cells=NV,utm_epsg=epsg)
    if complete.mean()<.8:return None,rev,"SURFACE_SUPPORT_STOP"
    n=Counter(ids[complete]);keep=complete&np.isin(ids,[i for i,n0 in n.items() if n0>=10])
    r.update(eligible_pairs=int(keep.sum()),eligible_individuals=len(set(ids[keep])),excluded_low_individual_support=int(complete.sum()-keep.sum()))
    if keep.sum()<150 or len(set(ids[keep]))<8:return None,rev,"INDIVIDUAL_SUPPORT_STOP"
    xy,z,ids,t,dt,p,cell,g,c=[a[keep] for a in (xy,z,ids,t,dt,p,cell,g,c)]
    phase=(t+xy[:,0,0]*240)%86400/86400*2*np.pi
    q=z-g
    x=np.column_stack([q[:,0],np.sin(phase),np.cos(phase),np.linalg.norm(VEL[cell],axis=1),g[:,0],g[:,1]-g[:,0],c])
    binidx=np.searchsorted(BINS,q[:,1],side="right")-1
    need((binidx>=0).all() and (binidx<len(LABELS)).all(),"height bins")
    r["recorded_height_bin_counts"]=[int(v) for v in np.bincount(binidx,minlength=len(LABELS))]
    r["vertical_reference"]="GPS orthometric height minus assigned horizontal cell-center modeled ground; not measured point clearance"
    r["height_summary_m"]={k:np.quantile(a,[0,.05,.5,.95,1]).tolist() for k,a in (("start",q[:,0]),("end_cell_reference",q[:,1]))}
    return {"ids":ids,"xy":xy,"p":p,"cell":cell,"dt":dt,"phase":phase,"x":x,"y":q[:,1],"yb":binidx},rev,"READY"
def fit_t(x,y,w):
    mu=w@x;scale=np.sqrt(w@((x-mu)**2));scale[scale<1e-10]=1
    X=np.column_stack([np.ones(len(y)),(x-mu)/scale])
    b0=np.zeros(X.shape[1]);b0[0]=float(w@y);start=np.r_[b0,np.log(np.clip(np.median(abs(y-b0[0]))*1.5,10,500))]
    def fg(theta):
        b=theta[:-1];ls=theta[-1];sd=np.exp(ls);z=(y-X@b)/sd;den=NU+z*z
        value=ls+(NU+1)/2*float(w@np.log1p(z*z/NU))+.005*float(b[1:]@b[1:])/100**2
        grad=-X.T@(w*(NU+1)*z/(den*sd));grad[1:]+=.01*b[1:]/100**2
        return value,np.r_[grad,float(w@(1-(NU+1)*z*z/den))]
    opt=minimize(fg,start,jac=True,method="L-BFGS-B",bounds=[(None,None)]*len(b0)+[(np.log(5),np.log(1000))],options={"maxiter":1000,"ftol":1e-12,"gtol":1e-7})
    need(np.isfinite(opt.x).all() and np.isfinite(opt.fun) and opt.success,"vertical optimizer")
    z=opt.x.copy();_,grad=fg(z)
    if z[-1]<=np.log(5)+1e-7:grad[-1]=min(0,grad[-1])
    if z[-1]>=np.log(1000)-1e-7:grad[-1]=max(0,grad[-1])
    need(np.max(abs(grad))<.002,"optimizer gradient")
    return dict(mu=mu,scale=scale,b=z[:-1],sd=float(np.exp(z[-1])),gradient=float(np.max(abs(grad))))
def probs(model,x):
    m=model["b"][0]+((x-model["mu"])/model["scale"])@model["b"][1:]
    p=np.diff(stdtr(NU,(BINS[None,:]-m[:,None])/model["sd"]),axis=1)
    need(np.min(p)>-1e-12,"cdf mass")
    p=np.maximum(0,p)*(1-1e-8)+1e-8/len(LABELS);p/=p.sum(1)[:,None]
    need(np.max(abs(p.sum(1)-1))<1e-12,"vertical normalization")
    return p
def fit(d,tr):
    w=wt(d["ids"][tr]);hist=np.zeros(MASK.shape)
    np.add.at(hist,(IX[d["cell"][tr]],IY[d["cell"][tr]]),w)
    h=gaussian_filter(hist,1,mode="constant")[MASK];h=.95*h/h.sum()+.05/NV
    v=np.bincount(d["yb"][tr],weights=w,minlength=len(LABELS))+.01;v/=v.sum()
    fits={m:fit_t(d["x"][tr,:k],d["y"][tr],w) for m,k in [("S",4),("G",6),("GC",8)]}
    need(abs(h.sum()-1)<1e-12 and abs(v.sum()-1)<1e-12,"kernel normalization")
    return {"h":h,"v":v,**fits}
def loss(d,te,fit0):
    cells=d["cell"][te];yb=d["yb"][te];P=fit0["v"][yb];h=fit0["h"][cells]
    out=np.column_stack([-np.log(P/NV),-np.log(P*h),*[-np.log(probs(fit0[m],d["x"][te,:k])[np.arange(len(yb)),yb]*h) for m,k in [("S",4),("G",6),("GC",8)]]])
    need(np.isfinite(out).all(),"loss")
    return out
def contrasts(err,ids):
    u=sorted(set(ids));W=np.array([err[ids==i].mean(0) for i in u]);rng=np.random.default_rng(20261203);b=rng.integers(len(u),size=(1999,len(u)))
    out={}
    for a,z in [("U","H"),("H","S"),("H","GC"),("S","G"),("G","GC")]:
        v=W[:,MODELS.index(a)]-W[:,MODELS.index(z)];bb=v[b].mean(1)
        out[a+"_minus_"+z]={"gain_nats":float(v.mean()),"interval":np.quantile(bb,[.025,.975]).tolist(),"positive":int((v>0).sum()),"individuals":len(u)}
    return {"loss_nats":dict(zip(MODELS,W.mean(0).tolist())),"contrasts":out}
def validate(d):
    ids=d["ids"];u=sorted(set(ids),key=digest);im={v:i%5 for i,v in enumerate(u)};ifold=np.array([im[i] for i in ids])
    rc=np.floor(d["p"][:,1]/2000).astype(int);sfold=(rc[:,0]+2*rc[:,1])%3
    folds={"individual":[(ifold!=i,ifold==i) for i in range(5)],"joint":[]}
    for s in range(3):
        loc=sfold==s
        if not loc.any():continue
        dd=cKDTree(d["p"][loc].reshape(-1,2)).query(d["p"].reshape(-1,2))[0].reshape(-1,2)
        tr=(~loc)&(dd>500).all(1)
        for i in range(5):folds["joint"].append((tr&(ifold!=i),loc&(ifold==i)))
    report={};anchor=None
    for mode,ff in folds.items():
        pred=np.full((len(ids),len(MODELS)),np.nan);held=np.zeros(len(ids),bool);stops=Counter();rows=[]
        for tr,te in ff:
            if te.sum()<10 or tr.sum()<50 or len(set(ids[tr]))<5:stops["insufficient_support"]+=1;continue
            need(not (tr&te).any() and not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"split leakage")
            try:m=fit(d,tr);e=loss(d,te,m)
            except ValueError:stops["fit_or_QC"]+=1;continue
            pred[te]=e;held[te]=True
            rows.append({"train":int(tr.sum()),"test":int(te.sum()),"train_ids":len(set(ids[tr])),"test_ids":len(set(ids[te])),"max_gradient":max(m[k]["gradient"] for k in ["S","G","GC"])})
            if mode=="individual" and anchor is None:
                ti=np.flatnonzero(te);p=d["p"][ti,0];j=ti[np.argmin(np.linalg.norm(p-np.median(p,axis=0),axis=1))];anchor=(int(j),m)
        if not held.any():report[mode]={"status":"SUPPORT_STOP","stops":dict(stops),"folds":rows};continue
        o=contrasts(pred[held],ids[held]);cov=float(held.mean());ni=len(set(ids[held]))
        eligible=(cov==1 if mode=="individual" else cov>=.7 and ni>=5)
        c=o["contrasts"]["H_minus_GC"];passed=eligible and c["gain_nats"]>0 and c["interval"][0]>0 and c["positive"]>=math.ceil(2*c["individuals"]/3)
        canopy=o["contrasts"]["G_minus_GC"];cp=eligible and canopy["gain_nats"]>0 and canopy["interval"][0]>0 and canopy["positive"]>=math.ceil(2*canopy["individuals"]/3)
        report[mode]={"status":"SCORED" if eligible else "SCORED_SUPPORT_LIMITED","coverage":cov,"pairs":int(held.sum()),"individuals":ni,"folds":rows,"stops":dict(stops),**o,"joint_3d_increment_pass":bool(passed),"canopy_increment_pass":bool(cp)}
    return report,anchor
def make_map(d,anchor,rev,out):
    j,m=anchor;dt=d["dt"][j];offset=VEL*dt;p=d["p"][j,0]+offset;xx,yy=rev.transform(p[:,0],p[:,1]);xy=np.column_stack([xx,yy]);surf={};g,c=surface(xy,surf)
    a=d["x"][j];X=np.column_stack([np.full(NV,a[0]),np.full(NV,a[1]),np.full(NV,a[2]),np.linalg.norm(VEL,axis=1),np.full(NV,a[4]),g-a[4],np.full(NV,a[6]),c])
    good=np.isfinite(g)&np.isfinite(c)
    z=probs(m["S"],X[:,:4]);
    if good.any():z[good]=probs(m["GC"],X[good])
    mass=m["h"][:,None]*z
    need(abs(mass.sum()-1)<1e-12 and np.max(abs(mass.sum(1)-m["h"]))<1e-12,"3D joint normalization")
    with (out/"voxel_mass.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["east_m","north_m","ground_egm2008_m","canopy_map_m","height_bin_relative_to_cell_ground","probability","vertical_model"])
        for i in range(NV):
            for k,label in enumerate(LABELS):w.writerow([round(offset[i,0],3),round(offset[i,1],3),float(g[i]) if np.isfinite(g[i]) else "",float(c[i]) if np.isfinite(c[i]) else "",label,float(mass[i,k]),"GC" if good[i] else "S_fallback"])
    finite_pos=np.arange(3,len(LABELS)-1);mapped=np.isfinite(g)
    ii,kk=np.meshgrid(np.flatnonzero(mapped),finite_pos,indexing="ij")
    mid=(BINS[kk]+BINS[kk+1])/2
    px=offset[ii,0].ravel()/1000;py=offset[ii,1].ravel()/1000;pz=(g[ii]+mid).ravel();pv=mass[ii,kk].ravel()
    import plotly.graph_objects as go
    fig=go.Figure()
    fig.add_trace(go.Scatter3d(x=px,y=py,z=pz,mode="markers",marker=dict(size=3,color=np.log10(pv),colorscale="Viridis",colorbar=dict(title="log10 cell mass"),opacity=.72),customdata=np.column_stack([pv,mid.ravel()]),hovertemplate="E=%{x:.2f} km<br>N=%{y:.2f} km<br>height=%{z:.1f} m EGM2008<br>cell mass=%{customdata[0]:.6f}<extra></extra>"))
    fig.add_trace(go.Scatter3d(x=offset[mapped,0]/1000,y=offset[mapped,1]/1000,z=g[mapped],mode="markers",marker=dict(size=2,color="gray",opacity=.5),name="mapped ground"))
    fig.update_layout(title="GPS conditional 3D endpoint mass (one held-out start; relative coordinates)",scene=dict(xaxis_title="East offset (km)",yaxis_title="North offset (km)",zaxis_title="Elevation (m EGM2008)",aspectmode="manual",aspectratio=dict(x=1,y=1,z=.5)),margin=dict(l=0,r=0,b=0,t=40))
    fig.write_html(str(out/"voxel_view.html"),include_plotlyjs=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig=plt.figure(figsize=(9,7));ax=fig.add_subplot(projection="3d")
    zorder=np.argsort(pv);sc=ax.scatter(px[zorder],py[zorder],pz[zorder],c=np.log10(pv[zorder]),s=8,alpha=.75)
    ax.scatter(offset[mapped,0]/1000,offset[mapped,1]/1000,g[mapped],s=1,c="gray",alpha=.3)
    ax.set(xlabel="E offset (km)",ylabel="N offset (km)",zlabel="Elevation (m EGM2008)",title="Conditional 3D endpoint prediction")
    fig.colorbar(sc,ax=ax,shrink=.65,label="log10 cell probability");fig.savefig(out/"voxel_view.png",dpi=170,bbox_inches="tight");plt.close(fig)
    return {"grid_cells":NV,"categories":len(LABELS),"voxel_rows":NV*len(LABELS),"joint_mass":float(mass.sum()),"max_horizontal_reconstruction_error":float(np.max(abs(mass.sum(1)-m["h"]))),"destination_surface_complete_cells":int(good.sum()),"destination_surface_complete_probability":float(m["h"][good].sum()),"unlocated_ground_mass":float(m["h"][~mapped].sum()),"negative_height_bin_mass":float(mass[:,:3].sum()),"above_500_mass":float(mass[:,-1].sum()),"plotted_finite_nonnegative_mass":float(pv.sum()),"anchor_duration_s":float(dt),"horizontal_cell_width_m":float(dt*4),"relative_origin":True,"surface_receipt":surf}
def selftest():
    rng=np.random.default_rng(27);x=rng.normal(size=(300,4));y=60+30*x[:,0]+rng.standard_t(4,size=300)*20;w=np.ones(300)/300;m=fit_t(x,y,w);p=probs(m,x);need(abs(m["b"][1])>10 and np.max(abs(p.sum(1)-1))<1e-12,"synthetic model")
    need(np.all(INDEX[IX,IY]==np.arange(NV)),"grid index")
def main():
    a=argparse.ArgumentParser();a.add_argument("--panel",choices=list(PANELS),required=True);a.add_argument("--out",type=Path,required=True);z=a.parse_args();z.out.mkdir(parents=True,exist_ok=True)
    r={"panel":z.panel,"status":"START","estimand":"conditional three-dimensional GPS endpoint use given previous fix and movement duration","not_species_occupancy":True}
    try:
        selftest();d,rev,status=prepare(z.panel,r);r["status"]=status
        if d is not None:
            r["validation"],anchor=validate(d)
            if anchor is None:r["status"]="VALIDATION_SUPPORT_STOP"
            else:
                r["map"]=make_map(d,anchor,rev,z.out);r["status"]="THREE_D_PREDICTION_GENERATED"
    except Exception as e:
        r.update(status="SOURCE_MODEL_OR_MAP_STOP",error_type=type(e).__name__,reason=str(e)[:180])
    write(z.out/"receipt.json",r)
    print("GPS_3D_RESULT "+json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
