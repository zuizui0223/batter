#!/usr/bin/env python3
"""Heading-conditioned horizontal kernels on common support and fixed physical cells."""
import argparse,csv,json,math
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.special import stdtr
import v9_duration as v9
v7=v9.v7;v8=v9.v8;v1=v9.v1;v2=v9.v2;wall=v9.wall;need=v9.need
H=v9.H;U=v9.U;BINS=v9.BINS;J=v9.J
PANELS=["eidolon","hypsignathus","phyllostomus_2023"]
NAMES=["A","R0","R","M","U"]
JN=["A_E","A_C","R0_C","R_C","M_C","U_C"]
def grid(w):
    lim=int(np.ceil(64/w));a=np.arange(-lim,lim+1,dtype=float)*w
    x,y=np.meshgrid(a,a,indexing="ij")
    mask=np.hypot(np.maximum(abs(x)-w/2,0),np.maximum(abs(y)-w/2,0))<=63
    ix,iy=np.nonzero(mask);idx=np.full(mask.shape,-1,int);idx[mask]=np.arange(mask.sum())
    return {"step":float(w),"lim":lim,"mask":mask,"ix":ix,"iy":iy,"idx":idx,"vel":np.column_stack([x[mask],y[mask]])}
def cells(g,v):
    ij=np.floor(v/g["step"]+.5).astype(int)+g["lim"]
    inside=(ij>=0).all(1)&(ij<len(g["idx"])).all(1)
    out=np.full(len(v),-1,int);out[inside]=g["idx"][ij[inside,0],ij[inside,1]]
    need((out>=0).all(),"velocity outside nominal grid")
    return out
def rotate(v,theta):
    # absolute (east,north) -> incoming-relative (right,forward)
    s=np.sin(theta);c=np.cos(theta)
    return np.stack([c*v[...,0]-s*v[...,1],s*v[...,0]+c*v[...,1]],axis=-1)
def motion(d):
    xy=d["xy"]
    az,_,dist=v2.GEO.inv(xy[:,0,0],xy[:,0,1],xy[:,1,0],xy[:,1,1]);need((dist>0).all(),"prior direction support")
    theta=np.deg2rad(az)
    a,_,dd=v2.GEO.inv(np.repeat(xy[:,1,0],3),np.repeat(xy[:,1,1],3),xy[:,2:,0].ravel(),xy[:,2:,1].ravel())
    v=np.column_stack([np.sin(np.deg2rad(a)),np.cos(np.deg2rad(a))])*(dd/np.tile(H,len(xy)))[:,None]
    return theta,v.reshape(-1,3,2)
def prep_cells(d,r):
    theta,v=motion(d);n=len(v);gr={}
    queries=[];keys=[]
    for name in ["speed","fixed"]:
        gr[name]=[]
        for h,t in enumerate(H):
            g=grid(4. if name=="speed" else 1200/t);k=cells(g,v[:,h])
            off=g["vel"][k]*t;xy=v2.geocenter(d["xy"][:,1],off)
            gr[name].append({"grid":g,"cell":k,"offset":off})
            queries.append(xy);keys.append((name,h))
    allxy=np.concatenate(queries);unique,inv=np.unique(allxy,axis=0,return_inverse=True)
    r["center_query_count"]=len(unique);r["center_tile_count"]=len({tuple(x) for x in np.floor(unique).astype(int)})
    if r["center_tile_count"]>30:return None,"TILE_BUDGET_STOP"
    sr={};z=wall.raster_join(unique,"G",sr)[:,0][inv].reshape(len(keys),n);r["surface_receipt"]=sr
    finite=np.isfinite(z).all(0);r["common_surface_fraction"]=float(finite.mean());r["finite_anchors"]=int(finite.sum())
    if finite.mean()<.8:return None,"SURFACE_SUPPORT_STOP"
    cnt=Counter(d["ids"][finite]);keep=finite&np.isin(d["ids"],[k for k,x in cnt.items() if x>=10])
    r.update(eligible_anchors=int(keep.sum()),eligible_individuals=len(set(d["ids"][keep])))
    if keep.sum()<150 or len(set(d["ids"][keep]))<8:return None,"INDIVIDUAL_SUPPORT_STOP"
    for (name,h),zz in zip(keys,z):
        q=gr[name][h];q["ground"]=zz;q["dG"]=zz-d["G"][:,1]
        q["distance"]=np.linalg.norm(q["offset"],axis=1)
    Y=d["Z"][:,2:]-d["G"][:,1,None];yb=np.searchsorted(BINS,Y,side="right")-1
    need((yb>=0).all() and (yb<J).all(),"height bins")
    r["geometry"]={}
    for name,a in gr.items():
        D=np.column_stack([q["distance"] for q in a]);G=np.column_stack([q["dG"] for q in a]);X,_=v9.inputs(d,D,G)
        gr[name]={"horizons":a,"X":X,"Y":Y,"yb":yb,"G":G}
        err=G[keep]-d["dG"][keep];w=v1.wt(d["ids"][keep]);yr=Y[keep]
        r["geometry"][name]={"grid_cells":[len(q["grid"]["vel"]) for q in a],"width_m":[q["grid"]["step"]*t for q,t in zip(a,H)],"ground_rmse_m":np.sqrt(np.mean(err*err,axis=0)).tolist(),"ground_mae_m":np.mean(abs(err),axis=0).tolist(),"below_center_individual_equal":(w@(yr<G[keep])).tolist(),"below_exact_individual_equal":(w@(yr<d["dG"][keep])).tolist()}
    return {"grids":gr,"keep":keep,"theta":theta,"v":v},"READY"
def smooth(g,k,w):
    hist=np.zeros(g["mask"].shape)
    np.add.at(hist,(g["ix"][k],g["iy"][k]),w)
    return gaussian_filter(hist,4/g["step"],mode="constant")
def normalize(a):
    a=np.maximum(a,0);tot=a.sum(-1,keepdims=True);need((tot>0).all(),"kernel zero mass")
    p=.95*a/tot+.05/a.shape[-1]
    need(np.max(abs(p.sum(-1)-1))<1e-12,"kernel normalization")
    return p
def rotated_mass(g,raw,angles):
    a=np.asarray(angles).reshape(-1)
    x=rotate(g["vel"][None,:,:],a[:,None])
    ij=x/g["step"]+g["lim"]
    q=map_coordinates(raw,[ij[...,0],ij[...,1]],order=1,mode="constant",cval=0.,prefilter=False)
    return normalize(q)
def horizontal_fit(g,v,k,theta,ids):
    w=v1.wt(ids);A=normalize(smooth(g,k,w)[g["mask"]]);rk=cells(g,rotate(v,theta))
    rr=smooth(g,rk,w)
    bins=np.floor(np.rad2deg(theta)%360/10+.5).astype(int)%36
    bw=np.bincount(bins,weights=w,minlength=36);knots=np.deg2rad(np.arange(36)*10.)
    R0=bw@rotated_mass(g,rr,knots)
    need(abs(R0.sum()-1)<1e-12 and np.min(R0)>0,"R0 normalization")
    return {"A":A,"R0":R0,"raw":rr}
def h_predict(g,m,theta,k):
    # bound working arrays for the finer physical grid
    r=np.empty(len(theta))
    for a in range(0,len(theta),64):
        b=min(len(theta),a+64);p=rotated_mass(g,m["raw"],theta[a:b]);r[a:b]=p[np.arange(b-a),k[a:b]]
    A=m["A"][k];R0=m["R0"][k];M=(A+r)/2;U0=np.full(len(k),1/len(g["vel"]))
    return -np.log(np.column_stack([A,R0,r,M,U0]))
def fit_grid(d,z,theta,v,tr):
    X,Y=z["X"],z["Y"];ids=d["ids"];w=v1.wt(ids[tr])
    C=v9.fit_shared_rows(X,Y,ids,tr,[0,1,2],())
    h=[horizontal_fit(q["grid"],v[tr,i],q["cell"][tr],theta[tr],ids[tr]) for i,q in enumerate(z["horizons"])]
    e=[]
    for i in range(3):
        p=np.bincount(z["yb"][tr,i],weights=w,minlength=J)+.01;e.append(p/p.sum())
    return {"C":C,"h":h,"E":np.array(e)}
def predict_grid(d,z,theta,te,m):
    N=int(te.sum());h=np.empty((N,3,5));b=np.empty((N,3,2));cal=np.empty((N,3,4))
    for i,q in enumerate(z["horizons"]):
        h[:,i]=h_predict(q["grid"],m["h"][i],theta[te],q["cell"][te])
        loc,sd=v9.spredict(m["C"],z["X"][te,i],U[i]);p=v9.probs(loc,sd);k=z["yb"][te,i]
        b[:,i]=np.column_stack([-np.log(m["E"][i,k]),-np.log(p[np.arange(N),k])])
        center=z["G"][te,i];exact=d["dG"][te,i];y=z["Y"][te,i]
        cal[:,i]=np.column_stack([y<center,stdtr(4,(center-loc)/sd),y<exact,stdtr(4,(exact-loc)/sd)])
    joint=np.stack([h[:,:,0]+b[:,:,0],h[:,:,0]+b[:,:,1],h[:,:,1]+b[:,:,1],h[:,:,2]+b[:,:,1],h[:,:,3]+b[:,:,1],h[:,:,4]+b[:,:,1]],axis=2)
    need(np.isfinite(h).all() and np.isfinite(b).all() and np.isfinite(cal).all() and np.isfinite(joint).all(),"held predictions finite")
    return {"horizontal":h,"vertical":b,"joint":joint,"calibration":cal}
def stats(a,names,boot,pairs):
    # animal by horizon by model
    m=a.mean(1)
    gains={}
    for k,x,y in pairs:
        v=m[:,names.index(x)]-m[:,names.index(y)]
        gains[k]={"gain":float(v.mean()),"interval":np.quantile(v[boot].mean(1),[.025,.975]).tolist(),"positive":int((v>0).sum()),"individuals":len(v)}
    return {"loss":dict(zip(names,m.mean(0).tolist())),"by_horizon":{str(int(t)):dict(zip(names,a[:,i].mean(0).tolist())) for i,t in enumerate(H)},"gains":gains}
def evaluate(d,prep,old):
    ids=d["ids"];keep=prep["keep"];theta=prep["theta"];v=prep["v"];out={};anchor=None
    for mode,ff in v7.folds(d).items():
        held=np.zeros(len(ids),bool);store={};rows=[];stops=Counter()
        for f,(tr,te) in enumerate(ff):
            tr=tr&keep;te=te&keep
            if tr.sum()<50 or te.sum()<10 or len(set(ids[tr]))<5:stops["support"]+=1;continue
            need(not (held&te).any() and not set(ids[tr]).intersection(ids[te]),"fold leakage")
            try:
                models={name:fit_grid(d,z,theta,v,tr) for name,z in prep["grids"].items()}
                pred={name:predict_grid(d,z,theta,te,models[name]) for name,z in prep["grids"].items()}
            except ValueError as e:stops[str(e)[:120]]+=1;continue
            for name,pp in pred.items():
                for key,a in pp.items():
                    sk=(name,key)
                    if sk not in store:store[sk]=np.full((len(ids),*a.shape[1:]),np.nan)
                    store[sk][te]=a
            held[te]=True;rows.append({"fold":f,"train":int(tr.sum()),"test":int(te.sum()),"train_individuals":len(set(ids[tr])),"test_individuals":len(set(ids[te])),"C_gradient":{k:m["C"]["gradient"] for k,m in models.items()}})
            if mode=="individual" and anchor is None:
                ix=np.flatnonzero(te);xy=d["xy"][ix,1];j=ix[np.argmin(np.linalg.norm(xy-np.median(xy,axis=0),axis=1))]
                anchor=(int(j),tr.copy(),models["fixed"])
        if not held.any():out[mode]={"status":"SUPPORT_STOP","coverage":0.,"stops":dict(stops),"folds":rows};continue
        uid=sorted(set(ids[held]));groups=[held&(ids==i) for i in uid];avg=lambda z:np.array([z[g].mean(0) for g in groups])
        rng=np.random.default_rng(20261203);boot=rng.integers(len(uid),size=(1999,len(uid)))
        cov=float(held.sum()/keep.sum());support=(cov==1 if mode=="individual" else cov>=.7 and len(uid)>=5);res={}
        for name in ["speed","fixed"]:
            hs=stats(avg(store[(name,"horizontal")]),NAMES,boot,[("A_minus_R","A","R"),("R0_minus_R","R0","R"),("A_minus_M","A","M"),("U_minus_A","U","A")])
            js=stats(avg(store[(name,"joint")]),JN,boot,[("A_C_minus_R_C","A_C","R_C"),("R0_C_minus_R_C","R0_C","R_C"),("A_E_minus_R_C","A_E","R_C"),("A_E_minus_A_C","A_E","A_C")])
            bs=stats(avg(store[(name,"vertical")]),["E","C"],boot,[("E_minus_C","E","C")])
            for a,b in [("A_minus_R","A_C_minus_R_C"),("R0_minus_R","R0_C_minus_R_C")]:
                need(abs(hs["gains"][a]["gain"]-js["gains"][b]["gain"])<1e-12,"joint/horizontal gain")
            def gate(x):return x["gain"]>0 and x["interval"][0]>0 and x["positive"]>=math.ceil(2*len(uid)/3)
            cal=avg(store[(name,"calibration")]).mean(0)
            res[name]={"horizontal":hs,"vertical":bs,"joint":js,"recorded_height_calibration":{str(int(t)):dict(zip(["observed_below_center","expected_below_center","observed_below_exact","expected_at_exact_threshold"],cal[i].tolist())) for i,t in enumerate(H)},"direction_gate":bool(support and gate(hs["gains"]["A_minus_R"]) and gate(hs["gains"]["R0_minus_R"]))}
        prev=old["discrete"][mode];same=prev.get("anchors")==int(held.sum()) and prev.get("folds")==[{k:x[k] for k in ["fold","train","test"]} for x in rows]
        replay={"same_support":same}
        if same:
            err=max(abs(res["speed"]["horizontal"]["by_horizon"][str(int(t))]["A"]-prev["horizontal"]["loss_by_horizon"][i][0]) for i,t in enumerate(H))
            replay["max_error"]=err
            if err>=1e-10:
                support=False
                res["speed"]["direction_gate"]=False
        out[mode]={"status":"SCORED" if support else "SCORED_SUPPORT_OR_REPLAY_LIMITED","coverage":cov,"anchors":int(held.sum()),"individuals":len(uid),"grids":res,"V9_A_replay":replay,"folds":rows,"stops":dict(stops)}
    return out,anchor
def map_out(d,prep,anchor,out,passed):
    j,tr,model=anchor;z=prep["grids"]["fixed"];theta=prep["theta"][j];prior=d["Z"][j,1]-d["G"][j,1]
    fallback=v9.fit_shared_rows(z["X"][:,:,:7],z["Y"],d["ids"],tr,[0,1,2],())
    pts=[];offs=[]
    for i,t in enumerate(H):
        g=z["horizons"][i]["grid"];off=g["vel"]*t;offs.append(off);pts.append(v2.geocenter(np.repeat(d["xy"][j,1][None,:],len(off),axis=0),off))
    allxy=np.concatenate(pts);unique,inv=np.unique(allxy,axis=0,return_inverse=True);ntiles=len({tuple(x) for x in np.floor(unique).astype(int)})
    if ntiles>30:return {"status":"MAP_TILE_BUDGET_STOP","tiles":ntiles}
    sr={};ground=wall.raster_join(unique,"G",sr)[:,0][inv]-d["G"][j,1];need(np.isfinite(ground).any(),"map terrain")
    report={};draw=[];p0=0;rows=0
    with (out/"voxel_mass.csv").open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["duration_s","model","east_m","north_m","ground_relative_start_m","recorded_height_lo_relative_start_m","recorded_height_hi_relative_start_m","probability","surface_model"])
        for i,t in enumerate(H):
            g=z["horizons"][i]["grid"];off=offs[i];n=len(off);dg=ground[p0:p0+n];p0+=n;good=np.isfinite(dg)
            D=np.linalg.norm(off,axis=1);L=np.log1p(D)
            x=np.column_stack([np.broadcast_to(d["B"][j],(n,4)),L,L*L,np.full(n,prior)])
            loc,sd=v9.spredict(fallback,x,U[i]);loc[good],sd[good]=v9.spredict(model["C"],np.column_stack([x[good],dg[good]]),U[i])
            pv=v9.probs(loc,sd);A=model["h"][i]["A"];R=rotated_mass(g,model["h"][i]["raw"],[theta])[0]
            report[str(int(t))]={"cells":n,"width_m":1200,"total_variation":float(.5*abs(A-R).sum()),"models":{}}
            relative=rotate(g["vel"],theta);speed=np.linalg.norm(relative,axis=1);coh=np.divide(relative[:,1],speed,out=np.zeros(n),where=speed>0)
            for name,h in [("A",A),("R",R)]:
                mass=h[:,None]*pv;err=max(abs(mass.sum()-1),np.max(abs(mass.sum(1)-h)));need(err<1e-12,"map normalization")
                for a in range(n):
                    for k in range(J):w.writerow([int(t),name,round(off[a,0],3),round(off[a,1],3),float(dg[a]) if good[a] else "",float(BINS[k]),float(BINS[k+1]),float(mass[a,k]),"C" if good[a] else "prior_fallback"])
                rows+=n*J
                rec={"mass":float(mass.sum()),"normalization_error":float(err),"unlocated_ground_mass":float(h[~good].sum()),"below_local_mapped_ground_mass":float(h[good]@stdtr(4,(dg[good]-loc[good])/sd[good])),"negative_relative_start_mass":float(mass[:,:3].sum()),"mean_forward_speed_m_s":float(h@relative[:,1]),"mean_direction_alignment":float(h@coh),"height_marginal":mass.sum(0).tolist()}
                report[str(int(t))]["models"][name]=rec
                draw.append((i,name,off,dg,good,mass,rec))
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    title="Conditional recorded-height endpoint distributions, fixed 1200m grid; heading gate "+("PASS" if passed else "FAIL")
    view=make_subplots(rows=3,cols=2,specs=[[{"type":"scene"},{"type":"scene"}] for _ in H],subplot_titles=[f"{int(t)//60} min — {name}" for t in H for name in ["A absolute","R incoming"]])
    fig=plt.figure(figsize=(12,14))
    for a,(i,name,off,dg,good,mass,rec) in enumerate(draw):
        ii,kk=np.meshgrid(np.flatnonzero(good),np.arange(1,J-1),indexing="ij");ii=ii.ravel();kk=kk.ravel();p=mass[ii,kk]
        order=np.argsort(-p,kind="stable");n=min(8000,int(np.searchsorted(np.cumsum(p[order]),.95*p.sum())+1));sel=order[:n]
        x=off[ii[sel],0]/1000;y=off[ii[sel],1]/1000;z1=(BINS[kk[sel]]+BINS[kk[sel]+1])/2
        val=np.log10(np.maximum(p[sel],1e-15));rec["plotted_mass"]=float(p[sel].sum())
        rr=a//2+1;cc=a%2+1
        view.add_trace(go.Scatter3d(x=x,y=y,z=z1,mode="markers",marker=dict(size=3,color=val,colorscale="Viridis",cmin=-8,cmax=-1,showscale=a==5,colorbar=dict(title="log10 mass")),showlegend=False),row=rr,col=cc)
        # deterministic ground subsampling for display only
        ig=np.flatnonzero(good)[::max(1,math.ceil(good.sum()/2000))]
        view.add_trace(go.Scatter3d(x=off[ig,0]/1000,y=off[ig,1]/1000,z=dg[ig],mode="markers",marker=dict(size=1,color="gray",opacity=.25),showlegend=False),row=rr,col=cc)
        ax=fig.add_subplot(3,2,a+1,projection="3d");o=np.argsort(val);sc=ax.scatter(x[o],y[o],z1[o],c=val[o],vmin=-8,vmax=-1,s=5,alpha=.8);ax.scatter(off[ig,0]/1000,off[ig,1]/1000,dg[ig],s=1,c="gray",alpha=.25)
        ax.set(xlabel="E offset km",ylabel="N offset km",zlabel="Recorded height rel. start m",title=f"{int(H[i])//60}min {name}");fig.colorbar(sc,ax=ax,shrink=.55)
    for i in range(1,7):view.update_layout(**{("scene" if i==1 else "scene"+str(i)):dict(xaxis_title="E offset km",yaxis_title="N offset km",zaxis_title="Height relative start m")})
    view.update_layout(title=title,height=1000,margin=dict(l=0,r=0,b=0,t=80));view.write_html(out/"voxel_view.html",include_plotlyjs=True)
    fig.suptitle(title);fig.savefig(out/"voxel_view.png",dpi=150,bbox_inches="tight");plt.close(fig)
    return {"status":"MAP_GENERATED","csv_rows":rows,"distributions":report,"tiles":ntiles,"terrain_receipt":sr,"heading_gate":bool(passed),"reference":"recorded elevation relative to start mapped ground, not measured AGL"}
def selftest():
    g=grid(4.);v=np.array([[0.,12.],[12.,0.],[0.,-12.],[-12.,0.]]*30);theta=np.tile(np.arange(4)*np.pi/2,30);ids=np.repeat(np.arange(12),10);k=cells(g,v)
    need(len(g["vel"])==853,"V9 grid")
    need(np.max(abs(rotate(v,theta)-[0,12]))<1e-10,"rotation sign")
    m=horizontal_fit(g,v,k,theta,ids);loss=h_predict(g,m,theta,k).mean(0)
    need(loss[2]<loss[0] and loss[2]<loss[1],"synthetic heading gain")
    return {"grid_cells":len(g["vel"]),"synthetic_losses":dict(zip(NAMES,loss.tolist())),"rotation_check":True}
def main():
    p=argparse.ArgumentParser();p.add_argument("--panel",choices=PANELS,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    s=next(x for x in json.loads((v1.SRC/"sources.json").read_text())["sources"] if x["id"]==a.panel)
    r={"panel":a.panel,"status":"START","estimand":"recorded-height endpoint probabilities conditional on incoming net direction, start and nominal duration"}
    try:
        r["synthetic"]=selftest();sr={};d,status=v7.prep(s,sr);need(d is not None,"V7 prep "+status)
        old7=json.loads((v1.HERE/("v7_"+a.panel+"_receipt.json")).read_text());old8=json.loads((v1.HERE/("v8_"+a.panel+"_receipt.json")).read_text());old9=json.loads((v1.HERE/"V9_DISCRETE_REPLAY.json").read_text())[a.panel]
        need(sr["raw_sha256"]==old7["raw_sha256"]==old8["raw_sha256"]==old9["source"] and sr["anchor_attrition"]==old7["anchor_attrition"] and len(d["ids"])==old7["eligible_anchors"] and len(set(d["ids"]))==old7["eligible_individuals"] and np.max(abs(np.asarray(sr["delta_terrain_sd_m"])-old7["delta_terrain_sd_m"]))<1e-8,"source replay")
        r.update(source_replay=True,raw_sha256=sr["raw_sha256"],original_anchors=len(d["ids"]),original_individuals=len(set(d["ids"])))
        ss={};prep,st=prep_cells(d,ss);r["common_support"]={**ss,"status":st}
        if prep is None:r["status"]=st
        else:
            r["validation"],anchor=evaluate(d,prep,old9)
            r["robust_heading_gate"]=all(r["validation"].get(k,{}).get("grids",{}).get(g,{}).get("direction_gate",False) for k in ["individual","joint"] for g in ["speed","fixed"])
            if a.panel=="eidolon" and anchor is not None and r["validation"]["individual"]["status"]=="SCORED":
                r["map"]=map_out(d,prep,anchor,a.out,r["robust_heading_gate"])
            r["status"]="HEADING_ENDPOINT_COMPLETE"
    except Exception as e:r.update(status="SOURCE_OR_QC_STOP",error_type=type(e).__name__,reason=str(e)[:220])
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    payload=json.dumps(r,allow_nan=False,default=scalar);(a.out/"receipt.json").write_text(payload+"\n",encoding="utf8");print("GPS_3D_V10_RESULT "+payload,flush=True)
if __name__=="__main__":main()
