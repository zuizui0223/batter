#!/usr/bin/env python3
"""Expand identical measured environmental grid and evaluate genuinely held geographic regions."""
import argparse,io,json,sys,math
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from pyproj import Transformer
import rasterio
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"phylogenetic_beta_geography"))
import phylogenetic_beta as pb
import functional_beta as fb
import taxonomic_beta as tb

OLD=["Africa","East_Asia","North_America","South_America"]
NEW=["Europe","Australasia","South_Southeast_Asia"]
COLS=pb.COLS+["older_tail_Myr","integrated_Myr"]
BASE=tb.BASE+["species_T"]
MODELS={"B":BASE,"BC":BASE+["climate"],"BV":BASE+["vertical"],"BCV":BASE+["climate","vertical"]}
def need(x,msg):
    if not x:raise ValueError(msg)
def write(o,path):
    path.write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v))+"\n")
def build_environment(M,old,legacy,out,receipt):
    # Pinned original code, including its published source hash and QC checks.
    import subprocess
    need(subprocess.check_output(["git","-C",str(legacy),"rev-parse","HEAD"]).decode().strip()=="970e22393163c1969c4e4f734834d00c1be74d43","legacy commit")
    sys.path.insert(0,str(legacy/"prospective/macro_community_fd"))
    import macro_fd_v71_variance_opportunity as v71
    import macro_fd_v73a_terrain_common_support as v73
    import macro_fd_v78_fine_climate_breadth as v78
    from macro_fd_v4_global_ranges import REGIONS
    # Keep exact historical ordering and bounds, explicitly exclude prior areas from residual box.
    T=rasterio.Affine(96486.27222222222,0,-17367529,0,-96514.95774647887,7348382)
    shape=(142,360);tx,ty=v71.v5.edges(T,shape)
    rc=np.array(np.unravel_index(np.arange(M.shape[1]),shape)).T
    p=Transformer.from_crs(6933,4326,always_xy=True)
    lon,lat=p.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
    la=p.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1]
    lb=p.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
    domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
    reg=np.full(len(rc),"other",dtype="U32")
    for name in OLD+NEW[:2]:
        l,h,b,t=REGIONS[name]
        keep=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t)
        need(np.all(reg[keep]=="other"),"overlapping old region")
        reg[keep]=name
    reg[(reg=="other")&(lon>=52)&(lon<=180)&(lat>=-10)&(lat<35)]=NEW[2]
    for module,sub in [(v71,"gedi_receipt"),(v73,"dem_receipt"),(v78,"climate_receipt")]:
        module.OUT=out/sub;module.OUT.mkdir(exist_ok=True)
    receipt["stage"]="CLIMATE";write(receipt,out/"receipt.json")
    clim,var,cc=v78.climate(tx,ty);v78.save()
    receipt["stage"]="GEDI";write(receipt,out/"receipt.json")
    original,oc,V,vc,ex=v71.gedi(v71.R,tx,ty)
    need(v71.R["GEDI"]["original_joint_native_pixels"]==v71.R["GEDI"]["joint_sd_native_pixels"]==749456,"GEDI native support")
    v71.save()
    receipt["stage"]="DEM";write(receipt,out/"receipt.json")
    e10,s10,a10=v73.dem(10,tx,ty);v73.save()
    need(v73.R["DEM"]["10"]["sha256"]=="6a9f4e9a37f289d594ed1567b63be344a4dacf247f0b69756e81df031087e3bd" and v73.R["DEM"]["10"]["member_sha256"]=="b89becfdece8b61f4c28ea779e4a979d6729672dd99e870c8732026d5a9823aa","DEM source hash")
    D=V[:,3]*(1-V[:,3]);F=V[:,5]+ex[:,1]
    eta=np.divide(F,D,out=np.full_like(D,np.nan),where=D>0)
    keep=(M.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(a10>=.5)&(original[:,0]>5)&(original[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(var).all(1)&np.isfinite(V).all(1)&np.isfinite(e10)&np.isfinite(s10)&np.isfinite(eta)&(D>0)
    ids=np.flatnonzero(keep)
    need(np.min(eta[ids])>=0,"eta nonnegative")
    data={"region":reg[ids],"block":[f"{reg[i]}:{rc[i,0]//5}:{rc[i,1]//5}" for i in ids],"row":rc[ids,0],"col":rc[ids,1],"eta":eta[ids],"mean10":e10[ids],"sd10":s10[ids]}
    for j,k in enumerate(fb.CLIM):
        data[k]=clim[ids,j];data["local_"+k]=var[ids,j]
    data.update(log1p_RH98=np.log1p(V[ids,0]),cover=V[ids,1],log1p_PAI=np.log1p(V[ids,2]),lower_PAVD_fraction=V[ids,3],mean_log1p_RH98_count=V[ids,8],mean_log1p_PAVD_count=V[ids,9],climate_area=cc[ids],GEDI_area=vc[ids])
    e=pd.DataFrame(data)
    # Same original row order (region order in V73 was NA, EA, SA, Africa).
    e["cell"]=e.row*360+e.col
    prior=e[e.region.isin(OLD)].sort_values(["region","row","col"]).reset_index(drop=True)
    ref=old.sort_values(["region","row","col"]).reset_index(drop=True)
    need(len(prior)==len(ref)==2487,"old cell count")
    err=0.
    for c in ref:
        if pd.api.types.is_numeric_dtype(ref[c]):
            err=max(err,float(np.max(abs(prior[c]-ref[c])/(1+abs(ref[c])))))
        else:need(prior[c].equals(ref[c]),"old cell category "+c)
    need(err<1e-8,"old environmental value replay")
    receipt.update(stage="ENVIRONMENT_COMPLETE",environment_replay_error=err,
                   counts={str(k):int(v) for k,v in e.groupby("region").size().items()},
                   unassigned_cells=int((e.region=="other").sum()),all_eligible_cells=len(e))
    e.to_csv(out/"all_eligible_cells.csv",index=False);write(receipt,out/"receipt.json")
    print("ENVIRONMENT_COMPLETE "+json.dumps(receipt,default=str),flush=True)
    # Keep old exact ordering for prior edge replay; append new regions in fixed order.
    e=e[e.region!="other"].copy()
    ordered=pd.concat([e[e.region==r].sort_values(["row","col"]) for r in ["North_America","East_Asia","South_America","Africa"]+NEW],ignore_index=True)
    return ordered

def predict(train,test,ytr,yte):
    need(not set(train.region)&set(test.region),"region leakage")
    w=fb.wts(train);v=fb.wts(test)
    pred={"N":np.full(len(test),w@ytr)};extrap={};errors=[]
    for key,cols in MODELS.items():
        X=train[cols].to_numpy(float);Xt=test[cols].to_numpy(float)
        mu=w@X;sd=np.sqrt(w@((X-mu)**2));active=sd>1e-10;sd=np.where(active,sd,1.)
        Z=(X-mu)/sd;U=(Xt-mu)/sd
        Z[:,~active]=0.;U[:,~active]=0.
        Y=ytr-w@ytr
        b=np.linalg.solve(Z.T@(w[:,None]*Z)+.1*np.eye(len(cols)),Z.T@(w*Y))
        err=float(np.max(abs(Z.T@(w*(Z@b-Y))+.1*b)));need(err<1e-9,"normal equation");errors.append(err)
        pred[key]=w@ytr+U@b
        if key=="BCV":
            extrap={c:float(np.mean((Xt[:,j]<X[:,j].min()-1e-12)|(Xt[:,j]>X[:,j].max()+1e-12))) for j,c in enumerate(cols)}
    q=test[["region","blockpair","cell_a","cell_b"]].copy();q["Y"]=yte
    for key,pr in pred.items():q["pred_"+key]=pr;q["err_"+key]=(yte-pr)**2
    g=q.groupby(["region","blockpair"])[["err_"+key for key in pred]].mean()
    rr=g.groupby(level=0).mean()
    scores={key:float(rr["err_"+key].mean()) for key in pred}
    direct=max(abs(scores[key]-v@q["err_"+key].to_numpy()) for key in pred);need(direct<1e-12,"direct MSE")
    contrasts={}
    for label,u,z in [("vertical_given_climate","BC","BCV"),("climate_given_vertical","BV","BCV"),("both_given_base","B","BCV")]:
        delta=g["err_"+u]-g["err_"+z];reg=delta.groupby(level=0).mean()
        omit=[float(reg.drop(index=r).mean()) for r in reg.index] if len(reg)>1 else []
        contrasts[label]={"gain":float(reg.mean()),"relative_gain":float(reg.mean()/scores[u]) if scores[u]>0 else None,
          "positive_blockpairs":int((delta>0).sum()),"blockpairs":len(g),"regional_gain":reg.to_dict(),"omit_region_gain_range":[min(omit),max(omit)] if omit else None}
    return {"MSE":scores,"regional_MSE":rr.to_dict(orient="index"),"contrasts":contrasts,"training_regions":sorted(train.region.unique()),"test_regions":sorted(test.region.unique()),"training_edges":len(train),"test_edges":len(test),"out_of_train_range_fraction":extrap,"normal_eq_error":max(errors),"MSE_replay_error":float(direct)},q
def main():
    p=argparse.ArgumentParser()
    for k in ("phylacine","trees","v78","prior","legacy","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    receipt={"stage":"START"};write(receipt,a.out/"receipt.json")
    try:
        raw,=fb.archived(a.v78,fb.ENVZIP,[("full_cell_climate.csv","b9fc2b6e64e0af884bb3e49a0c7e0c26111baaa0c59dddbde5e474b635189d95")])
        pr,=fb.archived(a.prior,"9d5c248a913c205118863bd2ca4fcf201a973fc965686a5df744124c44f44730",[("edges.csv","55fdb3645c5c3d0696fc6874ed870b9785cb1713f3a9cb0d38c84ba68f638f08")])
        old=pd.read_csv(io.BytesIO(raw));prior=pd.read_csv(io.BytesIO(pr))
        names,fam,M,rangeaudit=fb.ranges(a.phylacine);need(rangeaudit["range_count_sum"]==335117,"range replay")
        flab,glab,_=tb.labels(names,fam,a.phylacine)
        env=build_environment(M,old,a.legacy,a.out,receipt)
        # All 7 region names are fixed; no effect-dependent region admission.
        env,sc=fb.env_features(env)
        settings={}
        for setting in ("rook","queen","richer"):
            d,D,ends,support,_=tb.edges(env,sc,M,flab,glab,setting)
            # tb.edges has its own geometry gate; add 100-cell + 10 assigned-block gate.
            counts=env.groupby("region").size()
            for r in support:
                ix=(d.region==r["region"])
                r["environment_cells"]=int(counts.get(r["region"],0))
                r["assigned_testblocks"]=int(d.loc[ix,"testblock"].nunique())
                r["extension_admit"]=bool(r["admit"] and r["environment_cells"]>=100 and r["assigned_testblocks"]>=10)
            regs=[r["region"] for r in support if r["extension_admit"]]
            use=d.region.isin(regs).to_numpy()
            settings[setting]=(d.loc[use].reset_index(drop=True),D[use],ends[use],support)
        d,D,ends,support=settings["rook"]
        oldi=d.region.isin(OLD).to_numpy()
        need(oldi.sum()==3984,"prior old edges")
        # Use keys rather than order if env row ordering changes.
        k=["region","cell_a","cell_b"];oldedge=d.loc[oldi].sort_values(k).reset_index(drop=True)
        pp=prior.sort_values(k).reset_index(drop=True)
        edgeerr=pb.replay_edges(oldedge,pp)
        receipt.update(stage="GEOGRAPHIC_SUPPORT_COMPLETE",edge_replay_error=edgeerr,
                       support={k:v[3] for k,v in settings.items()});write(receipt,a.out/"receipt.json")
        print("GEOGRAPHIC_SUPPORT_COMPLETE "+json.dumps(receipt,default=str),flush=True)
        trans,trees=pb.load_tree_source(a.trees);acc=defaultdict(lambda:np.zeros(5))
        for idx in pb.INDICES:
            w,_,r=pb.branch_weights(trees[idx],trans,names)
            for k,v in w.items():acc[k]+=v/len(pb.INDICES)
        A,W=pb.mat(acc,len(names));need(A.shape[1]==8616,"dated clades replay")
        result={"status":"COMPLETE","source":receipt,"range_audit":rangeaudit,"settings":[]}
        for setting,(d,D,ends,support) in settings.items():
            Y=pb.calc(D,A,W);pb.check_y(Y,d)
            z=Y[:,0]-Y[:,2];oldi=d.region.isin(OLD).to_numpy();newi=d.region.isin(NEW).to_numpy()
            if setting=="rook":
                q=d.loc[oldi,["region","cell_a","cell_b"]].copy()
                for j,c in enumerate(COLS):q[c]=Y[oldi,j]
                q=q.sort_values(["region","cell_a","cell_b"]).reset_index(drop=True)
                err=float(np.max(abs(q[COLS].to_numpy()-pp[COLS].to_numpy())));need(err<1e-8,"old dated replay")
                result["dated_replay_error"]=err
            rr={"setting":setting,"support":support,"edges":len(d),"old_edges":int(oldi.sum()),"new_edges":int(newi.sum()),"new_regions":sorted(d.loc[newi,"region"].unique()),"status":"SUPPORT_STOP"}
            for j,c in enumerate(COLS):d[c]=Y[:,j]
            d["Y"]=z
            cells=env.cell.to_numpy()
            oldsp=M[:,cells[np.unique(ends[oldi])]].any(1)
            newsp=M[:,cells[np.unique(ends[newi])]].any(1) if newi.any() else np.zeros(M.shape[0],bool)
            rr.update(old_species=int(oldsp.sum()),new_species=int(newsp.sum()),new_only_species=int((newsp&~oldsp).sum()),shared_species=int((newsp&oldsp).sum()))
            rr["regional_effects"]={}
            for reg in sorted(d.region.unique()):
                ix=(d.region==reg).to_numpy()
                rr["regional_effects"][reg]=pb.fit(d.loc[ix].reset_index(drop=True),Y[ix])[0]
            if newi.any():
                pred,q=predict(d.loc[oldi],d.loc[newi],z[oldi],z[newi]);rr["old_to_new"]=pred;rr["status"]="EVALUATED"
                q.to_csv(a.out/f"{setting}_held_new_regions.csv",index=False)
            if setting=="rook":
                d.to_csv(a.out/"all_rook_edges.csv",index=False)
                rr["leave_region_out"]={}
                for reg in sorted(d.region.unique()):
                    te=(d.region==reg).to_numpy()
                    rr["leave_region_out"][reg]=predict(d.loc[~te],d.loc[te],z[~te],z[te])[0]
            result["settings"].append(rr)
        main=result["settings"][0]
        if main.get("status")=="EVALUATED":
            p=main["old_to_new"];q=p["contrasts"]["vertical_given_climate"]
            regionpass=all(v>0 for v in q["regional_gain"].values())
            sens=all(x.get("status")=="EVALUATED" and x["old_to_new"]["contrasts"]["vertical_given_climate"]["gain"]>0 for x in result["settings"][1:])
            result["primary_gate"]=bool(len(main["new_regions"])>=2 and q["gain"]>0 and regionpass and q["positive_blockpairs"]>=math.ceil(.8*q["blockpairs"]) and q["omit_region_gain_range"] is not None and q["omit_region_gain_range"][0]>0 and p["MSE"]["BCV"]<min(p["MSE"]["N"],p["MSE"]["B"]) and sens)
        else:result["primary_gate"]=False
        receipt["stage"]="COMPLETE";write(receipt,a.out/"receipt.json");write(result,a.out/"result.json")
        print("EXPANDED_GEOGRAPHY_RESULT "+json.dumps(result,allow_nan=False,default=lambda v:v.item() if isinstance(v,np.generic) else str(v),separators=(",",":")),flush=True)
    except Exception as e:
        receipt.update(failed_at=receipt["stage"],stage="STOP",error_type=type(e).__name__)
        if isinstance(e,(AssertionError,ValueError)):receipt["reason"]=str(e)[:200]
        write(receipt,a.out/"receipt.json");raise
if __name__=="__main__":main()
