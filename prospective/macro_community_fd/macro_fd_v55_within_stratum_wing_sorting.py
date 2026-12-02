"""V55: within-A-family continuous wing sorting, fixed measured-profile support."""
import json,math
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
import macro_fd_v53_stratum_trait_compression as prev
from macro_fd_v53_stratum_trait_compression import ROOT,v,REGIONS,META,blob,archive,sensor_archive,support,score,compact,opportunity,balanced_weights,native_block_folds,GRAINS,MODELS,prior
OUT=Path("v55_within_stratum_wing_sorting.json")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V55_STAGE="+o["status"],flush=True)
def main():
    o={"status":"START","scope":"continuous within-A-family mapped trait sorting; not occupancy or actual flight","series":{},"original_sdm_admitted":False};save(o)
    try:
        sources=sensor_archive(o);a=archive()
        names,R,shape,crs,T=v.read_ranges(o);assert len(names)==1141
        w=v.wing(o);u,b,_=v.acquire(o);tab=v.mapping(u,b,names,w,o).sort_index();assert len(tab)==1034
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        rev=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=rev.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=rev.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=rev.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        whole=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        for d in [a,*sources.values()]:
            assert np.array_equal(rc,d["rc"]) and np.allclose(lon,d["lon"],equal_nan=True) and np.allclose(lat,d["lat"],equal_nan=True)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,bot,top) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top);assert np.all(reg[q]=="other");reg[q]=r
        o["status"]="CLIMATE";save(o);clim,cc=v.climate(o,*v.edges(T,shape));assert o["climate"]["sha256"]==v.CLIM_HASH
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META);fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        rows=R[[names.index(n) for n in tab.index]];full=R.sum(0);cov=np.divide(rows.sum(0),full,out=np.zeros(len(full)),where=full>0)
        sub=tab[tab.dphy_invertebrate>=1.];M=rows[tab.dphy_invertebrate>=1.];cnt=M.sum(0)
        base=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)&(cov>=.8)&(cnt>=5)
        assert len(sub)==682 and base.sum()==7464
        S=np.eye(4)[[v.STRATA.index(s) for s in sub.stratum]]
        F=np.array([fam[n] for n in sub.index]);_,g=np.unique(F,return_inverse=True)
        fm=np.zeros((g.max()+1,4));np.add.at(fm,g,S);fm/=np.bincount(g)[:,None]
        p=M[:,base].T.astype(float);p/=p.sum(1)[:,None]
        Y=p@S;res=Y-p@fm[g]
        assert np.allclose(Y.sum(1),1) and np.allclose(res.sum(1),0,atol=1e-12)
        o["replay"]={"species":682,"cells":7464,"families":int(g.max()+1),"stratum_order":list(v.STRATA)}
        o["status"]="REPLAY_V37";save(o)
        assert list(v.STRATA)==["A","Ar","G","S"]
        d=sources["gedi"];h=d["rh98"];m=d["rh50"];f=d["valid_fraction"]
        ratio=np.divide(m,h,out=np.full_like(h,np.nan),where=np.isfinite(h)&(h>=5))
        env=np.c_[lat,abs(lat),np.sin(np.radians(lon)),np.cos(np.radians(lon)),clim,a["tree_cover_pct"],np.log1p(h),f,ratio]
        assert env.shape[1]==14
        q=base&whole&np.isin(reg,list(REGIONS))&(f>=.5)&np.isfinite(env).all(1)
        rr=rc[q];rg=reg[q];X=env[q];yy=Y[q[base]]
        sup=support(rr,rg,list(REGIONS));admitted=[r for r in REGIONS if sup[r]["admitted"]]
        ref=json.loads((ROOT/"V37_SENSOR_STRATUM_RESULT.json").read_text())["series"]["gedi_50"]
        assert int(q.sum())==ref["cells"]==3773
        assert admitted==ref["admitted"] and len(admitted)==5
        o["support"]={"candidate_cells":int(q.sum()),"admitted":admitted,"regions":sup}
        err=[]
        for g in GRAINS:
            a0=score(X,yy,rr,rg,admitted,g,True)
            b0=ref["Y"][str(g)]
            assert a0["pass"]==b0["pass"]
            for k in MODELS:err.append(abs(a0["MSE"][k]-b0["MSE"][k]))
            for r in admitted:
                for k in MODELS:err.append(abs(a0["regions"][r][k]-b0["regions"][r][k]))
            o["series"].setdefault("original",{})[str(g)]=compact(a0)
        assert max(err)<1e-10,max(err)
        o["max_original_replay_error"]=max(err)
        keep=np.isin(rg,admitted)
        # Opportunity is evaluated on the exact same observed compositions.
        scored=q.copy();scored[q]=keep
        assert int(scored.sum())==3649
        codes=np.asarray(sub.stratum);assert len(codes)==682
        o["category_roster"]={c:{"species":int((codes==c).sum()),"families":int(len(set(F[codes==c])))} for c in v.STRATA}
        o["status"]="OPPORTUNITY";save(o)
        o["opportunity"]={}
        for tag,k in (("broad",base),("V52_scored",scored)):
            P=M[:,k].T.astype(float);P/=P.sum(1)[:,None]
            Q=P@S;R0=rc[k];region=reg[k];rich=M[:,k].T.astype(int)@S
            o["opportunity"][tag]={"cells":int(k.sum()),"active_species_by_code":{c:int((M[:,k].any(1)&(codes==c)).sum()) for c in v.STRATA},"grains":{}}
            for gr in GRAINS:
                blocks=np.unique(R0//gr,axis=0,return_inverse=True)[1]
                tab0={"all":opportunity(Q,rich,balanced_weights(region,blocks))}
                for r in sorted(set(region)):
                    j=region==r
                    tab0[r]=opportunity(Q[j],rich[j],balanced_weights(region[j],blocks[j]))
                o["opportunity"][tag]["grains"][str(gr)]=tab0
        ref52=json.loads((ROOT/"V52_STRUCTURE_SIGNAL_INJECTION_RESULT.json").read_text())
        for gr in GRAINS:
            z=o["opportunity"]["V52_scored"]["grains"][str(gr)]["all"]["pair_both_positive"]
            for key,label in (("A_S","A_vs_S_positive"),("Ar_G","Ar_vs_G_positive")):
                a0=ref52["series"][label]["0.125"]["grains"][str(gr)]["both_categories_weight_fraction"]
                assert abs(z[key]-a0)<1e-12,(gr,key,z[key],a0)
        # Replay V33a matched strict coverage definition exactly.
        matched=tab.loc[tab.index.intersection(w.index)]
        assert len(matched)==234
        mm=R[[names.index(n) for n in matched.index]]
        mcov=np.divide(mm.sum(0),full,out=np.zeros(len(full)),where=full>0)
        strict=matched.dphy_invertebrate.to_numpy(float)>=1.
        mt=matched[strict];MR=mm[strict];assert len(mt)==168
        mb=(reg!="other")&(a["land_fraction"]>=.5)&(cc>=.5)&np.isfinite(a["tree_cover_pct"])&np.isfinite(clim).all(1)&(mcov>=.2)&(MR.sum(0)>=5)
        assert int(mb.sum())==6573,(int(mb.sum()),6573)
        physical=w.loc[mt.index,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float)
        physical[:,1:]=np.log(physical[:,1:])
        assert np.isfinite(physical).all() and (physical.std(0)>0).all()
        Z=(physical-physical.mean(0))/physical.std(0)
        Z[:,:2]/=np.sqrt(2)
        cf=np.array([fam[n] for n in mt.index]);cs=mt.stratum.to_numpy()
        o["physical_roster"]={"species":len(mt),"cells":int(mb.sum()),"families":len(set(cf)),"code_counts":{c:int((cs==c).sum()) for c in v.STRATA}}
        o["status"]="REPLAY_V53";save(o)
        ref53=json.loads((ROOT/"V53_STRATUM_TRAIT_COMPRESSION_RESULT.json").read_text())
        errors=[]
        for tag,k in (("all_land",mb),("V52_common",mb&scored)):
            a0=prev.decompose_cohort(MR[:,k],Z,cs,cf,rc[k],reg[k])
            a1=ref53["decomposition"][tag]
            assert a0["cells"]==a1["cells"] and a0["admitted_regions"]==a1["admitted_regions"]
            for gr in GRAINS:
                for key,x in a0["grains"][str(gr)]["aggregate_means"].items():
                    errors.extend(abs(np.asarray(x)-a1["grains"][str(gr)]["aggregate_means"][key]).tolist())
        assert max(errors)<1e-10
        assert int((mb&scored).sum())==3341 and int((cs=="A").sum())==157
        o["replay"]["V53_max_error"]=max(errors)
        o["replay"]["V37_max_error"]=max(err)
        o.pop("opportunity",None);o.pop("series",None)
        A=cs=="A"
        eligible_families=sorted(f for f in set(cf[A]) if ((cf==f)&A).sum()>=2)
        akeep=A&np.isin(cf,eligible_families)
        aZ=Z[akeep];aR=MR[akeep];aF=cf[akeep]
        aM=np.empty_like(aZ)
        for f0 in eligible_families:
            ff=aF==f0
            aM[ff]=aZ[ff].mean(0)
        aE=aZ-aM
        for f0 in eligible_families:
            assert np.max(abs(aE[aF==f0].mean(0)))<1e-12
        cells=mb&scored
        mask=cells&(aR.sum(0)>=5)
        assert np.isfinite(env[mask]).all()
        mat=aR[:,mask].T.astype(float);P=mat/mat.sum(1,keepdims=True)
        Yraw=P@aZ;Yfam=P@aM;Yres=P@aE
        assert np.allclose(Yraw,Yfam+Yres,atol=1e-12)
        X=env[mask];RR=rc[mask];RG=reg[mask]
        active=aR[:,mask].any(1)
        support_new=support(RR,RG,admitted)
        admitted_new=[r for r in admitted if support_new[r]["admitted"]]
        o["within_A_support"]={"input_cells":int(cells.sum()),"cells_ge5":int(mask.sum()),
           "excluded_cells":int(cells.sum()-mask.sum()),"A_species":int(A.sum()),
           "retained_species":int(akeep.sum()),"retained_families":len(eligible_families),
           "active_species":int(active.sum()),"active_families":len(set(aF[active])),
           "family_roster_counts":{f0:int((aF==f0).sum()) for f0 in eligible_families},
           "regional_support":support_new,"admitted_regions":admitted_new,
           "region_active_species":{r:int(aR[:,mask&(reg==r)].any(1).sum()) for r in admitted}}
        o["results"]={}
        o["primary_pass"]=False
        if len(admitted_new)<4:
            o["status"]="SUPPORT_STOP"
        else:
            o["status"]="SCORING";save(o)
            for label,y in (("centered_wing",Yres[:,:2]),("raw_wing",Yraw[:,:2]),("family_wing",Yfam[:,:2]),
                            ("centered_log_mass",Yres[:,2:3])):
                rec={}
                for gr in GRAINS:
                    rec[str(gr)]=score_cont(X,y,RR,RG,admitted_new,gr)
                o["results"][label]=rec
                save(o)
            o["primary_pass"]=all(z["pass"] for z in o["results"]["centered_wing"].values())
            o["status"]="COMPLETE"
        save(o)
        print("V55_RESULT="+json.dumps({k:o[k] for k in ("status","scope","replay","physical_roster","within_A_support","results","primary_pass","original_sdm_admitted")},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise

def finite_difference(x,y,tr,w):
    # Re-use exact ridge function with two synthetic evaluation rows. Only training data determine endpoints.
    mu=w@x[tr];sd=float(np.sqrt(w@((x[tr,13]-mu[13])**2)))
    if sd<=1e-12:return None
    lo=max(float(x[tr,13].min()),float(mu[13]-sd))
    hi=min(float(x[tr,13].max()),float(mu[13]+sd))
    if hi-lo<=1e-12:return None
    synthetic=np.tile(mu,(2,1));synthetic[:,13]=[lo,hi]
    XX=np.vstack([x[tr],synthetic]);YY=np.vstack([y[tr],np.zeros((2,y.shape[1]))])
    train=np.arange(len(XX))<len(w)
    p=prior.ridge(XX,YY,train,~train,w,.1,False)
    return {"contrast_per_training_SD":((p[1]-p[0])*sd/(hi-lo)).tolist(),"ratio_interval_width":hi-lo,
            "training_ratio_SD":sd}

def score_cont(X,Y,rc,reg,regions,g):
    out={};names=("N","B","H","V")
    for r in regions:
        q=reg==r;x=X[q];y=Y[q];rr=rc[q];rg=reg[q]
        b=np.unique(rr//g,axis=0,return_inverse=True)[1];f=native_block_folds(rr,g)
        sc=np.full((len(y),4,y.shape[1]),np.nan);folds=[]
        for k in range(5):
            te=f==k;tr=~te;assert not set(b[tr])&set(b[te])
            w=balanced_weights(rg[tr],b[tr]);wt=balanced_weights(rg[te],b[te])
            ps=[np.broadcast_to(w@y[tr],y[te].shape)]
            ps.extend(prior.ridge(x[:,:n],y,tr,te,w,.1,False) for n in (10,13,14))
            for i,p in enumerate(ps):sc[te,i]=(p-y[te])**2
            fm=np.einsum("i,imc->mc",wt,sc[te])
            folds.append({"fold":k,"cells":int(te.sum()),"blocks":len(set(b[te])),
              "V_H":float((fm[2]-fm[3]).sum()),"axis_gain":(fm[2]-fm[3]).tolist(),
              "profile_contrast":finite_difference(x,y,tr,w)})
        assert np.isfinite(sc).all()
        w=balanced_weights(rg,b)
        by=np.einsum("i,imc->mc",w,sc)
        blocks=np.stack([(sc[b==j,2]-sc[b==j,3]).mean(0) for j in np.unique(b)])
        assert np.allclose(blocks.mean(0),by[2]-by[3])
        out[r]={"mse":dict(zip(names,by.sum(1).tolist())),"axis_mse":dict(zip(names,by.tolist())),
            "V_H":float((by[2]-by[3]).sum()),"V_N":float((by[0]-by[3]).sum()),
            "positive_blocks":int((blocks.sum(1)>0).sum()),"blocks":len(blocks),
            "block_gains":blocks.sum(1).tolist(),"folds":folds}
    a={m:np.array([out[r]["mse"][m] for r in regions]) for m in names}
    axis={m:np.array([out[r]["axis_mse"][m] for r in regions]).mean(0).tolist() for m in names}
    d=a["H"]-a["V"];dn=a["N"]-a["V"]
    loo=(d.sum()-d)/(len(d)-1)
    positive=int((d>0).sum())
    # Region-equal weighting retained when deleting a block within one region.
    block_loo=[]
    for i,r in enumerate(regions):
        bg=np.array(out[r]["block_gains"])
        assert len(bg)>1
        block_loo.extend(((d.sum()-d[i]+(bg.sum()-bg)/(len(bg)-1))/len(d)).tolist())
    return {"MSE":{m:float(x.mean()) for m,x in a.items()},"axis_MSE":axis,
            "V_H_gain":float(d.mean()),"relative_V_H_percent":float(100*d.mean()/a["H"].mean()) if a["H"].mean()>0 else None,
            "V_N_gain":float(dn.mean()),"regions_improved":positive,
            "min_omit_region_gain":float(loo.min()),"omit_one_block_gain_range":[min(block_loo),max(block_loo)],
            "pass":bool(d.mean()>0 and dn.mean()>0 and positive>=math.ceil(2*len(d)/3) and loo.min()>0),
            "regions":out}
if __name__=="__main__":main()
