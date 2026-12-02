"""V1: real layered geographic arrays; potential ranges x capture-rate profiles only."""
import itertools,json,math,subprocess,sys
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from scipy.special import expit,logit

sys.path.insert(0,str(Path("prospective/macro_community_fd").resolve()))
from macro_fd_v4_global_ranges import read_ranges
from macro_fd_v5_structure import edges,check_overlap,gedi
from macro_fd_v16_batamp_structure import ENV_HASH

OUT=Path("layered_model_output");OUT.mkdir(exist_ok=True)
SOURCE=Path("prospective/multiforest_capture_strata/species_counts_extract.json")
SOURCE_BLOB="af3d8a6c86e21ed2cf89a72a39410b1c7e76033f"
EFFORT={"Bernard":(2323.,1075.),"Gregorin":(138240.,34560.)}
HEIGHTS={"Bernard":[1.25,23.5],"Gregorin":[2.5,15.5]}
R={"status":"START","scope":"potential range mass x relative capture-rate allocation; not occupancy or actual flight height"}
def save():
    (OUT/"receipt.json").write_text(json.dumps(R,indent=2,allow_nan=False)+"\n")
    print("LAYERED_STAGE="+R["status"],flush=True)
def need(x,msg):
    if not x:raise ValueError(msg)
def rate_share(u,l,el,eu):
    return (u/eu)/(u/eu+l/el)
def overlap(p,q):
    return float(np.minimum(p,q).sum())
def selftest():
    p=np.array([.5,.5,0.]);r=np.array([0.,.5,.5])
    a=np.array([.2,.8]);b=np.array([.8,.2])
    need(np.isclose(overlap(p,r),.5),"horizontal")
    need(np.isclose(overlap(a[:,None]*p,b[:,None]*r),.2),"layer overlap")
    need(np.isclose(overlap(a[:,None]*p,a[:,None]*r),.5),"common layer")
    need(np.isclose(rate_share(10,10,2,1),2/3),"effort correction")
def load_profiles():
    need(subprocess.check_output(["git","hash-object",str(SOURCE)],text=True).strip()==SOURCE_BLOB,"source blob")
    z=json.loads(SOURCE.read_text())
    out={}
    rng=np.random.default_rng(20261202)
    import re
    for study,(el,eu) in EFFORT.items():
        prof={}
        for name,l,u,*_ in z[study]["rows"]:
            if not re.fullmatch(r"[A-Za-z]+ [a-z-]+",name) or l+u<5:continue
            s=name.casefold().replace(" ","_")
            need(s not in prof and min(l,u)>=0 and int(l)==l and int(u)==u,"count row")
            q=rate_share(u+.5,l+.5,el,eu)
            x=rng.beta(u+.5,l+.5,size=1999)
            draws=rate_share(x,1-x,el,eu)
            prof[s]={"species":s,"lower_count":l,"upper_count":u,"q_upper":q,
                "q_capture_raw":u/(l+u),"q_rate_unsmoothed":rate_share(u,l,el,eu),
                "q_upper_95":np.quantile(draws,[.025,.975]).tolist(),"draws":draws}
        out[study]=prof
    need(len(out["Bernard"])==25 and len(out["Gregorin"])==13,"source roster")
    return out
def transfer(profiles):
    a,b=EFFORT
    common=sorted(set(profiles[a])&set(profiles[b]))
    rr={"common_species":common,"n_common":len(common),"directions":{},"scope":"two-landscape relative capture-rate transfer, conditional on counts/efforts"}
    rows=[]
    if len(common)<5:
        rr["status"]="SUPPORT_STOP";return rr
    for src,tgt in [(a,b),(b,a)]:
        p=profiles[src];z=profiles[tgt];el,eu=EFFORT[tgt]
        neutral=float(np.mean([v["q_upper"] for v in p.values()]))
        def predict(q):return float(expit(logit(q)+math.log(eu/el)))
        pn=predict(neutral)
        scores=[]
        for s in common:
            q=p[s]["q_upper"];pt=predict(q);u=z[s]["upper_count"];l=z[s]["lower_count"]
            def score(pr):return (u*math.log(pr)+l*math.log1p(-pr))/(u+l)
            ln=score(pn);lp=score(pt);scores.append(lp-ln)
            rows.append({"source":src,"target":tgt,"species":s,"source_q_upper":q,"target_q_upper":z[s]["q_upper"],"predicted_target_recorded_fraction":pt,"neutral_target_recorded_fraction":pn,"log_score_gain":lp-ln})
        rr["directions"][src+"_to_"+tgt]={"mean_nats_per_capture_equal_species":float(np.mean(scores)),"positive_species":int((np.array(scores)>0).sum()),"n":len(scores),"neutral_source_q":neutral}
    pd.DataFrame(rows).to_csv(OUT/"transfer.csv",index=False)
    rr["status"]="DESCRIPTIVE_ONLY"
    return rr
def tiff(path,arr,crs,T,labels,mask):
    with rasterio.open(path,"w",driver="GTiff",height=arr.shape[1],width=arr.shape[2],count=len(arr),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as dst:
        for i,(v,label) in enumerate(zip(arr,labels),1):
            dst.write(np.where(mask,v,-9999.).astype(np.float32),i)
            dst.set_band_description(i,label)
        dst.update_tags(scope="normalized potential mass, not occupancy probability",layer="lower/upper capture strata, not exact altitude")
def main():
    selftest()
    profiles=load_profiles()
    R["source_blob"]=SOURCE_BLOB
    R["profile_species"]={k:len(v) for k,v in profiles.items()}
    R["transfer"]=transfer(profiles)
    R["status"]="RANGE_REPLAY";save()
    source={}
    names,X,shape,crs,T=read_ranges(source)
    R["range_source"]=source["range_source"]
    check_overlap();tx,ty=edges(T,shape)
    R["status"]="GEDI_REPLAY";save()
    veg,vc=gedi(source,tx,ty)
    need({k:v["sha256"] for k,v in source["GEDI"]["metrics"].items()}==ENV_HASH,"GEDI hash")
    R["GEDI"]=source["GEDI"]
    need(veg.shape==(int(np.prod(shape)),4),"environment shape")
    # Same native grid for every species; whole-cell GEDI latitude.
    inv=Transformer.from_crs(crs,4326,always_xy=True)
    xx=T.c+(np.arange(shape[1])+.5)*T.a
    yy=T.f+(np.arange(shape[0])+.5)*T.e
    lon=np.asarray(inv.transform(xx,np.zeros_like(xx))[0])
    lat=np.asarray(inv.transform(np.zeros_like(yy),yy)[1])
    ye=T.f+np.arange(shape[0]+1)*T.e
    edge=np.asarray(inv.transform(np.zeros_like(ye),ye)[1])
    latok=(np.maximum(edge[:-1],edge[1:])<=51.6)&(np.minimum(edge[:-1],edge[1:])>=-51.6)
    box=(latok&(lat>=-35)&(lat<=25))[:,None]&((lon>=-110)&(lon<=-34))[None,:]
    forest=(vc>=.5)&np.isfinite(veg).all(1)&(veg[:,0]>5)&(veg[:,1]>=.3)&(veg[:,2]>0)
    mask=box.ravel()&forest
    need(mask.any(),"empty forest domain")
    R["domain"]={"cells":int(mask.sum()),"shape":list(shape),"crs":str(crs),"affine":list(T)[:6],"box":[-110,-35,-34,25],"forest_filter":"RH98>5, cover>=.3, PAI>0, common coverage>=.5"}
    tiff(OUT/"forest_domain.tif",mask.reshape(1,*shape).astype(float),crs,T,["admitted_forest_landscape"],np.ones(shape,bool))
    idx={n:i for i,n in enumerate(names)}
    manifests=[];R["scenarios"]={}
    for study,prof in profiles.items():
        labels=[];horizontal=[];joint=[];allprofiles=[];missing=[];empty=[];species=[]
        for s,pr in sorted(prof.items()):
            if s not in idx:missing.append(s);continue
            m=X[idx[s]]&mask
            n=int(m.sum())
            if n==0:empty.append(s);continue
            q=pr["q_upper"];p=m.astype(float)/n
            j=np.stack([(1-q)*p,q*p])
            need(np.isclose(p.sum(),1) and np.isclose(j.sum(),1) and np.allclose(j.sum(0),p),"mass conservation")
            species.append(s);horizontal.append(p);joint.append(j)
            labels.extend([s+"__lower",s+"__upper"])
            rec={k:v for k,v in pr.items() if k!="draws"}
            rec.update(study=study,positive_cells=n,layer_heights_m=HEIGHTS[study],lower_effort=EFFORT[study][0],upper_effort=EFFORT[study][1])
            allprofiles.append(rec);manifests.append(rec)
        need(len(species)>=2,"mapped species support")
        H=np.stack(horizontal);J=np.stack(joint)
        stem=study.lower()
        np.savez_compressed(OUT/(stem+"_potential_layer_mass.npz"),species=np.array(species),horizontal=H.reshape(-1,*shape),joint=J.reshape(-1,2,*shape),valid_mask=mask.reshape(shape),affine=np.asarray(list(T)[:6]),crs=np.array(str(crs)),layer_names=np.array(["lower","upper"]))
        tiff(OUT/(stem+"_potential_layer_mass.tif"),J.reshape(-1,*shape),crs,T,labels,mask.reshape(shape))
        pairs=[];err=0.
        for i,j in itertools.combinations(range(len(species)),2):
            a,b=species[i],species[j]
            u,v=prof[a],prof[b];q,r=u["q_upper"],v["q_upper"]
            ni=int(np.count_nonzero(H[i]));nj=int(np.count_nonzero(H[j]))
            inter=int(np.count_nonzero((H[i]>0)&(H[j]>0)))
            o2=inter*min(1/ni,1/nj)
            o3=inter*(min((1-q)/ni,(1-r)/nj)+min(q/ni,r/nj))
            err=max(err,abs(o2-overlap(H[i],H[j])),abs(o3-overlap(J[i],J[j])))
            need(o3<=o2+1e-12 and o3>=-1e-12,"overlap bound")
            need(abs(inter*(min(.5/ni,.5/nj)+min(.5/ni,.5/nj))-o2)<1e-12,"common q baseline")
            x,y=u["draws"],v["draws"]
            dr=inter*(np.minimum((1-x)/ni,(1-y)/nj)+np.minimum(x/ni,y/nj))
            need((dr<=o2+1e-12).all(),"draw overlap")
            ci=np.quantile(dr,[.025,.975]);di=np.quantile(o2-dr,[.025,.975])
            pairs.append({"study":study,"a":a,"b":b,"shared_cells":inter,"O2":o2,"O3":o3,"delta":o2-o3,"O3_q025":ci[0],"O3_q975":ci[1],"delta_q025":di[0],"delta_q975":di[1],"shared_support_conditional_overlap":1-abs(q-r) if inter else np.nan})
        need(err<1e-12,"direct array replay")
        tab=pd.DataFrame(pairs);tab.to_csv(OUT/(stem+"_overlap.csv"),index=False)
        s=tab[tab.shared_cells.gt(0)]
        R["scenarios"][study]={"mapped_species":len(species),"missing_names":missing,"empty_ranges":empty,"all_pairs":len(tab),"shared_pairs":len(s),"mean_O2_shared":float(s.O2.mean()) if len(s) else None,"mean_O3_shared":float(s.O3.mean()) if len(s) else None,"mean_delta_shared":float(s.delta.mean()) if len(s) else None,"median_delta_shared":float(s.delta.median()) if len(s) else None,"mean_shared_support_overlap":float(s.shared_support_conditional_overlap.mean()) if len(s) else None,"max_array_replay_error":err}
        # Predetermined example: most captured species among mapped roster, not greatest overlap reduction.
        k=max(range(len(species)),key=lambda i:(prof[species[i]]["lower_count"]+prof[species[i]]["upper_count"],species[i]))
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        rr,cc=np.where(mask.reshape(shape));r0,r1,c0,c1=rr.min(),rr.max()+1,cc.min(),cc.max()+1
        fig,axs=plt.subplots(1,2,figsize=(9,4.6),constrained_layout=True)
        v=J[k].reshape(2,*shape);mx=float(v.max())
        for l,ax in enumerate(axs):
            z=v[l,r0:r1,c0:c1].copy();z[~mask.reshape(shape)[r0:r1,c0:c1]]=np.nan
            im=ax.imshow(z,vmin=0,vmax=mx,cmap="viridis",interpolation="nearest")
            ax.set_title(("Lower","Upper")[l]+" capture stratum")
            ax.set_xticks([]);ax.set_yticks([])
        fig.colorbar(im,ax=axs,shrink=.75,label="Normalized potential mass per cell")
        fig.suptitle(study+" | "+species[k].replace("_"," ")+"\nExpert range × fixed effort-adjusted capture profile; not occupancy")
        fig.savefig(OUT/(stem+"_example.png"),dpi=160);plt.close(fig)
    (OUT/"profiles_manifest.json").write_text(json.dumps(manifests,indent=2,allow_nan=False)+"\n")
    R["status"]="COMPLETE";save()
    print("LAYERED_RESULT="+json.dumps({k:R[k] for k in ["status","scope","profile_species","domain","scenarios","transfer"]},separators=(",",":"),allow_nan=False),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        R["last_status"]=R["status"];R["status"]="STOP";R["error"]=type(e).__name__
        if isinstance(e,(ValueError,AssertionError)):R["validation"]=str(e)[:200]
        save();raise
