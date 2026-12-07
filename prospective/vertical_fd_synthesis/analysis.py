"""Reuse frozen layer allocations and predictions; no fitting."""
from pathlib import Path
import argparse,json,hashlib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from scipy.spatial.distance import cdist
from netCDF4 import Dataset
from threadpoolctl import threadpool_limits
HERE=Path(__file__).resolve().parent
BASE=HERE.parent/"macro_community_fd/wing_call_transfer/functional_layer_manuscript"
SRC=BASE/"all_pair_layer_transfer"
OLD=BASE/"ecological_niche_atlas/neotropical_diversity"
OUT=HERE/"results"
PINS={SRC/"bat_layer_sdm.nc":"c12bda019154a175907be581927563987136111b",SRC/"node_ages.npz":"f94a6f2547711512d8191e69861d331936bfc12a",BASE/"traits.csv":"4918c802c8eced5472e6e6bf791ee597abd6973f",BASE/"global_strategy_layers/observed_species_strategy.csv":"cd6ff6b0c3bddb43e74635995e8fe47d1da34c0c",SRC/"pair_rank/vegetation/reported_traits.csv":"8a3a615e08a42f15df6baf319bd5393d13d801fa"}
MODELS=["old_BM","old_canopy","reml_phylogeny","reml_canopy"]
METRICS=["species_TV","species_f","phy_B","phy_f","wing_B","wing_f","call_B","call_f","diet_f","fineARPF_f","plant_diff","upper_mass"]
def blob(p):
    b=p.read_bytes();return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def arr(ds,k):return np.ma.filled(ds[k][:],np.nan).astype(float)
def rho(a,b):
    a,b=np.asarray(a),np.asarray(b)
    if len(a)<3 or np.ptp(a)<1e-12 or np.ptp(b)<1e-12:return None
    return float(spearmanr(a,b).statistic)
def load_traits():
    for p,h in PINS.items():assert blob(p)==h,p
    with np.load(SRC/"node_ages.npz") as a:
        names=a["names"].tolist();ages=2*a["ages_ma"].astype(float).mean(0)
    n=len(names);assert len(set(names))==n and np.allclose(np.diag(ages),0)
    t=pd.read_csv(BASE/"traits.csv").drop_duplicates("species",keep="last").set_index("species")
    s=pd.read_csv(BASE/"global_strategy_layers/observed_species_strategy.csv").drop_duplicates("species",keep="last").set_index("species")
    c=pd.read_csv(SRC/"pair_rank/vegetation/reported_traits.csv").drop_duplicates("species",keep="last").set_index("species")
    defs={"wing":(t,["AR","WL_N_m2"],True),"call":(t,["PF","duration","Band"],True),"diet":(s,["dphy_plant","dphy_vertebrate","dphy_invertebrate"],False),"fineARPF":(c,["aspect.ratio","peak.f"],True)}
    dist={"species":1-np.eye(n),"phy":ages};scales={}
    for k,(tab,cols,log) in defs.items():
        a=tab.reindex(names)[cols].apply(pd.to_numeric,errors="coerce").to_numpy(float)
        if log:a=np.log(np.where(a>0,a,np.nan))
        else:a=a/100
        good=np.isfinite(a).all(1);u=a[good];mu=u.mean(0);sd=u.std(0);a[good]=(u-mu)/np.where(sd>1e-12,sd,1)
        dist[k]=cdist(a,a,metric="sqeuclidean")
        scales[k]={"n":int(good.sum()),"mu":mu.tolist(),"sd":sd.tolist()}
    plant=pd.to_numeric(s.reindex(names).dphy_plant,errors="coerce").to_numpy()/100
    return names,dist,plant,scales
def part(ids,H,q,D):
    valid=np.isfinite(np.diag(D)[ids]);ids=ids[valid];H=H[valid];q=q[valid];n=len(ids)
    if n<5:return {}
    w=H/H.sum();m=float(w@q)
    if not 1e-12<m<1-1e-12:return {}
    u=w*q/m;l=w*(1-q)/(1-m);d=D[np.ix_(ids,ids)]
    Q=float(w@d@w);U=float(u@d@u);L=float(l@d@l);C=float(u@d@l)
    B=m*(1-m)*(2*C-U-L)
    assert abs(Q-((1-m)*L+m*U+B))<1e-7 and B>=-1e-7
    return {"n":n,"Q":Q,"B":max(0.,B),"f":max(0.,B)/Q if Q>1e-12 else np.nan,"tv":.5*np.abs(u-l).sum(),"m":m}
def read(ids,H,q,D,plant):
    ids=np.asarray(ids,int);H=np.asarray(H,float);q=np.asarray(q,float)
    out={"n":len(ids)}
    for k,d in D.items():
        p=part(ids,H,q,d)
        if not p:continue
        for a in ["Q","B","f"]:out[k+"_"+a]=p[a]
        out[k+"_n"]=p["n"]
        if k=="species":out.update(species_TV=p["tv"],upper_mass=p["m"])
    good=np.isfinite(plant[ids]);x=plant[ids][good];h=H[good];v=q[good]
    if good.sum()>=5 and h@v>1e-12 and h@(1-v)>1e-12:
        out.update(plant_n=int(good.sum()),plant_diff=float((h*v)@x/(h@v)-(h*(1-v))@x/(h@(1-v))))
    return out
def map_metrics(new,lookup,D,plant):
    with Dataset(SRC/"bat_layer_sdm.nc") as a,Dataset(new) as b:
        labels=list(a["species"][:]);assert labels==list(b["species"][:])
        H=arr(a,"horizontal_suitability");H2=arr(b,"horizontal_suitability")
        assert np.array_equal(H,H2,equal_nan=True)
        mask=np.isfinite(H)&(H>0)
        assert mask.sum()==28810 and mask.any((1,2)).sum()==71 and mask.any(0).sum()==619
        assert np.array_equal(mask,np.isfinite(H))
        assert list(a["model"][:])==["BM","canopy_BM","canopy_BM_trait_roster","canopy_traits"]
        assert list(b["model"][:])==["reml_phylogeny","reml_canopy_scenario"]
        Z=np.concatenate([arr(a,"relative_suitability")[:2],arr(b,"relative_suitability")],0)
        assert np.array_equal(np.isfinite(Z).all(2),np.broadcast_to(mask,(4,)+mask.shape))
        mass=float(np.nanmax(abs(Z.sum(2)-H[None])));assert mass<2e-7
        total=Z.sum(2);q=np.divide(Z[:,:,1],total,out=np.full_like(Z[:,:,1],np.nan),where=np.isfinite(total)&(total>0))
        h=H.reshape(len(labels),-1);q=q.reshape(4,len(labels),-1)
        lat=arr(a,"lat").ravel();lon=arr(a,"lon").ravel();canopy=arr(a,"woody_canopy_height").ravel()
        assert len(lat)==len(lon)==len(canopy)==h.shape[1]
        assert np.allclose(canopy,arr(b,"woody_canopy_height").ravel(),equal_nan=True)
        ids=np.array([lookup[x] for x in labels]);rows=[]
        for i in np.flatnonzero(np.isfinite(h).any(0)):
            good=np.isfinite(h[:,i]);w=h[good,i];sp=ids[good]
            for j,m in enumerate(MODELS+["uniform"]):
                v=q[j,good,i] if j<4 else np.full(len(sp),.5)
                assert np.isfinite(v).all() and ((v>=0)&(v<=1)).all()
                rows.append(dict(cell=int(i),lat=lat[i],lon=lon[i],canopy=canopy[i],model=m,**read(sp,w,v,D,plant)))
        return pd.DataFrame(rows),mass
def map_summary(x):
    prior=json.loads((OLD/"summary.json").read_text())["map"]["decomposition"]
    old=x.query("model=='old_canopy'").set_index("cell")
    for k in METRICS:
        s=old.dropna(subset=[k]);p=prior[k]
        assert len(s)==p["n"],(k,len(s),p["n"])
        assert abs(s[k].mean()-p["full_mean"])<1e-5,(k,s[k].mean(),p["full_mean"])
        assert abs(rho(s.canopy,s[k])-p["rho_canopy_full"])<1e-5,(k,"rho")
    rows=[]
    for k in METRICS:
        p=x.pivot(index="cell",columns="model",values=k).dropna()
        can=old.loc[p.index,"canopy"];lat=old.loc[p.index,"lat"]
        n=int(np.ceil(len(p)/4));assert n>0
        def top(v):return set(v.sort_values(ascending=False,kind="stable").index[:n])
        oldtop=top(p.old_canopy)
        for m in MODELS+["uniform"]:
            v=p[m];t=top(v)
            rows.append(dict(metric=k,model=m,cells=len(p),mean=v.mean(),sd=v.std(ddof=0),
                             rho_canopy=rho(can,v),rho_lat=rho(lat,v),rho_old_canopy=rho(p.old_canopy,v),
                             top_quartile_J=len(t&oldtop)/len(t|oldtop) if m!="uniform" else None,
                             cutoff_ties=int((v==v.sort_values(ascending=False).iloc[n-1]).sum()),
                             mean_range_four=float((p[MODELS].max(1)-p[MODELS].min(1)).mean())))
    return pd.DataFrame(rows)
def held_metrics(path,lookup,D,plant):
    a=pd.read_csv(path,keep_default_na=False).query("domain=='mapped13'").copy()
    key=["holdout","forest","condition","species"]
    assert not a.duplicated(key+["model"]).any()
    x=a[a.model=="null"][key+["high","records","effort_ratio"]].set_index(key).join(a.pivot(index=key,columns="model",values="p")).reset_index()
    assert x[["null","phylogeny","canopy"]].notna().all().all()
    x["obs"]=x.high/x.records
    rows=[];panels=[]
    for (h,f,c),g in x.groupby(key[:3]):
        ids=[lookup[s] for s in g.species];w=np.ones(len(g))
        assert len(set(ids))==len(ids) and g.effort_ratio.nunique()==1
        a=read(ids,w,g.obs.to_numpy(),D,plant)
        panels.append(dict(holdout=h,forest=f,condition=c,n=len(g),records=int(g.records.sum()),eligible_metrics=sum(k in a and np.isfinite(a[k]) for k in METRICS),effort_ratio=g.effort_ratio.iloc[0]))
        for m in ["null","phylogeny","canopy"]:
            b=read(ids,w,g[m].to_numpy(),D,plant)
            for k in METRICS:
                if k not in a or not np.isfinite(a[k]):continue
                assert k in b and np.isfinite(b[k]),(h,f,c,m,k)
                rows.append(dict(holdout=h,forest=f,condition=c,metric=k,model=m,obs=a[k],pred=b[k],ae=abs(b[k]-a[k]),bias=b[k]-a[k]))
    d=pd.DataFrame(rows);panel=pd.DataFrame(panels)
    f=d.groupby(["holdout","forest","metric","model"])[["obs","pred","ae","bias"]].mean().reset_index()
    result=[]
    for (h,k),g in f.groupby(["holdout","metric"]):
        w=g.pivot(index="forest",columns="model",values="ae");assert w.notna().all().all()
        for m,v in g.groupby("model"):
            result.append(dict(holdout=h,metric=k,model=m,forests=len(v),MAE=v.ae.mean(),bias=v.bias.mean(),mean_obs=v.obs.mean(),mean_pred=v.pred.mean(),
                               wins_null=int((w[m]<w["null"]-1e-12).sum()),wins_phylogeny=int((w[m]<w["phylogeny"]-1e-12).sum()),
                               sign_correct=int(((np.sign(v.obs)==np.sign(v.pred))&(abs(v.obs)>1e-12)).sum()) if k=="plant_diff" else None,
                               sign_eligible=int((abs(v.obs)>1e-12).sum()) if k=="plant_diff" else None))
    return d,f,panel,pd.DataFrame(result)
def main(path):
    OUT.mkdir(exist_ok=True)
    names,D,plant,scales=load_traits();lookup={s:i for i,s in enumerate(names)}
    x,mass=map_metrics(path/"updated_layer_sdm.nc",lookup,D,plant);s=map_summary(x)
    d,f,p,h=held_metrics(path/"held_rows.csv",lookup,D,plant)
    x.to_csv(OUT/"map_cells.csv",index=False);s.to_csv(OUT/"map_summary.csv",index=False)
    d.to_csv(OUT/"held_panel_metrics.csv",index=False);f.to_csv(OUT/"held_forest_metrics.csv",index=False);p.to_csv(OUT/"held_support.csv",index=False);h.to_csv(OUT/"held_summary.csv",index=False)
    report={"status":"COMPLETE_DESCRIPTIVE","mapped_species":71,"mapped_cells":619,"species_cells":28810,"mass_error":mass,"old_map_replay":True,"scales":scales,"source_run":47764478918,"source_artifact":16034299794,"no_refit":True}
    (OUT/"report.json").write_text(json.dumps(report,indent=2)+"\n")
    print("FD_MAP",json.dumps(report))
    print("MAP SUMMARY");print(s[s.model!="uniform"].to_string(index=False))
    print("HELD SUPPORT");print(p.groupby("holdout").agg(forests=("forest","nunique"),panels=("condition","size"),eligible=("eligible_metrics",lambda x:int((x>0).sum()))).to_string())
    print("HELD SUMMARY");print(h.to_string(index=False))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("artifact",type=Path);args=p.parse_args()
    with threadpool_limits(limits=1):main(args.artifact)
