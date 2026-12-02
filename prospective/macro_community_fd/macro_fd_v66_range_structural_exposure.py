"""V66: exact nested structural exposure moments, fixed regional support."""
import hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS,META,blob
import macro_fd_v5_structure as v5
import macro_fd_v65_within_pixel_heterogeneity as v65
from macro_fd_v16_batamp_structure import CLIM_HASH
OUT=Path("v66_range_structural_exposure.json")
REGS=["North_America","East_Asia","South_America","Africa"]
DESIGNS=("cell","block5","block10")
BANDS=("short","middle","long")
AXES=("RH98","lower_PAVD_fraction")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V66_STAGE="+o["status"],flush=True)

def weights(rc,design):
    if design=="cell":return np.full(len(rc),1/len(rc))
    g=int(design[5:])
    _,inv,count=np.unique(rc//g,axis=0,return_inverse=True,return_counts=True)
    w=1/(len(count)*count[inv]);assert abs(w.sum()-1)<1e-10
    return w

def moments(m,b,w,p):
    assert len(m)==len(b)==len(w)==len(p) and abs(p.sum()-1)<1e-10
    mu=p@m
    A=p@((m-mu)**2);B=p@b;W=p@w
    T=A+B+W;ref=p@(m*m+b+w)-mu*mu
    err=float(np.max(abs(T-ref)/(1+abs(T))))
    assert err<1e-10 and np.all(T>=0)
    return np.stack([A,B,W,T]),err

def summarize_rows(rows,omit=None):
    rows=[r for r in rows if r["family"]!=omit]
    if not rows:return None
    fam=sorted(set(r["family"] for r in rows))
    p=np.zeros(len(rows))
    for f in fam:
        ix=[i for i,r in enumerate(rows) if r["family"]==f]
        gens=sorted(set(rows[i]["genus"] for i in ix))
        for g in gens:
            j=[i for i in ix if rows[i]["genus"]==g]
            p[j]=1/(len(fam)*len(gens)*len(j))
    assert abs(p.sum()-1)<1e-10
    arr=np.stack([r["metrics"] for r in rows])
    return {"species":len(rows),"families":len(fam),"genera":len(set(r["genus"] for r in rows)),
        "family_species_counts":{f:sum(r["family"]==f for r in rows) for f in fam},
        "weighted_mean":np.einsum("i,ijk->jk",p,arr).tolist(),
        "species_mean":arr.mean(0).tolist(),"species_quantiles":np.quantile(arr,[0,.25,.5,.75,1],axis=0).tolist(),
        "supported_cells_quantiles":np.quantile([r["cells"] for r in rows],[0,.25,.5,.75,1]).tolist(),
        "regional_range_coverage_quantiles":np.quantile([r["coverage"] for r in rows],[0,.25,.5,.75,1]).tolist(),
        "global_range_cells_quantiles":np.quantile([r["global_cells"] for r in rows],[0,.25,.5,.75,1]).tolist()}

def replay_v65(names,R,rc,reg,lat,domain,clim,cc,old,oc,V,vc,T,o):
    w=wing(o);match=np.array([n in w.index for n in names]);assert int(match.sum())==264
    nm=np.array(names)[match];RR=R[match]
    meta=pd.read_csv(Path("phylacine")/META)
    fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
    family=np.array([fam[n] for n in nm]);assert len(set(family))==18
    z=w.loc[nm,["AR","WL_N_m2","mass_g_physical"]].to_numpy(float)
    z[:,1:]=np.log(z[:,1:]);z=(z-z.mean(0))/z.std(0);z[:,:2]/=np.sqrt(2)
    total=R.sum(0);rich=RR.sum(0);cov=np.divide(rich,total,out=np.zeros_like(total,float),where=total>0)
    eligible=(rich>=5)&(cov>=.2);assert int(eligible.sum())==9310
    base=eligible&domain&(cc>=.5)&(oc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(old).all(1)&np.isin(reg,REGS)
    assert [int((base&(reg==r)).sum()) for r in REGS]==[413,426,883,522]
    A,E,k,nfam,err=v65.dispersion(RR,z,family)
    support=base&(vc>=.5)&np.isfinite(V).all(1)&(k>=3)&np.isfinite(A).all(1)&np.isfinite(E).all(1)
    assert int(support.sum())==2234
    ref=json.loads((Path(__file__).parent/"V65_WITHIN_PIXEL_HETEROGENEITY_RESULT.json").read_text())["support"]["regions"]
    errors=[]
    for r in REGS:
        q=support&(reg==r);x=V[q]
        assert int(q.sum())==ref[r]["cells"]
        p=weights(rc[q],"block5")
        share=x[:,6:8]/(x[:,4:6]+x[:,6:8])
        assert np.isfinite(share).all()
        errors.append(float(np.max(abs(p@share-np.array(ref[r]["within_share_weighted_mean"])))))
    assert max(errors)<1e-10
    o["V65_replay"]={"original_cells":int(base.sum()),"scored_cells":int(support.sum()),"maximum_share_error":max(errors),"dispersion_error":err}

def evaluate(R,rc,reg,eligible,V,family,genus,names,o):
    all_rows={d:{r:{b:[] for b in BANDS} for r in REGS} for d in DESIGNS}
    counts={};errors=[];active=set();background={}
    global_count=R.sum(1)
    for r in REGS:
        q=np.flatnonzero(eligible&(reg==r))
        region_cells=np.flatnonzero(reg==r)
        bg_coords=rc[q];m=V[q][:,[0,3]];b=V[q,4:6];w=V[q,6:8]
        n5=len(np.unique(bg_coords//5,axis=0));n10=len(np.unique(bg_coords//10,axis=0))
        support_gate=len(q)>=100 and min(n5,n10)>=10
        counts[r]={"eligible_cells":len(q),"blocks5":n5,"blocks10":n10,"environment_gate":support_gate,
            "mapped_regional_species":int(R[:,region_cells].any(1).sum()),"species_with_any_support":int(R[:,q].any(1).sum()),
            "attrition":{"lt5_cells":0,"lt3_fine_blocks":0,"lt2_coarse_blocks":0},"bands":dict.fromkeys(BANDS,0)}
        if not support_gate:continue
        BG={}
        for d in DESIGNS:
            bg,e=moments(m,b,w,weights(bg_coords,d));errors.append(e)
            assert np.all(bg>0), "zero regional background component"
            BG[d]=bg
        background[r]={d:v.tolist() for d,v in BG.items()}
        for s in range(len(R)):
            ix=np.flatnonzero(R[s,q])
            if not len(ix):continue
            if len(ix)<5:counts[r]["attrition"]["lt5_cells"]+=1;continue
            coords=bg_coords[ix]
            if len(np.unique(coords//5,axis=0))<3:counts[r]["attrition"]["lt3_fine_blocks"]+=1;continue
            if len(np.unique(coords//10,axis=0))<2:counts[r]["attrition"]["lt2_coarse_blocks"]+=1;continue
            active.add(s)
            band="short" if len(ix)<32 else "middle" if len(ix)<128 else "long"
            counts[r]["bands"][band]+=1
            regional=int(R[s,region_cells].sum());assert regional>=len(ix)
            for d in DESIGNS:
                a,e=moments(m[ix],b[ix],w[ix],weights(coords,d));errors.append(e)
                bg=BG[d];coarse=a[0]/bg[0];full=a[3]/bg[3]
                # B and W nonnegative; use exact weighted sum identity even if a component is zero.
                ratio=np.divide(a,bg,out=np.full_like(a,np.nan),where=bg>0)
                assert np.allclose(full,np.sum(ratio[:3]*bg[:3],axis=0)/bg[3],atol=1e-10)
                rec=(np.stack([coarse,full,full-coarse,(a[1]+a[2])/a[3],a[2]/a[3],*a,ratio[1],ratio[2]]))
                assert np.isfinite(rec).all()
                all_rows[d][r][band].append({"family":family[s],"genus":genus[s],"cells":len(ix),"coverage":len(ix)/regional,"global_cells":int(global_count[s]),"metrics":rec})
    o["support"]={"regions":counts,"unique_admitted_species":len(active),"maximum_moment_identity_error":max(errors,default=0)}
    o["background_moments"]=background
    o["metric_order"]=["rho_coarse","rho_total","delta","fine_share","within12_share","A","B","W","T","rho_between12","rho_within12"]
    o["axis_order"]=list(AXES)
    o["results"]={}
    for d in DESIGNS:
        by={r:{b:summarize_rows(all_rows[d][r][b]) for b in BANDS} for r in REGS}
        supported=[r for r in REGS if all(by[r][b] is not None for b in ("short","long"))]
        allsupport=len(supported)==4 and all(by[r][b]["species"]>=20 and by[r][b]["families"]>=5 for r in REGS for b in ("short","long"))
        rec={"regions":by,"comparison_regions":supported,"support_pass":bool(allsupport),"descriptive_screen":False}
        rec["all_species_region_rows"]={}
        for band in BANDS:
            ar=[x["metrics"] for r in REGS for x in all_rows[d][r][band]]
            rec["all_species_region_rows"][band]={"rows":len(ar),"mean":np.mean(ar,axis=0).tolist() if ar else None,"note":"Unweighted species-region rows, not unique species"}
        if supported:
            sm=np.array([by[r]["short"]["weighted_mean"] for r in supported]);lg=np.array([by[r]["long"]["weighted_mean"] for r in supported])
            delta=sm[:,2]-lg[:,2]
            rec["aggregate"]={"short":sm.mean(0).tolist(),"long":lg.mean(0).tolist(),"short_minus_long_delta":delta.mean(0).tolist(),"short_positive_regions":(sm[:,2]>0).sum(0).tolist()}
            loo={r:np.delete(delta,i,axis=0).mean(0).tolist() for i,r in enumerate(supported) if len(supported)>1}
            rec["omit_region_differences"]=loo
            omit={}
            families=sorted(set(x["family"] for r in supported for b in ("short","long") for x in all_rows[d][r][b]))
            for f in families:
                vals=[]
                for r in supported:
                    x=summarize_rows(all_rows[d][r]["short"],f);y=summarize_rows(all_rows[d][r]["long"],f)
                    if x is None or y is None:break
                    vals.append(np.array(x["weighted_mean"])[2]-np.array(y["weighted_mean"])[2])
                omit[f]=np.mean(vals,axis=0).tolist() if len(vals)==len(supported) else None
            rec["omit_family_differences"]=omit
            rec["descriptive_screen"]=bool(allsupport and np.all((sm[:,2]>0).sum(0)>=3) and np.all(sm[:,2].mean(0)>0) and np.all(delta.mean(0)>0) and all(np.all(np.array(x)>0) for x in loo.values()))
        o["results"][d]=rec
    o["primary_pass"]=all(x["descriptive_screen"] for x in o["results"].values())

def main():
    o={"status":"START","scope":"Mapped woody regional structural exposure, not actual vertical niche or individual use"}
    save(o)
    try:
        names,R,shape,crs,T=read_ranges(o);assert len(names)==1141 and int((R.sum(0)>0).sum())==15206
        raw=(Path("phylacine")/META).read_bytes();assert blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1"
        meta=pd.read_csv(Path("phylacine")/META)
        fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
        family=np.array([fam[n] for n in names]);assert len(set(family))==20
        genus=np.array([n.split("_")[0] for n in names])
        rc=np.array(np.unravel_index(np.arange(R.shape[1]),shape)).T
        pj=Transformer.from_crs(crs,4326,always_xy=True)
        lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        la=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
        domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
        reg=np.full(len(rc),"other",dtype="U24")
        for r,(l,h,b,t) in REGIONS.items():
            q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[q]=="other");reg[q]=r
        tx,ty=v5.edges(T,shape)
        o["status"]="CLIMATE";save(o);clim,cc=v5.climate(o,tx,ty);assert o["climate"]["sha256"]==CLIM_HASH
        old,oc,V,vc=v65.gedi(o,tx,ty)
        assert o["GEDI"]["original_joint_native_pixels"]==o["GEDI"]["joint_sd_native_pixels"]==749456
        o["status"]="V65_REPLAY";save(o)
        replay_v65(names,R,rc,reg,lat,domain,clim,cc,old,oc,V,vc,T,o)
        eligible=(R.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(V).all(1)&np.isin(reg,REGS)
        o["status"]="EXPOSURE";save(o)
        evaluate(R,rc,reg,eligible,V,family,genus,names,o)
        o["status"]="COMPLETE";save(o)
        # Full detailed aggregate file saved as artifact; compact result log for receipt.
        print("V66_RESULT="+json.dumps({"status":o["status"],"primary_pass":o["primary_pass"],"V65_replay":o["V65_replay"],"support":o["support"],"background_moments":o["background_moments"],"metric_order":o["metric_order"],"axis_order":o["axis_order"],"results":{d:{"support_pass":v["support_pass"],"descriptive_screen":v["descriptive_screen"],"aggregate":v.get("aggregate"),"all_species_region_rows":v["all_species_region_rows"],"omit_region_differences":v.get("omit_region_differences"),"regions":{r:{b:({k:z[k] for k in ("species","families","genera","weighted_mean","species_mean","supported_cells_quantiles","regional_range_coverage_quantiles","global_range_cells_quantiles")} if z else None) for b,z in x.items()} for r,x in v["regions"].items()}} for d,v in o["results"].items()}},allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
