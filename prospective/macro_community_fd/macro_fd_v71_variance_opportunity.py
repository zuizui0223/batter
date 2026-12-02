"""V71: bounded fraction variance envelope, frozen V67 pair-marginal reference."""
import os,json,hashlib,math
from pathlib import Path
import numpy as np
import pandas as pd
import rasterio,requests
from pyproj import Transformer
import macro_fd_v69_cell_marginal_context_exposure as v69
import macro_fd_v70_out_of_block_context as v70
from macro_fd_v16_batamp_structure import ENV_HASH,CLIM_HASH
v5,v65,v66,v67,v68=v69.v5,v69.v65,v69.v66,v69.v67,v69.v68
REGS=v66.REGS;DESIGNS=v66.DESIGNS
OUT=Path("v71_variance_opportunity");OUT.mkdir(exist_ok=True)
R={"status":"START","design":"2102f7c35d3aa23a231cc1c8e2207448b665b4d1","source_code":{"repo":"burnspat/gedi_gridding","ref":"c1497aae789770e1adde6492bd1948db1f72d212","blob":"4b3dedc18879af4f7083755d315899cffcead0f6"},"limits":["Bounded PAVD fraction only, not RH98.","Corrected population variance conditional on historical sd being sample SD; raw sensitivity separately.","Area-weighted mixtures of observed shot distributions, not true area census or pooled shot variance.","Mapped environmental exposure, not actual 3D use or selection.","V68/V69/V70 support stops unchanged."]}
def save(o=R):
    (OUT/"receipt.json").write_text(json.dumps(o,indent=2,allow_nan=False,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))+"\n")
    print("V71_STAGE="+o["status"],flush=True)
def check(q,msg):
    if not q:raise ValueError(msg)
def gedi(o,tx,ty):
    if not os.getenv("EARTHDATA_TOKEN"):raise RuntimeError("Earthdata credential unavailable")
    import earthaccess
    auth=earthaccess.login(strategy="environment",persist=False)
    assert auth.authenticated
    session=earthaccess.get_requests_https_session()
    r=requests.get("https://cmr.earthdata.nasa.gov/search/granules.json",params={"collection_concept_id":"C3043630107-ORNL_CLOUD","page_size":2000},timeout=45)
    r.raise_for_status();entries=r.json()["feed"]["entry"]
    o["GEDI"]={"doi":"10.3334/ORNLDAAC/2339","metrics":{}}
    means=[];valid=[];sds=[];counts=[];ref=None
    for m in v5.GEDI:
        name=f"gediv002_{m}_vf_20190417_20230316_12000m.tif"
        hit=[x for x in entries if x.get("title","").endswith(name)];assert len(hit)==1
        e=hit[0];urls=sorted({v["href"] for v in e.get("links",[]) if v.get("href","").startswith("https://") and v["href"].endswith(".tif") and not v.get("inherited") and "/data#" in v.get("rel","")})
        assert len(urls)==1
        o["status"]="GEDI_"+m;save(o)
        p=Path(name);d=v5.download(session,urls[0],p,200*1024**2)
        assert d["sha256"]==ENV_HASH[m]
        d.update(granule_id=e.get("id"),title=e.get("title"));o["GEDI"]["metrics"][m]=d
        with rasterio.open(p) as s:
            assert s.crs.to_epsg()==6933 and s.shape==(965,2881) and s.transform.a==12000 and s.transform.e==-12000 and s.count==8
            grid=(s.shape,s.transform,s.crs)
            if ref is None:ref=grid
            assert grid==ref
            want_sd=m in ("rh-98-a0","pavd-bot-frac")
            lookup={}
            for j,desc in enumerate(s.descriptions,1):
                tags=s.tags(j)
                labs={str(x).lower().strip().replace(" ","_") for x in [desc or "",tags.get("name",""),tags.get("long_name",""),tags.get("DESCRIPTION","")]}
                for k,labels in (("mean",{"mean","arithmetic_mean"}),("count",{"countf","shot_count","count","number_of_shots"}),("sd",{"sd","standard_deviation"})):
                    if labs&labels and (k!="sd" or want_sd):
                        assert k not in lookup
                        lookup[k]=j
            assert set(lookup)==({"mean","count","sd"} if want_sd else {"mean","count"}) and len(set(lookup.values()))==len(lookup)
            assert all(s.scales[j-1]==1 and s.offsets[j-1]==0 for j in lookup.values())
            d["descriptions"]=list(s.descriptions);d["band_lookup"]=lookup
            a,c=s.read([lookup["mean"],lookup["count"]],masked=True).astype(float).filled(np.nan)
            ok=np.isfinite(a)&np.isfinite(c)&(a>=0)&(c>=10)&(abs(c-np.rint(c))<1e-5)
            if m in ("cover-a0","pavd-bot-frac"):ok&=a<=1
            means.append(a);valid.append(ok);d["native_valid"]=int(ok.sum())
            if want_sd:
                sd=s.read(lookup["sd"],masked=True).astype(float).filled(np.nan)
                sds.append(sd);counts.append(c)
                d["native_sd_valid_on_mean_mask"]=int((ok&np.isfinite(sd)&(sd>=0)).sum())
        p.unlink()
    g=np.logical_and.reduce(valid);assert int(g.sum())==749456
    sx,sy=v5.edges(ref[1],ref[0])
    original,orig_area=v5.aggregate(means,g,sx,sy,tx,ty)
    joint=g&np.isfinite(sds[0])&(sds[0]>=0)&np.isfinite(sds[1])&(sds[1]>=0)
    assert int(joint.sum())>0
    arr=means+[means[0]**2,means[3]**2]+[x*x for x in sds]+[np.log1p(np.maximum(c,0)) for c in counts]
    v,area=v5.aggregate(arr,joint,sx,sy,tx,ty)
    between=v[:,:,4:6]-v[:,:,[0,3]]**2
    assert np.nanmin(between)>-1e-8
    between=np.maximum(between,0)
    within=v[:,:,6:8]
    assert np.nanmin(within)>=0
    result=np.concatenate([v[:,:,:4],between,within,v[:,:,8:10]],axis=2)
    if np.array_equal(g,joint):
        assert np.allclose(original,result[:,:,:4],equal_nan=True,atol=1e-12)
        assert np.allclose(orig_area,area)
    o["GEDI"].update(original_joint_native_pixels=int(g.sum()),joint_sd_native_pixels=int(joint.sum()),native_shape=list(ref[0]),original_cells_ge50=int((orig_area>=.5).sum()),joint_sd_cells_ge50=int((area>=.5).sum()),sd_definition="Within-12km between-shot standard deviation; area-weighted SD squared, not exact pooled shot variance")
    d=means[3]*(1-means[3])
    wraw=sds[1]**2
    fac=np.zeros_like(counts[1]);fac[joint]=(counts[1][joint]-1)/counts[1][joint]
    wc=wraw*fac
    tol=1e-7
    badc=joint&(wc>d+tol);badr=joint&(wraw>d+tol)
    extra,ea=v5.aggregate([d,wc,badc.astype(float),badr.astype(float)],joint,sx,sy,tx,ty)
    assert np.allclose(ea,area)
    M=result[:,:,3];D=M*(1-M)
    e=float(np.nanmax(abs(D-result[:,:,5]-extra[:,:,0])))
    assert e<1e-8
    o["native_envelope"]={"joint_cells":int(joint.sum()),"sample_corrected_violations":int(badc.sum()),"raw_sd_squared_violations":int(badr.sum()),"max_sample_corrected_overage":float(np.max((wc-d)[joint])),"max_raw_overage":float(np.max((wraw-d)[joint])),"pavd_count_quantiles":np.quantile(counts[1][joint],[0,.25,.5,.75,1]).tolist(),"coarse_opportunity_identity_max_abs_error":e,"sample_correction_assumption":"s^2 * (n-1)/n; source uses sd/count on identical per-metric filtered rows; historical terra runtime not reconstructed"}
    return original.reshape(-1,4),orig_area.ravel(),result.reshape(-1,10),area.ravel(),extra.reshape(-1,4)

FIELDS=["D","B","W_corrected","W_raw","F_corrected","F_raw"]
METRICS=["eta_O","eta_G","eta_delta","eta_B_delta","eta_W_delta","eta_raw_delta","raw_v67_delta","corrected_fine_delta","opportunity_contribution","saturation_contribution","D_O","D_G"]
def decompose(o,g,bgc,bgr):
    d,b,w,wr,f,fr=o;D,B,W,WR,F,FR=g
    check(min(d,D,bgc,bgr)>1e-10,"positive opportunity/background")
    e=f/d;E=F/D
    a=.5*(e+E)*(d-D)/bgc
    k=.5*(d+D)*(e-E)/bgc
    val=np.array([e,E,e-E,b/d-B/D,w/d-W/D,fr/d-FR/D,(fr-FR)/bgr,(f-F)/bgc,a,k,d,D])
    check(abs((a+k)-val[7])<1e-9 and abs((val[3]+val[4])-val[2])<1e-9,"decomposition")
    return val
def geometry(rc,Y):
    n=len(rc);h=rc[None,:,:]-rc[:,None,:]
    unique,key,count=np.unique(h.reshape(-1,2),axis=0,return_inverse=True,return_counts=True);key=key.reshape(n,n)
    lk={tuple(v):i for i,v in enumerate(unique)};rev=np.array([lk[tuple(-v)] for v in unique])
    pair=.5*(Y[:,None,:]+Y[None,:,:]);pair=pair.reshape(n,n,3,2)
    check(np.array_equal(key.T,rev[key]) and np.array_equal(count,count[rev]),"displacement reversal")
    return key,unique,count,rev,pair
def selftest():
    rc=np.array([[0,0],[0,1],[1,0],[1,1],[2,0],[2,1]])
    rng=np.random.default_rng(20261202);p=np.arange(1.,7.);p/=p.sum()
    D=rng.uniform(.1,.25,6);B=D*rng.uniform(0,.2,6);W=(D-B)*rng.uniform(.1,.6,6);WR=W*1.01
    Y=np.c_[D,B,W,WR,B+W,B+WR];ix=np.array([0,3]);q=np.array([.3,.7]);geom=geometry(rc,Y);ref=v67.reference(geom,p);out,nc,err=v67.outside(geom,ref,ix,True)
    ret,mass=v67.pair_stats(geom,out,ix,q,nc);O,G=[x[:3].ravel() for x in ret]
    # Literal pair enumeration including diagonal terms and unsupported directions.
    oo=np.zeros(6);gg=oo.copy();den=0.
    for a,i in enumerate(ix):
        for b,j in enumerate(ix):
            donors=[(k,l) for k in range(len(rc)) for l in range(len(rc)) if k not in ix and l not in ix and np.array_equal(rc[l]-rc[k],rc[j]-rc[i])]
            if not donors:continue
            w=q[a]*q[b];den+=w;oo+=w*.5*(Y[i]+Y[j])
            gg+=w*np.average([.5*(Y[k]+Y[l]) for k,l in donors],axis=0,weights=[p[k]*p[l] for k,l in donors])
    e=float(max(abs(oo/den-O).max(),abs(gg/den-G).max(),abs(mass-den),err))
    check(e<1e-10,"toy outside")
    decompose(O,G,p@Y[:,4],p@Y[:,5]);return e
def summary(rows,omit=None):
    a=[r for r in rows if r["family"]!=omit]
    if not a:return None
    p=v68.taxweights(a);x=np.array([[r[k] for k in METRICS] for r in a]);mu=p@x
    return {"rows":len(a),"families":len({r["family"] for r in a}),"genera":len({r["genus"] for r in a}),"mean":dict(zip(METRICS,mu.tolist())),"positive_eta_rows":int((x[:,2]>0).sum()),"eta_delta_quantiles":np.quantile(x[:,2],[0,.25,.5,.75,1]).tolist(),"pair_mass_quantiles":np.quantile([r["mass"] for r in a],[0,.25,.5,.75,1]).tolist()}
def assess(rows,raw_feasible):
    by={r:summary([x for x in rows if x["region"]==r]) for r in REGS}
    gate=all(x is not None and x["rows"]>=20 and x["families"]>=5 for x in by.values())
    rec={"regions":by,"support_pass":gate,"screen":False}
    if any(x is None for x in by.values()):return rec
    a=np.array([[by[r]["mean"][k] for k in METRICS] for r in REGS]);mu=a.mean(0);loo=np.stack([np.delete(a,i,axis=0).mean(0) for i in range(4)])
    fams=sorted({x["family"] for x in rows});om={}
    for f in fams:
        vals=[summary([x for x in rows if x["region"]==r],f) for r in REGS]
        om[f]=float(np.mean([x["mean"]["eta_delta"] for x in vals])) if all(x is not None for x in vals) else None
    rawpass=bool((a[:,5]>0).sum()>=3 and mu[5]>0 and np.all(loo[:,5]>0))
    rec.update(mean=dict(zip(METRICS,mu.tolist())),positive_regions=int((a[:,2]>0).sum()),omit_region_eta=dict(zip(REGS,loo[:,2].tolist())),omit_family_eta=om,raw_sensitivity_direction_pass=rawpass,screen=bool(gate and (a[:,2]>0).sum()>=3 and mu[2]>0 and np.all(loo[:,2]>0) and (rawpass or not raw_feasible)))
    return rec
def evaluate(names,Rmap,rc,reg,eligible,V,extra,family,genus):
    old=json.loads((Path(__file__).parent/"V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json").read_text())
    m=V[:,3];D=m*(1-m);B=V[:,5];W=extra[:,1];WR=V[:,7];Y=np.c_[D,B,W,WR,B+W,B+WR]
    ix=np.flatnonzero(eligible);z=Y[ix]
    check(np.isfinite(z).all() and (z>=0).all(),"nonnegative eligible moments")
    samplebad=extra[ix,2]>0;rawbad=extra[ix,3]>0
    R["coarse_envelope"]={"eligible_cells":len(ix),"with_native_sample_bound_violation":int(samplebad.sum()),"with_native_raw_bound_violation":int(rawbad.sum()),"sample_coarse_bound_violations":int((z[:,4]>z[:,0]+1e-7).sum()),"raw_coarse_bound_violations":int((z[:,5]>z[:,0]+1e-7).sum()),"min_opportunity":float(z[:,0].min()),"max_corrected_overage":float((z[:,4]-z[:,0]).max()),"max_raw_overage":float((z[:,5]-z[:,0]).max()),"max_within_corrected_overage":float((z[:,2]-extra[ix,0]).max()),"quantiles_cell_eta_corrected":np.quantile(z[:,4]/z[:,0],[0,.25,.5,.75,1]).tolist() if z[:,0].min()>1e-10 else None}
    rawfeas=bool(not rawbad.any() and not R["coarse_envelope"]["raw_coarse_bound_violations"])
    R["raw_sensitivity_feasible"]=rawfeas
    if samplebad.any() or R["coarse_envelope"]["sample_coarse_bound_violations"] or z[:,0].min()<=1e-10 or R["coarse_envelope"]["max_within_corrected_overage"]>1e-7:
        R["status"]="ENVELOPE_SUPPORT_STOP";save();return
    rows=[];err=[];toy=[]
    for r in REGS:
        ids=np.flatnonzero(eligible&(reg==r));coords=rc[ids];y=Y[ids];geom=geometry(coords,y)
        roster=[]
        for s in range(len(Rmap)):
            ii=np.flatnonzero(Rmap[s,ids])
            if 5<=len(ii)<=31 and len(np.unique(coords[ii]//5,axis=0))>=3 and len(np.unique(coords[ii]//10,axis=0))>=2:roster.append((s,ii))
        check(len(roster)==old["results"]["cell"]["regions"][r]["short"]["species"],"short roster")
        for design in DESIGNS:
            p=v66.weights(coords,design);bg=p@y;ref=v67.reference(geom,p)
            for t,(s,ii) in enumerate(roster):
                q=v66.weights(coords[ii],design);(O,G),mass=v67.pair_stats(geom,ref[2],ii,q)
                O=O[:3].ravel();G=G[:3].ravel()
                e=float(np.max(abs(O-q@y[ii])));check(e<1e-10 and abs(mass-1)<1e-10,"marginal identity");err.append(e)
                cases=[("primary",O,G,mass)]
                mu,nc,er=v67.outside(geom,ref,ii,verify=t<2);toy.append(er)
                ret,mm=v67.pair_stats(geom,mu,ii,q,nc)
                if mm>=.95-1e-12:
                    a,b=[x[:3].ravel() for x in ret];cases.append(("outside",a,b,mm))
                for tag,a,b,mass in cases:
                    check(a[4]<=a[0]+1e-7 and b[4]<=b[0]+1e-7,"conditional bound")
                    val=decompose(a,b,bg[4],bg[5]);row={"region":r,"species":names[s],"family":family[s],"genus":genus[s],"design":design,"reference":tag,"mass":float(mass),"bg_corrected_F":float(bg[4]),"bg_raw_F":float(bg[5]),**{f"O_{k}":float(v) for k,v in zip(FIELDS,a)},**{f"G_{k}":float(v) for k,v in zip(FIELDS,b)},**dict(zip(METRICS,val.tolist()))};rows.append(row)
            for tag in ["primary","outside"]:
                rr=[x for x in rows if x["region"]==r and x["design"]==design and x["reference"]==tag]
                su=summary(rr);pr=old["results"][design]["regions"][r]["short"] if tag=="primary" else old["results"][design]["outside_short"][r]["summary"]
                check(su["rows"]==pr["species"] and su["families"]==pr["families"],"outside roster replay")
                expected=pr["weighted_mean"][v67.METRICS.index("fine_residual")][1]
                ee=abs(su["mean"]["raw_v67_delta"]-expected);check(ee<1e-10,"raw V67 delta replay");err.append(float(ee))
        print("V71_REGION",r,len(ids),len(roster),flush=True)
    df=pd.DataFrame(rows);check(not df.duplicated(["region","species","design","reference"]).any(),"duplicate row")
    df.to_csv(OUT/"species_reference.csv",index=False)
    R["raw_reference_and_marginal_max_error"]=max(err);R["outside_direct_max_error"]=max(toy)
    R["results"]={d:{tag:assess([x for x in rows if x["design"]==d and x["reference"]==tag],rawfeas) for tag in ["primary","outside"]} for d in DESIGNS}
    R["normalized_screen"]=all(a["screen"] for b in R["results"].values() for a in b.values())
    R["status"]="COMPLETE";save()
def main():
    R["toy_error"]=selftest();save()
    names,Rmap,shape,crs,T=v69.read_ranges(R);check(len(names)==1141 and int((Rmap.sum(0)>0).sum())==15206,"range counts")
    raw=(Path("phylacine")/v69.META).read_bytes();check(v69.blob(raw)=="f2538374945f602f7c148d1a534be491895cd6e1","range metadata")
    meta=pd.read_csv(Path("phylacine")/v69.META);fam=dict(zip(meta["Binomial.1.2"].str.strip().str.casefold(),meta["Family.1.2"].str.strip().str.casefold()))
    family=np.array([fam[n] for n in names]);genus=np.array([n.split("_")[0] for n in names])
    rc=np.array(np.unravel_index(np.arange(Rmap.shape[1]),shape)).T
    pj=Transformer.from_crs(crs,4326,always_xy=True);lon,lat=pj.transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
    la=pj.transform(np.zeros(len(rc)),T.f+rc[:,0]*T.e)[1];lb=pj.transform(np.zeros(len(rc)),T.f+(rc[:,0]+1)*T.e)[1]
    domain=(np.maximum(la,lb)<=51.6)&(np.minimum(la,lb)>=-51.6)
    reg=np.full(len(rc),"other",dtype="U24")
    for r,(l,h,b,t) in v69.REGIONS.items():
        q=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);check(np.all(reg[q]=="other"),"region overlap");reg[q]=r
    tx,ty=v5.edges(T,shape)
    R["status"]="CLIMATE";save();clim,cc=v5.climate(R,tx,ty);check(R["climate"]["sha256"]==CLIM_HASH,"climate")
    old,oc,V,vc,extra=gedi(R,tx,ty)
    check(R["GEDI"]["original_joint_native_pixels"]==R["GEDI"]["joint_sd_native_pixels"]==749456,"GEDI support")
    R["status"]="V65_REPLAY";save();v66.replay_v65(names,Rmap,rc,reg,lat,domain,clim,cc,old,oc,V,vc,T,R)
    eligible=(Rmap.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(V).all(1)&np.isin(reg,REGS)
    check(int(eligible.sum())==2487,"coarse frame")
    R["status"]="V67_REPLAY";save();R["V67_replay"]=v70.replay(Rmap,rc,reg,eligible,V,family,genus)
    R["status"]="ENVELOPE_REFERENCE";save();evaluate(names,Rmap,rc,reg,eligible,V,extra,family,genus)
    print("V71_RESULT="+json.dumps({k:R[k] for k in ["status","native_envelope","coarse_envelope","raw_sensitivity_feasible"]+([ "normalized_screen","results"] if R["status"]=="COMPLETE" else [])},allow_nan=False),flush=True)
if __name__=="__main__":
    try:main()
    except Exception as e:
        R.update(failed_at=R["status"],status="STOP",error_type=type(e).__name__,validation=str(e)[:180] if isinstance(e,(AssertionError,ValueError)) else None);save();raise
