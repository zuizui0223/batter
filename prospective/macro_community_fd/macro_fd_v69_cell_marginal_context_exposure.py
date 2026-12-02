"""V69: marginal fine-structure exposure, not a displacement-adjusted whole-range test."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer
from macro_fd_v4_global_ranges import read_ranges,REGIONS,META,blob
import macro_fd_v5_structure as v5
import macro_fd_v65_within_pixel_heterogeneity as v65
import macro_fd_v66_range_structural_exposure as v66
import macro_fd_v67_displacement_conditioned_exposure as v67
import macro_fd_v68_local_environment_matched_exposure as v68
from macro_fd_v16_batamp_structure import CLIM_HASH

OUT=Path("v69_cell_marginal_context_exposure.json")
REGS=v66.REGS
DESIGNS=v66.DESIGNS
FEATURES=v68.FEATURES
BUFFERS=(5,10)
NAMES=("O","G","L","E")
METRICS=[f"{a}_{b}" for a in NAMES for b in ("B","W","F")]+[
    "O_minus_G_fine","O_minus_L_fine","O_minus_E_fine","L_minus_G_fine",
    "E_minus_L_fine","O_minus_E_between12","O_minus_E_within12"]
DIAGS=("G_donors","L_donors","E_donors","E_blocks5","E_ESS","E_RMS","E_max_standardized_difference","E_distance_km")

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V69_STAGE="+o["status"],flush=True)

def donor_sets(coords,Z,ix,i,g,scale):
    # Exclude every focal footprint cell and a buffered square surrounding the target.
    lo=(coords[i]//g)*g-1
    hi=lo+g+1
    buffered=np.all((coords>=lo)&(coords<=hi),axis=1)
    footprint=np.zeros(len(coords),bool);footprint[ix]=True
    idx=np.flatnonzero(~buffered&~footprint)
    if not len(idx):return None,"no_buffered_donor"
    d=(coords[idx]-coords[i])*scale
    distance=np.sqrt(np.sum(d*d,axis=1))/1000
    local=distance<=1500+1e-10
    if not local.any():return None,"no_local_donor"
    delta=Z[idx]-Z[i]
    rms=np.sqrt(np.mean(delta*delta,axis=1))
    mx=np.max(abs(delta),axis=1)
    env=local&(rms<=.75+1e-12)&(mx<=2.5+1e-12)
    if env.sum()<5:return None,"fewer_than5_environment_cells"
    blocks=len(np.unique(coords[idx[env]]//5,axis=0))
    if blocks<2:return None,"fewer_than2_donor_blocks"
    assert not footprint[idx].any() and not buffered[idx].any()
    assert not np.any(np.all(coords[idx]//g==coords[i]//g,axis=1))
    return {"idx":idx,"L":local,"E":env,"distance":distance,"delta":delta,"rms":rms,"max":mx,"blocks":blocks},None

def conditional(Y,c,p):
    idx=c["idx"];vals=[];we=None
    for mask in (np.ones(len(idx),bool),c["L"],c["E"]):
        w=p[idx[mask]];assert np.all(w>0)
        w=w/w.sum();assert abs(w.sum()-1)<1e-12
        vals.append(np.einsum("i,ijk->jk",w,Y[idx[mask]]))
        if len(vals)==3:we=w
    e=c["E"]
    diagnostics=np.array([len(idx),c["L"].sum(),e.sum(),c["blocks"],1/(we@we),
        we@c["rms"][e],we@c["max"][e],we@c["distance"][e]])
    assert diagnostics[4]<=diagnostics[2]+1e-9 and diagnostics[5]<=.75+1e-10 and diagnostics[6]<=2.5+1e-10 and diagnostics[7]<=1500+1e-8
    return np.stack(vals),diagnostics,we@c["delta"][e],we@abs(c["delta"][e])

def metrics(x,bg):
    # x = four comparisons by B/W by two environmental axes.
    B,W=bg[1:3];F=B+W
    raw=np.concatenate([x,x.sum(1,keepdims=True)],axis=1)
    norm=raw/np.stack([B,W,F])[None,:,:]
    f=norm[:,2]
    out=np.stack([*norm.reshape(12,2),f[0]-f[1],f[0]-f[2],f[0]-f[3],
        f[2]-f[1],f[3]-f[2],norm[0,0]-norm[3,0],norm[0,1]-norm[3,1]])
    assert out.shape==(len(METRICS),2) and np.isfinite(out).all()
    assert np.allclose(out[12],out[15]+out[16]+out[14],atol=1e-10)
    assert np.allclose(out[14],(B*out[17]+W*out[18])/F,atol=1e-10)
    return out

def selftest():
    # Sparse cells with known exclusion, geometry and covariate values.
    rc=np.array([[r,c] for r in range(0,20,2) for c in (0,1)],int)
    Z=np.arange(len(rc))[:,None]*np.array([[.01,.02]])
    rng=np.random.default_rng(20261202);Y=rng.random((len(rc),2,2))
    p=np.arange(1.,len(rc)+1);p/=p.sum();ix=np.array([0,1,2])
    c,reason=donor_sets(rc,Z,ix,0,5,np.array([96000.,96000.]))
    assert reason is None
    pred,di,sg,ab=conditional(Y,c,p)
    lists=[[],[],[]]
    lo=(rc[0]//5)*5-1;hi=lo+6
    for j in range(len(rc)):
        if j in ix or np.all((rc[j]>=lo)&(rc[j]<=hi)):continue
        lists[0].append(j)
        if np.linalg.norm((rc[j]-rc[0])*96000)/1000<=1500:
            lists[1].append(j)
            diff=Z[j]-Z[0]
            if np.sqrt(np.mean(diff**2))<=.75 and max(abs(diff))<=2.5:lists[2].append(j)
    assert np.array_equal(c["idx"],lists[0]) and np.array_equal(c["idx"][c["L"]],lists[1]) and np.array_equal(c["idx"][c["E"]],lists[2])
    expected=np.stack([np.average(Y[k],axis=0,weights=p[k]) for k in lists])
    err=float(np.max(abs(expected-pred)));assert err<1e-12
    q=np.array([.2,.3,.5]);y=Y[ix]
    pair=.5*(y[:,None]+y[None,:])
    err2=float(np.max(abs(np.einsum("i,j,ijab->ab",q,q,pair)-np.einsum("i,iab->ab",q,y))))
    assert err2<1e-12
    return max(err,err2)

def summary(rows,omit=None):
    rows=[r for r in rows if r["family"]!=omit]
    if not rows:return None
    p=v68.taxweights(rows);a=np.stack([r["metrics"] for r in rows]);mu=np.einsum("i,ijk->jk",p,a)
    return {"species":len(rows),"families":len(set(r["family"] for r in rows)),"genera":len(set(r["genus"] for r in rows)),
        "weighted_mean":mu.tolist(),"species_mean":a.mean(0).tolist(),"species_quantiles":np.quantile(a,[0,.25,.5,.75,1],axis=0).tolist(),
        "positive_species_rows":(a[:,14]>0).sum(0).tolist(),
        "matched_mass_quantiles":np.quantile([r["mass"] for r in rows],[0,.25,.5,.75,1]).tolist(),
        "diagnostics":dict(zip(DIAGS,(p@np.stack([r["diagnostics"] for r in rows])).tolist())),
        "signed_covariate_difference":(p@np.stack([r["signed"] for r in rows])).tolist(),
        "absolute_covariate_difference":(p@np.stack([r["absolute"] for r in rows])).tolist()}

def report(by,rows):
    s=[by[r]["summary"] for r in REGS]
    gate=all(z is not None and z["species"]>=20 and z["families"]>=5 for z in s)
    out={"regional_support_pass":bool(gate),"screen":False}
    if any(x is None for x in s):return out
    a=np.stack([x["weighted_mean"] for x in s]);m=a.mean(0);x=a[:,14]
    loo={r:np.delete(x,i,axis=0).mean(0).tolist() for i,r in enumerate(REGS)}
    om={}
    for f in sorted(set(z["family"] for r in REGS for z in rows[r])):
        ss=[summary(rows[r],omit=f) for r in REGS]
        om[f]=np.mean([x["weighted_mean"][14] for x in ss],axis=0).tolist() if all(x is not None for x in ss) else None
    out.update(aggregate=m.tolist(),positive_regions=(x>0).sum(0).tolist(),
        observed_over_matched_fine=(m[2]/m[11]).tolist(),
        omit_region_fine_residual=loo,omit_family_fine_residual=om,
        screen=bool(gate and np.all((x>0).sum(0)>=3) and np.all(x.mean(0)>0) and all(np.all(np.array(v)>0) for v in loo.values())))
    return out

def evaluate(R,rc,reg,eligible,V,clim,cc,vc,family,genus,T,o):
    prior=json.loads((Path(__file__).parent/"V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json").read_text())
    prev={};v67.evaluate(R,rc,reg,eligible,V,family,genus,prev)
    errs=[]
    assert prev["primary_pass"]==prior["primary_pass"]==True and prev["outside_pass"]==prior["outside_pass"]==True
    for d in DESIGNS:
        a=prev["results"][d];b=prior["results"][d]
        for k in ("primary_short","outside_screen"):
            assert a[k]["screen"]==b[k]["screen"]
            errs.append(v68.diff(a[k]["aggregate"],b[k]["aggregate"]))
        for r in REGS:
            for band in v66.BANDS:
                x=a["regions"][r][band];y=b["regions"][r][band]
                assert (x["species"],x["families"],x["genera"])==(y["species"],y["families"],y["genera"])
                errs.append(v68.diff(x["weighted_mean"],y["weighted_mean"]))
            x=a["outside_short"][r];y=b["outside_short"][r]
            assert (x["candidate_rows"],x["retained_rows"])==(y["candidate_rows"],y["retained_rows"])
            errs.append(v68.diff(x["summary"]["weighted_mean"],y["summary"]["weighted_mean"]))
    assert max(errs)<1e-10
    o["V67_replay"]={"max_relative_error":max(errs),"source_replay":prev["replay"]}
    del prev
    o["status"]="CELL_MARGINAL_MATCHING";save(o)
    result={str(g):{d:{"regions":{}} for d in DESIGNS} for g in BUFFERS}
    all_rows={str(g):{d:{} for d in DESIGNS} for g in BUFFERS}
    total_short=0;iderr=[];momenterr=[]
    for r in REGS:
        ids=np.flatnonzero(eligible&(reg==r));coords=rc[ids]
        m=V[ids][:,[0,3]];b=V[ids,4:6];w=V[ids,6:8]
        Y=np.stack([b,w],axis=1)
        X=np.c_[clim[ids],np.log1p(V[ids,0]),V[ids,1],np.log1p(V[ids,2]),V[ids,3],V[ids,8:10],cc[ids],vc[ids]]
        assert X.shape[1]==len(FEATURES) and np.isfinite(X).all()
        sd=X.std(0);active=sd>1e-12;assert active.any()
        Z=(X[:,active]-X[:,active].mean(0))/sd[active]
        p={d:v66.weights(coords,d) for d in DESIGNS}
        bg={d:v66.moments(m,b,w,p[d])[0] for d in DESIGNS}
        for d in DESIGNS:assert np.all(bg[d]>0)
        short=[]
        for s in range(len(R)):
            ix=np.flatnonzero(R[s,ids])
            if len(ix)<5 or len(ix)>31 or len(np.unique(coords[ix]//5,axis=0))<3 or len(np.unique(coords[ix]//10,axis=0))<2:continue
            short.append((s,ix))
        total_short+=len(short)
        assert len(short)==prior["results"]["cell"]["regions"][r]["short"]["species"]
        # Check the original fine moment under every design on the exact roster.
        for d in DESIGNS:
            raw=[]
            for s,ix in short:
                q=v66.weights(coords[ix],d);y=Y[ix]
                observed=np.einsum("i,iab->ab",q,y)
                pp=.5*(y[:,None]+y[None,:])
                err=float(np.max(abs(np.einsum("i,j,ijab->ab",q,q,pp)-observed)/(1+abs(observed))))
                assert err<1e-10;iderr.append(err)
                a,e=v66.moments(m[ix],b[ix],w[ix],q);momenterr.append(e)
                assert np.allclose(observed,a[1:3],rtol=1e-10,atol=1e-10)
                raw.append({"family":family[s],"genus":genus[s],"value":observed.sum(0)/bg[d][1:3].sum(0)})
            ww=v68.taxweights(raw);mu=ww@np.stack([x["value"] for x in raw])
            ref=prior["results"][d]["regions"][r]["short"]["weighted_mean"][v67.METRICS.index("O_fine_ratio")]
            err=v68.diff(mu,ref);assert err<1e-10;iderr.append(err)
        for g in BUFFERS:
            rows={d:[] for d in DESIGNS};masses={d:[] for d in DESIGNS};reasons={d:{} for d in DESIGNS}
            count={};total_cells=0
            for s,ix in short:
                q={d:v66.weights(coords[ix],d) for d in DESIGNS}
                sums={d:np.zeros((4,2,2)) for d in DESIGNS};dg={d:np.zeros(len(DIAGS)) for d in DESIGNS}
                sgn={d:np.zeros(int(active.sum())) for d in DESIGNS};ab={d:np.zeros(int(active.sum())) for d in DESIGNS}
                retained=dict.fromkeys(DESIGNS,0.)
                excluded={d:{} for d in DESIGNS}
                for k,i in enumerate(ix):
                    total_cells+=1
                    c,reason=donor_sets(coords,Z,ix,i,g,np.array([abs(T.e),abs(T.a)]))
                    count[reason or "matched"]=count.get(reason or "matched",0)+1
                    for d in DESIGNS:
                        wt=float(q[d][k])
                        if reason:
                            excluded[d][reason]=excluded[d].get(reason,0.)+wt
                            continue
                        pred,di,sg,aa=conditional(Y,c,p[d])
                        values=np.concatenate([Y[i][None,:,:],pred],axis=0)
                        sums[d]+=wt*values;dg[d]+=wt*di;sgn[d]+=wt*sg;ab[d]+=wt*aa;retained[d]+=wt
                for d in DESIGNS:
                    mass=retained[d];assert abs(mass+sum(excluded[d].values())-1)<1e-10
                    masses[d].append(mass)
                    for k,v in excluded[d].items():reasons[d][k]=reasons[d].get(k,0.)+v
                    if mass<.8-1e-12:continue
                    signed=np.zeros(len(FEATURES));absolute=signed.copy();signed[active]=sgn[d]/mass;absolute[active]=ab[d]/mass
                    rows[d].append({"family":family[s],"genus":genus[s],"mass":mass,"metrics":metrics(sums[d]/mass,bg[d]),
                        "diagnostics":dg[d]/mass,"signed":signed,"absolute":absolute})
            assert sum(count.values())==total_cells
            for d in DESIGNS:
                all_rows[str(g)][d][r]=rows[d]
                result[str(g)][d]["regions"][r]={"candidate_rows":len(short),"retained_rows":len(rows[d]),
                    "excluded_rows":len(short)-len(rows[d]),"all_cell_mass_quantiles":np.quantile(masses[d],[0,.25,.5,.75,1]).tolist(),
                    "mean_excluded_mass_by_reason":{k:v/len(short) for k,v in reasons[d].items()},"species_cell_counts":count,
                    "active_features":[k for k,a in zip(FEATURES,active) if a],"summary":summary(rows[d])}
            print("V69_REGION",r,g,len(short),{d:len(rows[d]) for d in DESIGNS},flush=True)
        o["results"]=result;save(o)
    assert total_short==159
    for g in BUFFERS:
        for d in DESIGNS:
            rec=result[str(g)][d];rec["assessment"]=report(rec["regions"],all_rows[str(g)][d])
    o["marginal_replay"]={"short_rows":total_short,"max_identity_and_V67_fine_error":max(iderr),"max_moment_error":max(momenterr)}
    o["results"]=result
    o["primary_pass"]=all(result["5"][d]["assessment"]["screen"] for d in DESIGNS)
    o["buffer10_pass"]=all(result["10"][d]["assessment"]["screen"] for d in DESIGNS)

def main():
    o={"status":"START","scope":"Single-cell fine-structure contextual reference, not displacement-conditioned total breadth or realized niche",
       "reference_commit":"45760e5b79901fe0f2d5a49157b745b151b1419d","metric_order":METRICS,"feature_order":FEATURES,"axis_order":list(v66.AXES)}
    save(o)
    try:
        o["toy_error"]=selftest()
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
        o["status"]="V65_REPLAY";save(o);v66.replay_v65(names,R,rc,reg,lat,domain,clim,cc,old,oc,V,vc,T,o)
        eligible=(R.sum(0)>=5)&domain&(cc>=.5)&(oc>=.5)&(vc>=.5)&(old[:,0]>5)&(old[:,1]>=.3)&np.isfinite(clim).all(1)&np.isfinite(V).all(1)&np.isin(reg,REGS)
        assert int(eligible.sum())==2487
        o["status"]="V67_REPLAY";save(o);evaluate(R,rc,reg,eligible,V,clim,cc,vc,family,genus,T,o)
        o["status"]="COMPLETE";save(o)
        compact={"status":o["status"],"primary_pass":o["primary_pass"],"buffer10_pass":o["buffer10_pass"],"toy_error":o["toy_error"],"V67_replay":o["V67_replay"],"marginal_replay":o["marginal_replay"],"metric_order":METRICS,"feature_order":FEATURES,
           "results":{g:{d:{"assessment":v["assessment"],"regions":{r:{**{k:x for k,x in z.items() if k!="summary"},"summary":{k:x for k,x in z["summary"].items() if k!="species_quantiles"} if z["summary"] else None} for r,z in v["regions"].items()}} for d,v in x.items()} for g,x in o["results"].items()}}
        print("V69_RESULT="+json.dumps(compact,allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
