"""V68 exact-displacement local and conventional-context matched reference.
All endpoints are range-map cells; not actual flight niches or causal inference.
"""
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
from macro_fd_v16_batamp_structure import CLIM_HASH

OUT=Path("v68_local_environment_matched_exposure.json")
REGS=v66.REGS
DESIGNS=v66.DESIGNS
FEATURES=["bio"+str(i) for i in v5.BIO]+["log1p_RH98","cover","log1p_PAI","lower_PAVD_fraction","mean_log1p_RH98_count","mean_log1p_PAVD_count","climate_area","GEDI_area"]
MODEL_NAMES=("O","G","L","E")
METRICS=[f"{a}_{b}" for a in MODEL_NAMES for b in ("A","B","W","T")]+[
    "O_fine_ratio","G_fine_ratio","L_fine_ratio","E_fine_ratio",
    "O_minus_G_fine","O_minus_L_fine","O_minus_E_fine",
    "L_minus_G_fine","E_minus_L_fine","O_minus_E_coarse","O_minus_E_total",
    "O_minus_E_between12","O_minus_E_within12"]
DIAGS=("G_donor_count","L_donor_count","E_donor_count","E_donor_blocks5","E_ESS","E_RMS","E_max_standardized_difference","E_translation_km")

def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("V68_STAGE="+o["status"],flush=True)

def diff(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float)
    assert a.shape==b.shape
    return float(np.max(abs(a-b)/(1+abs(b))))

def geometry(rc,m,b,w):
    geom=v67.geometry(rc,m,b,w)
    key,unique,count,reverse,pair=geom;n=len(rc)
    order=np.argsort(key.ravel(),kind="stable")
    limits=np.r_[0,np.cumsum(count)]
    assert np.array_equal(key.ravel()[order],np.repeat(np.arange(len(count)),count))
    return geom,order,limits

def candidate(rc,Z,gr,ix,i,j,scale):
    geom,order,limits=gr;key=geom[0];n=len(rc)
    # Canonical source pair i<=j; signed offset retained exactly.
    h=key[i,j]
    flat=order[limits[h]:limits[h+1]]
    a=flat//n;b=flat%n
    outside=np.ones(n,bool);outside[ix]=False
    g=outside[a]&outside[b];a=a[g];b=b[g]
    if not len(a):return None,"no_disjoint_exact_pair"
    assert np.all(rc[b]-rc[a]==rc[j]-rc[i]) and outside[a].all() and outside[b].all()
    distance=np.sqrt(np.sum(((rc[a]-rc[i])*scale)**2,axis=1))/1000
    local=distance<=1500+1e-10
    if not local.any():return None,"no_local_pair"
    da=Z[a]-Z[i];db=Z[b]-Z[j]
    rms=np.sqrt(np.mean(np.concatenate([da*da,db*db],axis=1),axis=1))
    maximum=np.maximum(np.max(abs(da),axis=1),np.max(abs(db),axis=1))
    env=local&(rms<=.75+1e-12)&(maximum<=2.5+1e-12)
    if env.sum()<5:return None,"fewer_than5_environment_pairs"
    nblock=len(np.unique(rc[a[env]]//5,axis=0))
    if nblock<2:return None,"fewer_than2_donor_blocks"
    assert np.array_equal(rc[b[env]]-rc[j],rc[a[env]]-rc[i])
    # Reversing source/donor endpoints preserves membership and environmental distances.
    assert np.allclose(np.sqrt(np.mean(np.concatenate([db*db,da*da],axis=1),axis=1)),rms)
    assert np.allclose(np.sqrt(np.sum(((rc[b]-rc[j])*scale)**2,axis=1))/1000,distance)
    assert np.all(key[b,a]==geom[3][h])
    return {"a":a,"b":b,"local":local,"env":env,"distance":distance,"rms":rms,"maximum":maximum,
            "signed":.5*(da+db),"absolute":.5*(abs(da)+abs(db)),"blocks":nblock},None

def conditional(gr,c,p):
    a,b=c["a"],c["b"];pair=gr[0][4]
    v=pair[a,b].reshape(len(a),6)
    wt=p[a]*p[b]
    values=[];ess=None
    for mask in (np.ones(len(a),bool),c["local"],c["env"]):
        w=wt[mask];assert np.all(w>0)
        w=w/w.sum()
        assert abs(w.sum()-1)<1e-10
        values.append((w@v[mask]).reshape(3,2))
        if len(values)==3:ess=w
    assert ess is not None
    e=c["env"]
    d=np.array([len(a),c["local"].sum(),e.sum(),c["blocks"],1/(ess@ess),
                ess@c["rms"][e],ess@c["maximum"][e],ess@c["distance"][e]])
    assert d[4]<=d[2]+1e-9 and d[5]<=.75+1e-10 and d[6]<=2.5+1e-10 and d[7]<=1500+1e-8
    return np.stack(values),d,ess@c["signed"][e],ess@c["absolute"][e]

def metrics(a,bg):
    # a = O/G/L/E x A/B/W x two structural axes.
    M=np.concatenate([a,a.sum(1,keepdims=True)],axis=1)
    A,B,W,T=bg
    fine=M[:,1:3].sum(1)/(B+W)
    assert np.allclose(M[:,3],M[:,:3].sum(1))
    r=np.stack([*M.reshape(16,2),*fine,fine[0]-fine[1],fine[0]-fine[2],fine[0]-fine[3],
        fine[2]-fine[1],fine[3]-fine[2],(M[0,0]-M[3,0])/A,(M[0,3]-M[3,3])/T,
        (M[0,1]-M[3,1])/B,(M[0,2]-M[3,2])/W])
    assert r.shape==(len(METRICS),2) and np.isfinite(r).all()
    assert np.allclose(r[METRICS.index("O_minus_G_fine")],
        r[METRICS.index("L_minus_G_fine")]+r[METRICS.index("E_minus_L_fine")]+r[METRICS.index("O_minus_E_fine")],atol=1e-10)
    return r

def taxweights(rows):
    fam=sorted(set(r["family"] for r in rows));p=np.zeros(len(rows))
    for f in fam:
        ix=[i for i,r in enumerate(rows) if r["family"]==f]
        gens=sorted(set(rows[i]["genus"] for i in ix))
        for g in gens:
            j=[i for i in ix if rows[i]["genus"]==g]
            p[j]=1/(len(fam)*len(gens)*len(j))
    assert abs(p.sum()-1)<1e-10
    return p

def summary(rows):
    if not rows:return None
    p=taxweights(rows);z=np.stack([r["metrics"] for r in rows])
    m=np.einsum("i,ijk->jk",p,z)
    out={"species":len(rows),"families":len(set(r["family"] for r in rows)),"genera":len(set(r["genus"] for r in rows)),
        "weighted_mean":m.tolist(),"species_mean":z.mean(0).tolist(),
        "species_quantiles":np.quantile(z,[0,.25,.5,.75,1],axis=0).tolist(),
        "matched_mass_quantiles":np.quantile([r["mass"] for r in rows],[0,.25,.5,.75,1]).tolist(),
        "diagnostics":dict(zip(DIAGS,(p@np.stack([r["diagnostics"] for r in rows])).tolist())),
        "signed_covariate_difference":(p@np.stack([r["signed"] for r in rows])).tolist(),
        "absolute_covariate_difference":(p@np.stack([r["absolute"] for r in rows])).tolist(),
        "positive_species_rows":(z[:,METRICS.index("O_minus_E_fine")]>0).sum(0).tolist()}
    return out

def report(by):
    vals=[by[r]["summary"] for r in REGS]
    gate=all(x is not None and x["species"]>=20 and x["families"]>=5 for x in vals)
    out={"regional_support_pass":bool(gate),"screen":False}
    if any(x is None for x in vals):return out
    a=np.stack([x["weighted_mean"] for x in vals]);x=a[:,METRICS.index("O_minus_E_fine"),:]
    loo={r:np.delete(x,i,axis=0).mean(0).tolist() for i,r in enumerate(REGS)}
    out.update(aggregate=a.mean(0).tolist(),positive_regions=(x>0).sum(0).tolist(),omit_region_fine_residual=loo,
               observed_over_matched_fine=(a.mean(0)[METRICS.index("O_fine_ratio")]/a.mean(0)[METRICS.index("E_fine_ratio")]).tolist(),
               screen=bool(gate and np.all((x>0).sum(0)>=3) and np.all(x.mean(0)>0) and all(np.all(np.array(q)>0) for q in loo.values())))
    return out

def selftest():
    # At least two distinct donor blocks, signed shift (0,1), all environmental values close.
    rc=np.array([[r,c] for r in range(0,12,2) for c in (0,1)],int)
    rng=np.random.default_rng(20261202)
    m=rng.random((len(rc),2));b=rng.random((len(rc),2));w=rng.random((len(rc),2))
    Z=np.zeros((len(rc),2));Z[:,0]=.01*np.arange(len(rc));Z[:,1]=.02*np.arange(len(rc))
    gr=geometry(rc,m,b,w);p=np.arange(1.,len(rc)+1);p/=p.sum()
    ix=np.array([0,1]);c,reason=candidate(rc,Z,gr,ix,0,1,np.array([96000.,96000.]))
    assert reason is None and c is not None
    got,di,_,_=conditional(gr,c,p);vals=[];ww=[]
    for a in range(2,len(rc)):
        for b0 in range(2,len(rc)):
            if np.array_equal(rc[b0]-rc[a],rc[1]-rc[0]):
                vals.append(gr[0][4][a,b0]);ww.append(p[a]*p[b0])
    assert len(vals)==5
    expected=np.average(np.stack(vals),weights=ww,axis=0)
    e=float(np.max(abs(got-expected[None,:,:])));assert e<1e-10
    return e

def evaluate(R,rc,reg,eligible,V,clim,cc,vc,family,genus,T,o):
    old=json.loads((Path(__file__).parent/"V67_DISPLACEMENT_CONDITIONED_EXPOSURE_RESULT.json").read_text())
    prev={}
    v67.evaluate(R,rc,reg,eligible,V,family,genus,prev)
    errs=[]
    assert prev["primary_pass"]==old["primary_pass"]==True and prev["outside_pass"]==old["outside_pass"]==True
    for d in DESIGNS:
        a=prev["results"][d];b=old["results"][d]
        for k in ("primary_short","outside_screen"):
            assert a[k]["screen"]==b[k]["screen"]
            errs.append(diff(a[k]["aggregate"],b[k]["aggregate"]))
        for r in REGS:
            for band in v66.BANDS:
                x=a["regions"][r][band];y=b["regions"][r][band]
                assert (x["species"],x["families"],x["genera"])==(y["species"],y["families"],y["genera"])
                errs.append(diff(x["weighted_mean"],y["weighted_mean"]))
            x=a["outside_short"][r];y=b["outside_short"][r]
            assert (x["candidate_rows"],x["retained_rows"])==(y["candidate_rows"],y["retained_rows"])
            errs.append(diff(x["summary"]["weighted_mean"],y["summary"]["weighted_mean"]))
    assert max(errs)<1e-10
    o["V67_replay"]={"max_relative_error":max(errs),"replayed_both_screens":True,"source_replay":prev["replay"]}
    del prev
    o["status"]="MATCHED_REFERENCE";save(o)
    all_results={d:{"regions":{}} for d in DESIGNS}
    total_short=0
    for r in REGS:
        ids=np.flatnonzero(eligible&(reg==r));coords=rc[ids]
        m=V[ids][:,[0,3]];b=V[ids,4:6];w=V[ids,6:8]
        X=np.c_[clim[ids],np.log1p(V[ids,0]),V[ids,1],np.log1p(V[ids,2]),V[ids,3],V[ids,8:10],cc[ids],vc[ids]]
        assert X.shape[1]==len(FEATURES) and np.isfinite(X).all()
        sd=X.std(0);active=sd>1e-12
        assert active.any()
        Z=(X[:,active]-X[:,active].mean(0))/sd[active]
        gr=geometry(coords,m,b,w)
        bg={};p={};rows={};masses={};reason_mass={};pair_counts={}
        for d in DESIGNS:
            p[d]=v66.weights(coords,d);bg[d],_=v66.moments(m,b,w,p[d])
            assert np.all(bg[d]>0)
            rows[d]=[];masses[d]=[];reason_mass[d]={}
        nshort=0
        for s in range(len(R)):
            ix=np.flatnonzero(R[s,ids])
            if len(ix)<5 or len(ix)>31 or len(np.unique(coords[ix]//5,axis=0))<3 or len(np.unique(coords[ix]//10,axis=0))<2:continue
            nshort+=1;total_short+=1
            q={d:v66.weights(coords[ix],d) for d in DESIGNS}
            sums={d:np.zeros((4,3,2)) for d in DESIGNS}
            dg={d:np.zeros(len(DIAGS)) for d in DESIGNS}
            sgn={d:np.zeros(int(active.sum())) for d in DESIGNS};ab={d:np.zeros(int(active.sum())) for d in DESIGNS}
            retained=dict.fromkeys(DESIGNS,0.)
            mass_reason={d:{} for d in DESIGNS}
            nall=0
            for i0,i in enumerate(ix):
                for j0 in range(i0,len(ix)):
                    j=ix[j0];nall+=1
                    c,reason=candidate(coords,Z,gr,ix,i,j,np.array([abs(T.e),abs(T.a)]))
                    pair_counts[reason or "matched"]=pair_counts.get(reason or "matched",0)+1
                    weights={d:float(q[d][i0]*q[d][j0]*(1 if i0==j0 else 2)) for d in DESIGNS}
                    if reason:
                        for d,v in weights.items():mass_reason[d][reason]=mass_reason[d].get(reason,0.)+v
                        continue
                    for d,v in weights.items():
                        pred,di,signed,absolute=conditional(gr,c,p[d])
                        values=np.concatenate([gr[0][4][i,j][None,:,:],pred],axis=0)
                        sums[d]+=v*values;dg[d]+=v*di;sgn[d]+=v*signed;ab[d]+=v*absolute;retained[d]+=v
            assert nall==len(ix)*(len(ix)+1)//2
            for d in DESIGNS:
                mass=retained[d];assert abs(mass+sum(mass_reason[d].values())-1)<1e-10
                masses[d].append(mass)
                for k,v in mass_reason[d].items():reason_mass[d][k]=reason_mass[d].get(k,0.)+v
                if mass<.8-1e-12:continue
                signed=np.zeros(len(FEATURES));absolute=signed.copy();signed[active]=sgn[d]/mass;absolute[active]=ab[d]/mass
                rows[d].append({"family":family[s],"genus":genus[s],"mass":mass,
                    "metrics":metrics(sums[d]/mass,bg[d]),"diagnostics":dg[d]/mass,
                    "signed":signed,"absolute":absolute})
        assert nshort==old["results"]["cell"]["regions"][r]["short"]["species"]
        for d in DESIGNS:
            all_results[d]["regions"][r]={"candidate_rows":nshort,"retained_rows":len(rows[d]),"excluded_rows":nshort-len(rows[d]),
                "all_pair_mass_quantiles":np.quantile(masses[d],[0,.25,.5,.75,1]).tolist(),
                "mean_excluded_mass_by_reason":{k:v/nshort for k,v in reason_mass[d].items()},"unordered_pair_counts":pair_counts,
                "active_features":[k for k,a in zip(FEATURES,active) if a],"regional_feature_SD":sd.tolist(),"summary":summary(rows[d])}
        print("V68_REGION",r,nshort,{d:len(rows[d]) for d in DESIGNS},flush=True)
        o["results"]=all_results;save(o)
    assert total_short==159
    for d,v in all_results.items():v["assessment"]=report(v["regions"])
    o["primary_pass"]=all(v["assessment"]["screen"] for v in all_results.values())

def main():
    o={"status":"START","scope":"Local and ordinary-environment matched structural exposure, not realized use",
       "V67_commit":"bb173dc1f49ed04c43ac42135901f813044c4133","metric_order":METRICS,"feature_order":FEATURES,"axis_order":list(v66.AXES)}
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
        print("V68_RESULT="+json.dumps({"status":o["status"],"primary_pass":o["primary_pass"],"toy_error":o["toy_error"],"V67_replay":o["V67_replay"],"metric_order":METRICS,"feature_order":FEATURES,
            "results":{d:{"assessment":v["assessment"],"regions":{r:{**{k:x for k,x in z.items() if k!="summary"},"summary":{k:x for k,x in z["summary"].items() if k!="species_quantiles"} if z["summary"] else None} for r,z in v["regions"].items()}} for d,v in o["results"].items()}},allow_nan=False),flush=True)
    except Exception as e:
        o["failed_at"]=o["status"];o["status"]="STOP";o["error_type"]=type(e).__name__;save(o);raise
if __name__=="__main__":main()
