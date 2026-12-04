"""Finite-sample simple profile discrimination on the frozen ideal operator."""
from pathlib import Path
import json,hashlib,itertools,math
import numpy as np,rasterio
from pyproj import Transformer
from aviator_acoustic_variation import load,weight,reach
from partial_id_vertical_fd import artifact,quant
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v5_structure import weights
from vertical_multilayer_information import kernel
OUT=Path("vertical_profile_discrimination.json")
LAYOUTS={"base2":(.2,.8),"verywide2":(.05,.95),"spread4":(.05,.35,.65,.95),"centers4":(.125,.375,.625,.875)}
PROFILES={"mean":([.4,.4,.1,.1],[.1,.1,.4,.4]),"center":([0,.5,.5,0],[.5,0,0,.5]),"shape":([0,.75,0,.25],[.25,0,.75,0])}
NTEST=(100,1000,10000)
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("PROFILE_DISC_STAGE",o["status"],flush=True)
def affinity(P,Q):
    h=.5*np.sum((np.sqrt(P)-np.sqrt(Q))**2,axis=1)
    assert np.all(h>=0) and np.max(h)<=1+1e-12
    return np.clip(h,0,1)
def risks(h,n):
    h=np.asarray(h,float)
    with np.errstate(divide="ignore"):
        l=np.log1p(-h)
    return .5*(1-np.sqrt(np.maximum(0,-np.expm1(2*n*l)))),.5*np.exp(n*l)
def n_bounds(h):
    h=np.asarray(h,float)
    with np.errstate(divide="ignore",invalid="ignore"):
        l=np.log1p(-h)
        a=np.maximum(1,np.ceil(np.log(.36)/(2*l)))
        b=np.maximum(1,np.ceil(np.log(.2)/l))
    a=np.where(h==0,np.inf,a);b=np.where(h==0,np.inf,b)
    assert np.all(a<=b)
    return a,b
def test():
    rng=np.random.default_rng(20261204);checks=0;maxerr=0.
    # Exact independent event-sequence risk by products, small n only.
    for J in (2,3,4):
        for _ in range(25):
            P=rng.dirichlet(np.ones(J));Q=rng.dirichlet(np.ones(J))
            h=affinity(P[None],Q[None])[0]
            assert abs(1-h-np.dot(np.sqrt(P),np.sqrt(Q)))<1e-12
            for n in (1,2,4,6):
                p=np.array([1.]);q=np.array([1.])
                for _ in range(n):
                    p=np.outer(p,P).ravel();q=np.outer(q,Q).ravel()
                ex=.5*np.minimum(p,q).sum()
                lo,hi=risks(h,n);e=max(0,float(lo-ex),float(ex-hi));maxerr=max(maxerr,e)
                assert e<1e-12;checks+=1
    assert np.allclose(risks(np.array([0.,1.]),1),[[.5,0],[.5,0]])
    x=(np.arange(4)+.5)/4-.5
    p,q=map(np.array,PROFILES["shape"]);assert abs((p-q)@x)<1e-12 and abs((p-q)@(x*x))<1e-12
    p,q=map(np.array,PROFILES["center"]);assert abs((p-q)@x)<1e-12
    return {"exact_risk_checks":checks,"max_bound_violation":maxerr}
def evaluate(K,kind,broad):
    q,p=map(np.array,PROFILES[kind]);k=K@q;k2=K@p;t=k.sum(1);u=k2.sum(1)
    support=(t>0)&(u>0)
    P=np.divide(k,t[:,None],out=np.zeros_like(k),where=t[:,None]>0)
    Q=np.divide(k2,u[:,None],out=np.zeros_like(k2),where=u[:,None]>0)
    h=affinity(P,Q)
    structural=support&((broad if kind=="shape" else np.zeros(len(t),bool))|((K.shape[1]==2) if kind=="center" else False))
    if structural.any():assert np.max(h[structural])<1e-18
    h=np.where(structural,0.,h)
    unresolved=support&~structural&(h<=1e-24)
    valid=support&~unresolved
    a,b=n_bounds(h)
    out={"support":support.astype(float),"exact_equal":structural.astype(float),"numeric_unresolved":unresolved.astype(float),
         "h2":np.where(support,h,0.),"necessary":np.where(valid,a,np.nan),"sufficient":np.where(valid,b,np.nan)}
    for n in NTEST:
        l,r=risks(h,n)
        out[f"ruled_out_{n}"]=np.where(valid,l>.1+1e-12,0).astype(float)
        out[f"guaranteed_{n}"]=np.where(valid,r<=.1-1e-12,0).astype(float)
        out[f"risk_lower_{n}"]=np.where(valid,l,np.nan)
        out[f"risk_upper_{n}"]=np.where(valid,r,np.nan)
    return out
def main():
    o={"status":"START","limits":["known simple hypotheses and ideal iid channel labels","conditional on count; no calibration","synthetic profiles and hypothetical PF mixture","not real recording effort or ecological power"]}
    try:
        o["selftest"]=test()
        prev=artifact(15806674751,"09325f067859a95756dcbbc0cdc054dfd682002d29a72846751b06672392ff8a")
        old=json.loads(prev.read("aviator_mixture_operator.json"));assert old["status"]=="COMPLETE_CONDITIONAL_MIXTURE_OPERATOR"
        raw=prev.read("aviator_mixture_operator_96km.tif");assert hashlib.sha256(raw).hexdigest()=="6b675c8950e30092811b90b682cae2201e3067bd6b3a349ca30471f8c9883978"
        prev2=artifact(15812489645,"55cfef963810603dae4ac14b088d2fdf1e6bf18e1de8dac568f35b5953a85b69")
        ambiguity=json.loads(prev2.read("vertical_observation_ambiguity.json"));assert ambiguity["status"]=="COMPLETE_CONDITIONAL_FD_AMBIGUITY"
        raw2=prev2.read("vertical_observation_ambiguity_96km.tif");assert hashlib.sha256(raw2).hexdigest()=="8bde76220c379dff927c7c7d08952b0145736904706684ca1aec46ca148d358c"
        pa=artifact(15813605793,"256a6a4d63ec2d054572c7d934cfa49107124058e36691fbf33a8fe33841b2b3")
        assert json.loads(pa.read("vertical_detector_layout.json"))["status"]=="COMPLETE_CONDITIONAL_LAYOUT_COMPARISON"
        assert hashlib.sha256(pa.read("vertical_detector_layout_96km.tif")).hexdigest()=="ac49798b7012caae4a1a9f76900ccac503635c3603084d35d67b725de367f0b9"
        ml=artifact(15813821789,"886b6d5dd8cbb194036b40e344bea295e74e17d382586451d6caf07c0060c625")
        prior=json.loads(ml.read("vertical_multilayer_information.json"));assert prior["status"]=="COMPLETE_CONDITIONAL_MULTILAYER_INFORMATION"
        raw3=ml.read("vertical_multilayer_information_96km.tif");assert hashlib.sha256(raw3).hexdigest()=="e04281ed63dfcae889184c38b5aa18a602d724c3b0336f816c7d5ab9b3a150ce"
        mm=artifact(15814455777,"08df32e10afad29800b8c58145d6ea761e107dd65eb0ada28dc63b144d9ed503")
        mr=json.loads(mm.read("vertical_moment_ceiling.json"));assert mr["status"]=="COMPLETE_CONDITIONAL_MOMENT_CEILING"
        mraw=mm.read("vertical_moment_ceiling_96km.tif");assert hashlib.sha256(mraw).hexdigest()=="d1f7b3104edfe2f406691e6dda10db54329f18aa118d79207d4facc951ed0250"
        at=artifact(15776319230,"a2f4121a330171947fb4f275933c25acedaf98f593ff607d21c05c79d9099a2e")
        atm=json.loads(at.read("acoustic_atmosphere_atlas.json"));assert len(atm["species"])==262
        d,s,a=load(o);f=a[:,1];w0=weight(d,s);center=float(w0@np.log(f));delta=np.log(f)-center
        assert len(f)==2938 and abs(float(w0@(delta**2))-old["empirical_shape"]["log_variance"])<1e-10
        a=source(o);w=wing(o);ns,R,shape,crs,T=read_ranges(o);ix={n:i for i,n in enumerate(ns)}
        joint=sorted(set(atm["species"])&set(w.index));assert len(joint)==147
        pf=a.loc[joint,"PF"].to_numpy(float);assert np.array_equal(pf,[atm["species"][n]["PF_kHz"] for n in joint])
        z=np.c_[np.log(pf),w.loc[joint,"AR"].to_numpy(float),np.log(w.loc[joint,"WL_N_m2"].to_numpy(float))]
        z/=z.std(0);J=R[[ix[n] for n in joint]];full=R.sum(0);N=R.shape[1]
        with rasterio.MemoryFile(raw) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            D={k:ds.read(i).ravel().astype(float) for i,k in enumerate(ds.descriptions,1)}
        with rasterio.MemoryFile(raw2) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            D2={k:ds.read(i).ravel().astype(float) for i,k in enumerate(ds.descriptions,1)}
        with rasterio.MemoryFile(raw3) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            D3={k:ds.read(i).ravel().astype(float) for i,k in enumerate(ds.descriptions,1)}
        with rasterio.MemoryFile(mraw) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            DM={k:ds.read(i).ravel().astype(float) for i,k in enumerate(ds.descriptions,1)}
        rc=np.array(np.unravel_index(np.arange(N),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(N,"other",dtype="U24")
        for k,(l,h,b,t) in REGIONS.items():
            hit=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[hit]=="other");reg[hit]=k
        block=np.unique(rc//5,axis=0,return_inverse=True)[1]
        F=pf[:,None]*np.exp(delta[None,:]);inside=(F>=10)&(F<=110);mass=inside@w0
        exact=inside.all(1);broader=mass>=.9-1e-12
        bands={};o["cohorts"]={};replay=0.;checks=0;maxwidth=0.
        for name,keep in [("full",exact),("truncate90",broader)]:
            ids=np.flatnonzero(D[name+"_richness"]!=-9999);H=D[name+"_RH98_m"][ids];roster=np.flatnonzero(keep)
            assert len(ids)==old["cohorts"][name]["cells"] and len(roster)==old["cohorts"][name]["species"]
            present=J[roster][:,ids];n=present.sum(0)
            assert np.array_equal(n,D[name+"_richness"][ids]) and np.allclose(n/full[ids],D[name+"_coverage"][ids],atol=1e-7)
            assert np.all(H>5) and np.all(reg[ids]!="other")
            cells={}
            def add(key,v):
                v=np.asarray(v,float);assert len(v)==len(ids) and np.isfinite(v).all()
                arr=np.full(N,-9999.,dtype="float32");arr[ids]=v;bands[name+"_"+key]=arr.reshape(shape)
            add("richness",n);add("coverage",n/full[ids]);add("RH98_m",H)
            co={"species":len(roster),"cells":len(ids),"scenarios":{}}
            o["cohorts"][name]=co
            for B in (40,60,80):
                co["scenarios"][str(B)]={}
                spectra={}
                for j,sid in enumerate(roster):
                    freq=pf[sid]*np.exp(delta);q=(freq>=10)&(freq<=110);ww=w0[q].copy();assert ww.sum()>=.9-1e-12
                    spectra[j]=(reach(freq[q],B),ww)
                for lname,pos in LAYOUTS.items():
                    arrays={k:{} for k in PROFILES};broad_all=np.zeros(present.shape,bool)
                    for j in range(len(roster)):
                        hit=present[j]
                        if not hit.any():continue
                        r,wv=spectra[j];K=kernel(r,wv,H[hit],pos,4)
                        broad=np.min(r)>=max(max(pos),1-min(pos))*H[hit];broad_all[j,hit]=broad
                        for kind in PROFILES:
                            v=evaluate(K,kind,broad)
                            for k,x in v.items():
                                if k not in arrays[kind]:arrays[kind][k]=np.full(present.shape,np.nan)
                                arrays[kind][k][j,hit]=x
                    if B==60 and lname=="spread4":
                        e=float(np.max(abs(broad_all.sum(0)/n-DM[f"{name}_B60_m4_broad"][ids])));assert e<2e-6;replay=max(replay,e);checks+=len(ids)
                    co["scenarios"][str(B)][lname]={}
                    for kind,v in arrays.items():
                        supported=present&(v["support"]==1)
                        valid=supported&(v["numeric_unresolved"]==0)
                        count=supported.sum(0);nv=valid.sum(0)
                        data={"support_fraction":count/n,"valid_fraction":nv/n}
                        for k in ["exact_equal","numeric_unresolved","ruled_out_100","ruled_out_1000","ruled_out_10000","guaranteed_100","guaranteed_1000","guaranteed_10000"]:
                            # Denominator all mapped species in cohort. Unresolved / unsupported reported separately.
                            data[k]=np.nansum(v[k],axis=0)/n
                        data["finite_n_fraction"]=np.sum(valid&np.isfinite(v["necessary"]),axis=0)/n
                        rr={}
                        for k in ["all",*REGIONS]:
                            mask=np.ones(len(ids),bool) if k=="all" else reg[ids]==k
                            if not mask.any():continue
                            mk=np.zeros(N,bool);mk[ids[mask]]=True;wt=weights(reg,block,mk)[ids[mask]]
                            fin=valid[:,mask]&np.isfinite(v["necessary"][:,mask])
                            rr[k]={"cells":int(mask.sum()),"incidences":int(present[:,mask].sum()),"metrics":{k:{"cell_equal":quant(x[mask]),"region_block_mean":float(wt@x[mask])} for k,x in data.items()},
                                "finite_n_bounds":{k:quant(v[k][:,mask][fin]) for k in ("necessary","sufficient")} if fin.any() else None,
                                "finite_n_incidence":int(fin.sum())}
                        co["scenarios"][str(B)][lname][kind]=rr
                        if B==60:
                            for k in ("support_fraction","exact_equal","numeric_unresolved","ruled_out_1000","ruled_out_10000","guaranteed_1000","guaranteed_10000"):add(f"B60_{lname}_{kind}_{k}",data[k])
                        if lname=="spread4":
                            print("PROFILE_DISC_SCENARIO",name,B,lname,kind,json.dumps({"means":{k:float(x.mean()) for k,x in data.items()},"finite_n_bounds":rr["all"]["finite_n_bounds"],"finite_n_incidence":rr["all"]["finite_n_incidence"]},allow_nan=False),flush=True)
        o["audit"]={"prior_broad_map_checks":checks,"max_replay_error":replay}
        p=Path("vertical_profile_discrimination_96km.tif")
        with rasterio.open(p,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            ds.update_tags(interpretation="Ideal iid conditional channel discrimination of fixed profiles; NOT actual survey sample-size requirements.")
            for i,(k,v) in enumerate(bands.items(),1):ds.write(v,i);ds.set_band_description(i,k)
        with rasterio.open(p) as ds:
            for i,(k,v) in enumerate(bands.items(),1):assert ds.descriptions[i-1]==k and np.array_equal(ds.read(i),v)
        o["map"]={"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"bands":list(bands)}
        o["status"]="COMPLETE_CONDITIONAL_PROFILE_DISCRIMINATION";save(o)
        print("PROFILE_DISC_RESULT",json.dumps({"selftest":o["selftest"],"audit":o["audit"],"map":o["map"]},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240];save(o);raise
if __name__=="__main__":main()
