"""Quadratic full-support moment ceiling and macro diagnostic on frozen atlas."""
from pathlib import Path
import json,hashlib
import numpy as np,rasterio
from numpy.polynomial.legendre import leggauss
from pyproj import Transformer
from aviator_acoustic_variation import load,weight,reach
from partial_id_vertical_fd import artifact,quant
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v5_structure import weights
from vertical_multilayer_information import kernel,information
OUT=Path("vertical_moment_ceiling.json")
LAYOUTS={3:("wide3",(.05,.5,.95)),4:("spread4",(.05,.35,.65,.95))}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("MOMENT_STAGE",o["status"],flush=True)
def poly(r,w,H,pos,m):
    H=np.asarray(H,float);x=(np.arange(m)+.5)/m-.5;y=np.asarray(pos)-.5
    q=(np.dot(w,r*r)/H[:,None,None]**2-y[None,:,None]**2+2*y[None,:,None]*x[None,None,:]-x[None,None,:]**2-1/(12*m*m))/len(pos)
    return q
def direct(r,w,H,pos,m):
    nodes,ww=leggauss(3);K=np.zeros((len(pos),m))
    for j,h in enumerate(pos):
        for k in range(m):
            l,u=k/m,(k+1)/m
            for a,b in zip(r/H,w):
                lo=max(l,h-a);hi=min(u,h+a)
                if hi>lo:
                    zz=(hi+lo)/2+(hi-lo)/2*nodes
                    K[j,k]+=b*(hi-lo)/2*np.dot(ww,a*a-(zz-h)**2)*m/len(pos)
    return K
def test():
    rng=np.random.default_rng(20261204);err=0.;nulle=0.;de=0.;checks=0
    for m in (3,4,5,6,8):
        for J in (2,3,4,6,8):
            for _ in range(12):
                h=np.sort(rng.uniform(0,.5,J//2));pos=np.r_[h,([.5] if J%2 else []),1-h[::-1]]
                r=rng.uniform(max(pos.max(),1-pos.min())+.001,4,8);w=rng.random(8);w/=w.sum()
                K=direct(r,w,1.,pos,m);Q=poly(r,w,np.array([1.]),pos,m)[0]
                e=float(np.max(abs(K-Q)));err=max(err,e);assert e<1e-12
                ev,rank,_=information(K[None]);assert rank[0]<=min(2,J-1,m-1)
                x=(np.arange(m)+.5)/m-.5;y=pos-.5;t=np.dot(w,r*r)-np.mean(y*y)-1/12
                p=K.mean(1)/t;T=K.sum(0)
                d=(K-p[:,None]*T)/t
                D=2*y[:,None]*x/(J*t)-(y[:,None]**2-np.mean(y*y))*(x*x+1/(12*m*m))/(J*t*t)
                e=float(np.max(abs((d-d.mean(1)[:,None])-(D-D.mean(1)[:,None]))));de=max(de,e);assert e<1e-12
                if m>=4:
                    v=np.zeros(m);v[:4]=[1,-3,3,-1];v/=np.linalg.norm(v)
                    e=float(np.linalg.norm(K@v));nulle=max(nulle,e);assert e<1e-12
                checks+=1
    K=direct(np.array([2.]),np.ones(1),1.,LAYOUTS[4][1],4)
    q=np.array([0.,.75,0.,.25]);p=np.array([.25,0.,.75,0.]);assert np.allclose(K@q,K@p,atol=1e-14)
    return {"full_support_cases":checks,"max_kernel_error":err,"max_moment_derivative_error":de,"max_higher_contrast_residual":nulle,"equivalent_profiles":[q.tolist(),p.tolist()],"equal_expected_count_vector":(K@q).tolist()}
def diagnosis(r,w,H,pos,m):
    H=np.asarray(H,float);w=np.asarray(w,float);w=w/w.sum()
    K=kernel(r,w,H,pos,m)/H[:,None,None]**2;Q=poly(r,w,H,pos,m)
    C=K-Q;assert np.min(C)>-1e-9
    cut=max(max(pos),1-min(pos))*H
    order=np.argsort(r);idx=np.searchsorted(r[order],cut,side="left")
    broad=idx==0
    mass=np.r_[0.,np.cumsum(w[order])][idx]
    if broad.any():
        assert np.max(abs(C[broad]))<1e-8
    ev,rank,T0=information(K);assert np.all(rank[broad]<=2)
    d={"broad":broad.astype(float),"clipped_mass":mass,"rank_full":(rank==m-1).astype(float),
       "weak_eigen":ev[:,0]/m,"practical":(ev[:,0]/m>=.01).astype(float),
       "mean_positive_correction":np.maximum(C,0).mean((1,2))}
    if m==4:
        v=np.array([1.,-3.,3.,-1.])/np.sqrt(20)
        assert np.max(abs(Q@v))<1e-9
        p=K.mean(2)/T0[:,None]
        vK=K@v;vC=C@v
        a=(vK-p*vK.sum(1)[:,None])/T0[:,None]
        b=(vC-p*vC.sum(1)[:,None])/T0[:,None]
        assert np.max(abs(a-b))<1e-8
        I=np.sum(np.divide(a*a,p,out=np.zeros_like(a),where=p>0),axis=1)/m
        assert np.all(I>=ev[:,0]/m-1e-10)
        if broad.any():assert np.max(I[broad])<1e-16
        d["cubic_info"]=I
    return d
def main():
    o={"status":"START","limits":["exact moment ceiling conditional on ideal quadratic operator","same hypothetical transferred frequency mixture","no real detector or flight-height calibration"]}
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
                for m,(lname,pos) in LAYOUTS.items():
                    arrays={}
                    for j,sid in enumerate(roster):
                        hit=present[j]
                        if not hit.any():continue
                        freq=pf[sid]*np.exp(delta);q=(freq>=10)&(freq<=110);ww=w0[q].copy();assert ww.sum()>=.9-1e-12
                        d0=diagnosis(reach(freq[q],B),ww,H[hit],pos,m)
                        for k,v in d0.items():
                            if k not in arrays:arrays[k]=np.zeros(present.shape)
                            arrays[k][j,hit]=v
                    data={k:x.sum(0)/n for k,x in arrays.items()}
                    if B==60:
                        for k,prior_key in [("rank_full","full_rank_fraction"),("weak_eigen","min_eigen_relative"),("practical","practical_rank_fraction")]:
                            e=float(np.max(abs(data[k]-D3[f"{name}_B60_m{m}_{lname}_{prior_key}"][ids])));replay=max(replay,e);checks+=len(ids);assert e<2e-6
                    rr={}
                    for k in ["all",*REGIONS]:
                        mask=np.ones(len(ids),bool) if k=="all" else reg[ids]==k
                        if not mask.any():continue
                        mk=np.zeros(N,bool);mk[ids[mask]]=True;wt=weights(reg,block,mk)[ids[mask]]
                        inc=present[:,mask];is_broad=arrays["broad"][:,mask].astype(bool)
                        r0={"cells":int(mask.sum()),"species_cell_incidence":int(inc.sum()),"broad_incidence":int((inc&is_broad).sum()),"metrics":{k:{"cell_equal":quant(x[mask]),"region_block_mean":float(wt@x[mask])} for k,x in data.items()},"conditional_incidence":{}}
                        for lab,sel in [("broad",inc&is_broad),("clipped",inc&~is_broad)]:
                            r0["conditional_incidence"][lab]={"n":int(sel.sum()),"means":{k:float(v[:,mask][sel].mean()) for k,v in arrays.items()} if sel.any() else {}}
                        rr[k]=r0
                    co["scenarios"][str(B)][str(m)]=rr
                    if B==60:
                        for k,v in data.items():add(f"B60_m{m}_{k}",v)
                    print("MOMENT_SCENARIO",name,B,m,json.dumps({"means":{k:float(v.mean()) for k,v in data.items()},"conditional_incidence":rr["all"]["conditional_incidence"]},allow_nan=False),flush=True)
        o["audit"]={"prior_rank_map_checks":checks,"max_replay_error":replay}
        p=Path("vertical_moment_ceiling_96km.tif")
        with rasterio.open(p,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            ds.update_tags(interpretation="Conditional quadratic moment ceiling, not actual altitude or calibrated detection.")
            for i,(k,v) in enumerate(bands.items(),1):ds.write(v,i);ds.set_band_description(i,k)
        with rasterio.open(p) as ds:
            for i,(k,v) in enumerate(bands.items(),1):assert ds.descriptions[i-1]==k and np.array_equal(ds.read(i),v)
        o["map"]={"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"bands":list(bands)}
        o["status"]="COMPLETE_CONDITIONAL_MOMENT_CEILING";save(o)
        print("MOMENT_RESULT",json.dumps({"selftest":o["selftest"],"audit":o["audit"],"map":o["map"]},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240];save(o);raise
if __name__=="__main__":main()
