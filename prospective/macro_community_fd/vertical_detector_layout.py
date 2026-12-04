"""Ideal symmetric detector layout comparison, with fixed total exposure."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,rasterio
from numpy.polynomial.legendre import leggauss
from pyproj import Transformer
from aviator_acoustic_variation import load,weight,reach
from aviator_mixture_operator import operator,primitive
from partial_id_vertical_fd import artifact,quant
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v5_structure import weights
from joint_vertical_capacity import domains,score
from vertical_observation_ambiguity import prep,boxcap,selftest
OUT=Path("vertical_detector_layout.json")
LAYOUTS={"base2":(.2,.8),"wide2":(.1,.9),"verywide2":(.05,.95),"narrow2":(.3,.7),"spread4":(.05,.35,.65,.95),"outer4":(.1,.4,.6,.9)}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("LAYOUT_STAGE",o["status"],flush=True)
def layout(r,w,H,pos):
    H=np.asarray(H,float);pos=np.asarray(pos,float)
    assert np.allclose(pos,1-pos[::-1]) and np.all(H>0)
    a=[];b=[]
    for x in pos:
        l=primitive(r,w,-x*H);m=primitive(r,w,(.5-x)*H);u=primitive(r,w,(1-x)*H)
        a.append((m-l)/(.5*H*len(pos)));b.append((u-m)/(.5*H*len(pos)))
    a=np.asarray(a);b=np.asarray(b)
    assert np.min(a)>=-1e-8 and np.min(b)>=-1e-8
    a=np.maximum(a,0);b=np.maximum(b,0)
    T=a.sum(0);assert np.all(T>0) and np.allclose(T,b.sum(0),atol=1e-8,rtol=1e-9)
    p=(a+b)/(2*T);d=(b-a)/T
    assert np.allclose(p.sum(0),1,atol=1e-10) and np.allclose(d.sum(0),0,atol=1e-10)
    A=.5*np.sum(np.abs(d),axis=0)
    I=np.sum(np.divide(d*d,p,out=np.zeros_like(p),where=p>0),axis=0)
    assert np.min(A)>=0 and np.max(A)<=1+1e-9 and np.min(I)>=0 and np.max(I)<=4+1e-9
    for q in (.2,.8):
        pp=((1-q)*a+q*b)/T
        assert np.allclose(.5*np.abs(pp-p).sum(0),abs(q-.5)*A,atol=1e-10)
    return np.clip(A,0,1),T,I
def layout_test():
    rng=np.random.default_rng(20261204);nodes,ww=leggauss(3);err=0.;cases=0
    for _ in range(64):
        r=np.exp(rng.uniform(-2,4,8));w=rng.random(len(r));w/=w.sum();H=float(rng.uniform(5,80))
        for pos in LAYOUTS.values():
            A,T,I=layout(r,w,[H],pos);a=[];b=[]
            for x in pos:
                for lo,hi,dst in [(0.,H/2,a),(H/2,H,b)]:
                    v=0.
                    for rad,wt in zip(r,w):
                        l=max(lo,x*H-rad);u=min(hi,x*H+rad)
                        if u>l:
                            z=(l+u)/2+(u-l)/2*nodes
                            v+=wt*(u-l)/2*np.dot(ww,np.maximum(0,rad**2-(z-x*H)**2))/(hi-lo)/len(pos)
                    dst.append(v)
            a=np.asarray(a);b=np.asarray(b);tt=a.sum();pp=(a+b)/(2*tt);dd=(b-a)/tt
            e=max(abs(T[0]-tt),abs(A[0]-.5*abs(dd).sum()),abs(I[0]-np.sum(np.divide(dd*dd,pp,out=np.zeros_like(pp),where=pp>0))))
            err=max(err,e);assert e<1e-8
            if len(pos)==2:assert abs(I[0]-4*A[0]**2)<1e-10
            if pos==LAYOUTS["base2"]:
                av,tv=operator(r,w,[H]);assert np.allclose(av,A,atol=1e-10) and np.allclose(tv/2,T,atol=1e-8)
            cases+=1
    return {"quadrature_cases":cases,"max_abs_error":err}
def main():
    o={"status":"START","limits":["idealized fixed total effort and symmetric geometry","synthetic TV tolerance not confidence interval","hypothetical PF variation","no real detector calibration"]}
    try:
        o["selftest"]={"box":selftest(),"layout":layout_test()}
        prev=artifact(15806674751,"09325f067859a95756dcbbc0cdc054dfd682002d29a72846751b06672392ff8a")
        old=json.loads(prev.read("aviator_mixture_operator.json"));assert old["status"]=="COMPLETE_CONDITIONAL_MIXTURE_OPERATOR"
        raw=prev.read("aviator_mixture_operator_96km.tif");assert hashlib.sha256(raw).hexdigest()=="6b675c8950e30092811b90b682cae2201e3067bd6b3a349ca30471f8c9883978"
        prev2=artifact(15812489645,"55cfef963810603dae4ac14b088d2fdf1e6bf18e1de8dac568f35b5953a85b69")
        ambiguity=json.loads(prev2.read("vertical_observation_ambiguity.json"));assert ambiguity["status"]=="COMPLETE_CONDITIONAL_FD_AMBIGUITY"
        raw2=prev2.read("vertical_observation_ambiguity_96km.tif");assert hashlib.sha256(raw2).hexdigest()=="8bde76220c379dff927c7c7d08952b0145736904706684ca1aec46ca148d358c"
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
            cache={};ports=[];orig=np.zeros((len(ids),2))
            for i in range(len(ids)):
                m=present[:,i];key=np.packbits(m).tobytes()
                if key not in cache:
                    a1,a2=domains(z[roster[m]]);X=np.c_[a1,a2]/np.sqrt(2);P=prep(X)
                    b=boxcap(X,np.full(len(X),.5),P);cache[key]=(X,P,b)
                X,P,b=cache[key];ports.append((X,P));orig[i]=b
            assert np.all(orig[:,0]>0)
            assert np.allclose(orig[:,0],D2[name+"_unconstrained_lower"][ids],atol=1e-7) and np.allclose(orig[:,1],D2[name+"_unconstrained_upper"][ids],atol=1e-7)
            add("unconstrained_lower",orig[:,0]);add("unconstrained_upper",orig[:,1])
            co={"cells":len(ids),"species":len(roster),"unique_portfolios":len(cache),"scenarios":{}}
            o["cohorts"][name]=co
            for B in (40,60,80):
                obs={}
                for lname,pos in LAYOUTS.items():
                    obs[lname]=[np.zeros(present.shape) for _ in range(3)]
                for j,sid in enumerate(roster):
                    hit=present[j]
                    if not hit.any():continue
                    freq=pf[sid]*np.exp(delta);q=(freq>=10)&(freq<=110);ww=w0[q].copy()
                    assert ww.sum()>=.9-1e-12
                    r=reach(freq[q],B)
                    for lname,pos in LAYOUTS.items():
                        A,T0,I=layout(r,ww,H[hit],pos)
                        for arr,v in zip(obs[lname],[A,T0,I]):arr[j,hit]=v
                abase,tbase,ibase=obs["base2"];assert np.all(tbase[present]>0) and np.all(ibase[present]>0)
                oldkey=f"{name}_B{B}_rho1_"
                co["scenarios"][str(B)]={}
                baseline=None
                for lname,(aa,tt,ii) in obs.items():
                    data={k:np.zeros(len(ids)) for k in ["mean_A","mean_I","mean_kernel_ratio","mean_information_ratio","sum_information_ratio","width","full_ambiguity","hidden_lower","hidden_upper","hidden_ratio_lower","hidden_ratio_upper"]}
                    for i in range(len(ids)):
                        m=present[:,i];A=aa[m,i];T0=tt[m,i];I=ii[m,i];X,P=ports[i]
                        h=np.minimum(.5,np.divide(.05,A,out=np.full_like(A,.5),where=A>0));lo,hi=boxcap(X,h,P)
                        hi=max(lo,min(hi,orig[i,1]));maxwidth=max(maxwidth,hi-lo)
                        baseT=tbase[m,i];baseF=baseT*ibase[m,i]
                        assert np.all(baseF>0)
                        v=[A.mean(),I.mean(),np.mean(T0/baseT),np.mean(T0*I/baseF),np.sum(T0*I)/np.sum(baseF),2*h.mean(),np.mean(h>=.5-1e-12),lo,hi,lo/orig[i,1],min(1.,hi/orig[i,0])]
                        for k,x in zip(data,v):data[k][i]=x
                    if lname=="base2":
                        baseline={k:v.copy() for k,v in data.items()}
                        for k,sfx in [("mean_A","mean_A"),("width","e5_width_mean"),("full_ambiguity","e5_full_ambiguity_fraction"),("hidden_lower","e5_hidden_lower"),("hidden_upper","e5_hidden_upper")]:
                            e=float(np.max(abs(data[k]-D2[oldkey+sfx][ids])));replay=max(replay,e);checks+=len(ids);assert e<2e-6,(k,e)
                        assert np.allclose(data["mean_kernel_ratio"],1) and np.allclose(data["mean_information_ratio"],1)
                    assert baseline is not None
                    data["hidden_ratio_improvement_lower"]=baseline["hidden_ratio_lower"]-data["hidden_ratio_upper"]
                    data["hidden_ratio_improvement_upper"]=baseline["hidden_ratio_upper"]-data["hidden_ratio_lower"]
                    if lname=="base2":
                        data["hidden_ratio_improvement_lower"][:]=0.;data["hidden_ratio_improvement_upper"][:]=0.
                    co["scenarios"][str(B)][lname]={}
                    for k in ["all",*REGIONS]:
                        m=np.ones(len(ids),bool) if k=="all" else reg[ids]==k
                        if not m.any():continue
                        mask=np.zeros(N,bool);mask[ids[m]]=True;wt=weights(reg,block,mask)[ids[m]]
                        co["scenarios"][str(B)][lname][k]={"cells":int(m.sum()),"blocks":len(set(block[ids[m]])),"metrics":{v:{"cell_equal":quant(x[m]),"region_block_mean":float(wt@x[m])} for v,x in data.items()}}
                    if B==60:
                        for k in ("mean_A","mean_kernel_ratio","mean_information_ratio","sum_information_ratio","width","hidden_ratio_lower","hidden_ratio_upper","hidden_ratio_improvement_lower","hidden_ratio_improvement_upper"):add(f"B{B}_{lname}_{k}",data[k])
                    print("LAYOUT_SCENARIO",name,B,lname,json.dumps({k:co["scenarios"][str(B)][lname]["all"]["metrics"][k]["cell_equal"]["mean"] for k in data},allow_nan=False),flush=True)
        o["audit"]={"baseline_replay_checks":checks,"max_replay_error":replay,"max_hidden_interval_width":maxwidth}
        p=Path("vertical_detector_layout_96km.tif")
        with rasterio.open(p,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            ds.update_tags(interpretation="Hypothetical symmetric detector layouts, fixed total effort. Not calibrated survey performance.")
            for i,(k,v) in enumerate(bands.items(),1):ds.write(v,i);ds.set_band_description(i,k)
        with rasterio.open(p) as ds:
            for i,(k,v) in enumerate(bands.items(),1):assert ds.descriptions[i-1]==k and np.array_equal(ds.read(i),v)
        o["map"]={"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"bands":list(bands)}
        o["status"]="COMPLETE_CONDITIONAL_LAYOUT_COMPARISON";save(o)
        print("LAYOUT_RESULT",json.dumps({"selftest":o["selftest"],"audit":o["audit"],"support":{k:{a:b for a,b in v.items() if a!="scenarios"} for k,v in o["cohorts"].items()},"map":o["map"]},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240];save(o);raise
if __name__=="__main__":main()
