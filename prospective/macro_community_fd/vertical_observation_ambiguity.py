"""Observation-conditioned FD ambiguity on the frozen frequency-mixture atlas."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,rasterio
from pyproj import Transformer
from aviator_acoustic_variation import load,weight,reach
from aviator_mixture_operator import operator
from partial_id_vertical_fd import artifact,quant
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v5_structure import weights
from joint_vertical_capacity import domains,score
OUT=Path("vertical_observation_ambiguity.json")
M=8
t=np.arange(-M,M+1)/M
NET=np.array([np.insert(x,j,1.) for j in range(3) for x in itertools.product(t,repeat=2)])
NET/=np.linalg.norm(NET,axis=1)[:,None]
ANG=2/(4*M*M)
EPS=(.02,.05,.1)
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("AMBIGUITY_STAGE",o["status"],flush=True)
def vals(X,Q):
    p=Q.mean(axis=-1);c=Q@X/len(X);s=np.sum(c*c,axis=-1)
    return np.divide(s,p*(1-p),out=np.zeros_like(s),where=(p>1e-14)&(p<1-1e-14))
def prep(X,force_net=False):
    n=len(X)
    if n<=9 and not force_net:
        return ("exact",((np.arange(2**n,dtype=np.int64)[:,None]>>np.arange(n))&1).astype(float))
    return ("net",np.argsort(NET@X.T,axis=1,kind="stable"))
def boxcap(X,h,P):
    n=len(X);h=np.asarray(h,float);assert h.shape==(n,) and np.all((h>=0)&(h<=.5))
    l=.5-h;w=2*h;mode,b=P
    if mode=="exact":
        Q=l+w*b;v=vals(X,Q);i=np.argmax(v);lo=float(v[i]);q=Q[i];hi=lo
    else:
        p=np.c_[np.zeros(len(b)),np.cumsum(w[b],axis=1)]/n+l.mean()
        c=np.concatenate([np.zeros((len(b),1,3)),np.cumsum(w[b][...,None]*X[b],axis=1)/n],axis=1)+l@X/n
        vv=np.sum(c*c,axis=2);v=np.divide(vv,p*(1-p),out=np.zeros_like(vv),where=(p>1e-14)&(p<1-1e-14))
        i,j=np.unravel_index(np.argmax(v),v.shape);q=l.copy();q[b[i,:j]]+=w[b[i,:j]]
        lo=float(vals(X,q));assert abs(lo-v[i,j])<1e-9
        spectral=float(np.linalg.eigvalsh(X.T@X/n)[-1])
        hi=max(lo,min(1.,spectral,lo/(1-ANG)+1e-11))
    assert abs(score(X,q)-lo)<1e-9 and abs(score(X,1-q)-lo)<1e-9
    assert 0<=lo<=hi<=1+1e-9
    return lo,hi
def selftest():
    rng=np.random.default_rng(20261204);count=0;gap=0.;miss=0.
    for n in range(3,12):
        Q=((np.arange(2**n)[:,None]>>np.arange(n))&1).astype(float)
        for _ in range(12):
            A,W=domains(rng.normal(size=(n,3)));X=np.c_[A,W]/np.sqrt(2)
            h=np.minimum(.5,rng.uniform(.001,.7,n))
            e=float(vals(X,.5-h+2*h*Q).max())
            l,u=boxcap(X,h,prep(X,True))
            assert l-1e-10<=e<=u+1e-10
            gap=max(gap,u-l);miss=max(miss,e-l);count+=1
    return {"exhaustive_net_checks":count,"max_certificate_width":gap,"max_exact_minus_witness":miss}
def main():
    o={"status":"START","limits":["synthetic near-neutral observed shares, not real data or confidence intervals","ideal symmetric geometry; no measured detection rates","single-species PF shape extrapolation hypothetical","equal species and domain weights"]}
    try:
        o["selftest"]=selftest()
        prev=artifact(15806674751,"09325f067859a95756dcbbc0cdc054dfd682002d29a72846751b06672392ff8a")
        old=json.loads(prev.read("aviator_mixture_operator.json"));assert old["status"]=="COMPLETE_CONDITIONAL_MIXTURE_OPERATOR"
        raw=prev.read("aviator_mixture_operator_96km.tif");assert hashlib.sha256(raw).hexdigest()=="6b675c8950e30092811b90b682cae2201e3067bd6b3a349ca30471f8c9883978"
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
            add("unconstrained_lower",orig[:,0]);add("unconstrained_upper",orig[:,1])
            co={"cells":len(ids),"species":len(roster),"unique_portfolios":len(cache),"scenarios":{}}
            o["cohorts"][name]=co
            for B in (40,60,80):
                for rho in (0.,1.):
                    aa=np.zeros(present.shape);kernel=np.zeros(present.shape)
                    for j,sid in enumerate(roster):
                        hit=present[j]
                        if not hit.any():continue
                        freq=pf[sid]*np.exp(rho*delta);q=(freq>=10)&(freq<=110);ww=w0[q].copy();assert ww.sum()>=.9-1e-12
                        r=reach(freq[q],B);aa[j,hit],tt=operator(r,ww,H[hit])
                        _,tf=operator(reach([pf[sid]],B),[1.],H[hit]);kernel[j,hit]=tt/tf
                    key=f"B{B}_rho{rho:g}";prior=f"{name}_B{B}_rho1_"+("fixed_A" if rho==0 else "mixture_A")
                    meanA=aa.sum(0)/n;er=float(np.max(abs(meanA-D[prior][ids])));replay=max(replay,er);assert er<2e-6;checks+=len(ids)
                    if rho==1:
                        er=float(np.max(abs(kernel.sum(0)/n-D[f"{name}_B{B}_rho1_kernel_ratio"][ids])));replay=max(replay,er);assert er<2e-6;checks+=len(ids)
                    data={k:np.zeros(len(ids)) for k in ["mean_A","minimum_A","median_A","fraction_A_below_half","spurious_max","spurious_common_q80"]}
                    for e in EPS:
                        p=f"e{int(100*e)}"
                        for x in ["width_mean","full_ambiguity_fraction","hidden_lower","hidden_upper","hidden_ratio_lower","hidden_ratio_upper"]:data[p+"_"+x]=np.zeros(len(ids))
                    for i in range(len(ids)):
                        A=aa[present[:,i],i];X,P=ports[i]
                        data["mean_A"][i]=A.mean();data["minimum_A"][i]=A.min();data["median_A"][i]=np.median(A);data["fraction_A_below_half"][i]=np.mean(A<.5)
                        sp=score(X,.5+.5*A);sp8=score(X,.5+.3*A)
                        assert 0<=sp8<=sp+1e-9 and sp<=orig[i,1]+1e-9
                        data["spurious_max"][i]=sp;data["spurious_common_q80"][i]=sp8;last=0.
                        for e in EPS:
                            h=np.minimum(.5,np.divide(e,A,out=np.full_like(A,.5),where=A>0))
                            lo,hi=boxcap(X,h,P);assert lo>=last-1e-9 and lo<=orig[i,1]+1e-9;last=lo
                            hi=max(lo,min(hi,orig[i,1]));maxwidth=max(maxwidth,hi-lo)
                            p=f"e{int(100*e)}"
                            for x,v in zip(["width_mean","full_ambiguity_fraction","hidden_lower","hidden_upper","hidden_ratio_lower","hidden_ratio_upper"],[float(2*h.mean()),float(np.mean(h>=.5-1e-12)),lo,hi,lo/orig[i,1],min(1.,hi/orig[i,0])]):data[p+"_"+x][i]=v
                    co["scenarios"][key]={}
                    for k in ["all",*REGIONS]:
                        q=np.ones(len(ids),bool) if k=="all" else reg[ids]==k
                        if not q.any():continue
                        mask=np.zeros(N,bool);mask[ids[q]]=True;wt=weights(reg,block,mask)[ids[q]]
                        co["scenarios"][key][k]={"cells":int(q.sum()),"blocks":len(set(block[ids[q]])),"metrics":{v:{"cell_equal":quant(x[q]),"region_block_mean":float(wt@x[q])} for v,x in data.items()}}
                    for k in ["mean_A","minimum_A","fraction_A_below_half","spurious_max","spurious_common_q80","e5_width_mean","e5_full_ambiguity_fraction","e5_hidden_lower","e5_hidden_upper","e5_hidden_ratio_lower","e5_hidden_ratio_upper"]:add(key+"_"+k,data[k])
                    print("AMBIGUITY_SCENARIO",name,key,json.dumps({k:co["scenarios"][key]["all"]["metrics"][k] for k in ("mean_A","spurious_max","e5_width_mean","e5_full_ambiguity_fraction","e5_hidden_lower","e5_hidden_upper","e5_hidden_ratio_lower","e5_hidden_ratio_upper")},allow_nan=False),flush=True)
        o["audit"]={"prior_raster_checks":checks,"max_replay_error":replay,"max_hidden_interval_width":maxwidth}
        p=Path("vertical_observation_ambiguity_96km.tif")
        with rasterio.open(p,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            ds.update_tags(interpretation="Synthetic neutral detected shares; conditional FD bounds, NOT measured altitude or ecological prediction")
            for i,(k,v) in enumerate(bands.items(),1):ds.write(v,i);ds.set_band_description(i,k)
        with rasterio.open(p) as ds:
            for i,(k,v) in enumerate(bands.items(),1):assert ds.descriptions[i-1]==k and np.array_equal(ds.read(i),v)
        o["map"]={"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"bands":list(bands)}
        o["status"]="COMPLETE_CONDITIONAL_FD_AMBIGUITY";save(o)
        print("AMBIGUITY_RESULT",json.dumps({"selftest":o["selftest"],"audit":o["audit"],"support":{k:{a:b for a,b in v.items() if a!="scenarios"} for k,v in o["cohorts"].items()},"map":o["map"]},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240];save(o);raise
if __name__=="__main__":main()
