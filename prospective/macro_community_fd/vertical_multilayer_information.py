"""Multi-layer conditional observation rank and central-vs-outer FD ambiguity."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np,rasterio
from scipy.linalg import helmert
from scipy.optimize import linprog
from pyproj import Transformer
from aviator_acoustic_variation import load,weight,reach
from aviator_mixture_operator import primitive
from partial_id_vertical_fd import artifact,quant
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v5_structure import weights
from joint_vertical_capacity import domains,score
from vertical_observation_ambiguity import prep,boxcap,NET,ANG,vals
OUT=Path("vertical_multilayer_information.json")
LAYOUTS={"base2":(.2,.8),"verywide2":(.05,.95),"centers3":(1/6,.5,5/6),"wide3":(.05,.5,.95),"spread4":(.05,.35,.65,.95),"centers4":(.125,.375,.625,.875)}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("MULTILAYER_STAGE",o["status"],flush=True)
def kernel(r,w,H,pos,m):
    H=np.asarray(H,float);pos=np.asarray(pos,float);edges=np.linspace(0.,1.,m+1)
    assert np.all(H>0) and np.allclose(pos,1-pos[::-1])
    K=np.array([[(primitive(r,w,(u-x)*H)-primitive(r,w,(l-x)*H))/(H/m*len(pos)) for l,u in zip(edges[:-1],edges[1:])] for x in pos]).transpose(2,0,1)
    assert np.min(K)>=-1e-8
    K=np.maximum(K,0)
    assert np.allclose(K,K[:,::-1,::-1],rtol=1e-9,atol=1e-8)
    K=(K+K[:,::-1,::-1])/2
    return K
def information(K):
    n,J,m=K.shape;q0=np.ones(m)/m
    U=helmert(m,full=False).T
    assert np.allclose(U.T@U,np.eye(m-1)) and np.allclose(U.sum(0),0)
    T=K.sum(1);total=T@q0;P=K@q0/total[:,None]
    d=(K-P[:,:,None]*T[:,None,:])@U/total[:,None,None]
    assert np.allclose(d.sum(1),0,atol=1e-10)
    E=np.divide(d,np.sqrt(P)[:,:,None],out=np.zeros_like(d),where=P[:,:,None]>0)
    F=E.transpose(0,2,1)@E;eig=np.linalg.eigvalsh(F)
    assert np.min(eig)>-1e-8
    eig=np.maximum(eig,0)
    rank=(eig>1e-10).sum(1);assert np.all(rank<=min(m-1,J-1))
    if J<m:eig[:,:m-J]=0.
    return eig,rank,total
def central(K,eps=.05):
    n,J,m=K.shape;c=np.zeros(m);c[1:-1]=1.
    C=c/c.sum();E=(1-c)/(m-c.sum());s0=c.mean()
    kc=K@C;ke=K@E;tc=kc.sum(1);te=ke.sum(1)
    valid=(tc>0)&(te>0)
    D=.5*np.sum(abs(np.divide(kc,tc[:,None],out=np.zeros_like(kc),where=tc[:,None]>0)-np.divide(ke,te[:,None],out=np.zeros_like(ke),where=te[:,None]>0)),axis=1)
    D=np.where(valid,D,0.)
    w=s0*tc/(s0*tc+(1-s0)*te)
    h=np.divide(eps,D,out=np.full_like(D,1.),where=D>1e-13)
    L=np.maximum(0,w-h);U=np.minimum(1,w+h)
    l=np.divide(L*te,(1-L)*tc+L*te,out=np.zeros_like(L),where=valid)
    u=np.divide(U*te,(1-U)*tc+U*te,out=np.ones_like(U),where=valid)
    assert np.all(l<=s0+1e-12) and np.all(u>=s0-1e-12)
    if J==2:assert np.max(D)<1e-12 and np.allclose(l,0) and np.allclose(u,1)
    return l,u,D
def prepare(X,force=False):
    n=len(X)
    if n<=9 and not force:return ("exact",((np.arange(2**n,dtype=np.int64)[:,None]>>np.arange(n))&1).astype(float))
    return ("net",np.argsort(np.r_[NET,-NET]@X.T,axis=1,kind="stable"))
def general_box(X,l,u,P):
    l=np.asarray(l,float);u=np.asarray(u,float);n=len(l);w=u-l;mode,b=P
    assert np.all((l>=0)&(u<=1)&(l<=u))
    if mode=="exact":
        Q=l+w*b;v=vals(X,Q);i=np.argmax(v);lo=float(v[i]);q=Q[i];hi=lo
    else:
        p=l.mean()+np.c_[np.zeros(len(b)),np.cumsum(w[b],axis=1)]/n
        c=l@X/n+np.concatenate([np.zeros((len(b),1,3)),np.cumsum(w[b][...,None]*X[b],axis=1)/n],axis=1)
        vv=np.sum(c*c,axis=2);v=np.divide(vv,p*(1-p),out=np.zeros_like(vv),where=(p>1e-14)&(p<1-1e-14))
        i,j=np.unravel_index(np.argmax(v),v.shape);q=l.copy();q[b[i,:j]]+=w[b[i,:j]];lo=float(vals(X,q))
        assert abs(lo-v[i,j])<1e-9
        spectral=float(np.linalg.eigvalsh(X.T@X/n)[-1]);hi=max(lo,min(1.,spectral,lo/(1-ANG)+1e-11))
    assert abs(score(X,q)-lo)<1e-8 and np.all(q>=l-1e-12) and np.all(q<=u+1e-12)
    return lo,hi
def test():
    rng=np.random.default_rng(20261204);err=0.;nc=0;ne=0;miss=0.
    for m in (3,4):
        for pos in LAYOUTS.values():
            for _ in range(12):
                # Positive symmetric arbitrary matrices also test the algebra independently of sphere geometry.
                K=rng.uniform(.01,10,(len(pos),m));K=(K+K[::-1,::-1])/2
                l,u,D=central(K[None]);tc=K.sum(0);p=K.mean(1)/tc.mean();A=K-p[:,None]*tc
                G=np.array([A[np.array(bits,bool)].sum(0)-.05*tc for bits in itertools.product((0,1),repeat=len(pos))])
                c=np.zeros(m);c[1:-1]=1
                a=linprog(c,A_ub=G,b_ub=np.zeros(len(G)),A_eq=np.ones((1,m)),b_eq=[1.],bounds=(0,1),method="highs")
                b=linprog(-c,A_ub=G,b_ub=np.zeros(len(G)),A_eq=np.ones((1,m)),b_eq=[1.],bounds=(0,1),method="highs")
                assert a.success and b.success
                e=max(abs(a.fun-l[0]),abs(-b.fun-u[0]));err=max(err,e);assert e<1e-8
                information(K[None]);nc+=1
    for n in range(3,12):
        Q=((np.arange(2**n)[:,None]>>np.arange(n))&1).astype(float)
        for _ in range(12):
            A,W=domains(rng.normal(size=(n,3)));X=np.c_[A,W]/np.sqrt(2)
            l=rng.uniform(0,.4,n);u=rng.uniform(.4,1,n)
            e=float(vals(X,l+(u-l)*Q).max());a,b=general_box(X,l,u,prepare(X,True))
            assert a-1e-10<=e<=b+1e-10
            miss=max(miss,e-a);ne+=1
    return {"central_LP_cases":nc,"max_central_abs_error":err,"asymmetric_box_exhaustive_cases":ne,"max_exact_minus_witness":miss}
def main():
    o={"status":"START","limits":["conditional geometric rank and central-vs-outer partition only","synthetic TV tolerance not confidence interval","hypothetical PF variation","no real detector calibration"]}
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
                    b=boxcap(X,np.full(len(X),.5),P);cache[key]=(X,prepare(X),b)
                X,P,b=cache[key];ports.append((X,P));orig[i]=b
            assert np.all(orig[:,0]>0)
            assert np.allclose(orig[:,0],D2[name+"_unconstrained_lower"][ids],atol=1e-7) and np.allclose(orig[:,1],D2[name+"_unconstrained_upper"][ids],atol=1e-7)
            add("unconstrained_lower",orig[:,0]);add("unconstrained_upper",orig[:,1])
            co={"cells":len(ids),"species":len(roster),"unique_portfolios":len(cache),"scenarios":{}}
            o["cohorts"][name]=co
            for B in (40,60,80):
                co["scenarios"][str(B)]={}
                spectra={}
                for j,sid in enumerate(roster):
                    f=pf[sid]*np.exp(delta);q=(f>=10)&(f<=110);ww=w0[q].copy();assert ww.sum()>=.9-1e-12
                    spectra[j]=(reach(f[q],B),ww)
                for m in (3,4):
                    co["scenarios"][str(B)][str(m)]={}
                    obs={}
                    for lname,pos in LAYOUTS.items():
                        aa=[np.zeros(present.shape) for _ in range(7)]
                        for j in range(len(roster)):
                            hit=present[j]
                            if not hit.any():continue
                            K=kernel(*spectra[j],H[hit],pos,m)
                            e,rank,T0=information(K);l,u,Dce=central(K)
                            for a1,v in zip(aa,[l,u,Dce,e[:,0]/m,rank.astype(float),T0,T0*e[:,0]]):a1[j,hit]=v
                        obs[lname]=aa
                    denom=obs["spread4"][-1].sum(0)
                    for lname,(ll,uu,dd,ee,rr,tt,ii) in obs.items():
                        data={k:np.zeros(len(ids)) for k in ["central_width","central_full","central_contrast_TV","min_eigen_relative","full_rank_fraction","practical_rank_fraction","kernel","min_information","relative_min_information","hidden_ratio_lower","hidden_ratio_upper"]}
                        ratio_supported=denom>1e-15
                        for i in range(len(ids)):
                            mask=present[:,i];X,P=ports[i];l=ll[mask,i];u=uu[mask,i]
                            lo,hi=general_box(X,l,u,P);assert lo<=orig[i,1]+1e-9
                            hi=max(lo,min(hi,orig[i,1]));maxwidth=max(maxwidth,hi-lo)
                            v=[np.mean(u-l),np.mean(u-l>=1-1e-12),dd[mask,i].mean(),ee[mask,i].mean(),np.mean(rr[mask,i]==m-1),np.mean(ee[mask,i]>=.01),tt[mask,i].mean(),ii[mask,i].mean(),ii[mask,i].sum()/denom[i] if ratio_supported[i] else 0.,lo/orig[i,1],min(1.,hi/orig[i,0])]
                            for k,v0 in zip(data,v):data[k][i]=v0
                            if len(LAYOUTS[lname])==2:
                                assert data["central_width"][i]>1-1e-12 and data["full_rank_fraction"][i]==0
                                assert data["hidden_ratio_upper"][i]>=1-1e-8
                        data["relative_min_information_support"]=ratio_supported.astype(float)
                        co["scenarios"][str(B)][str(m)][lname]={}
                        for k in ["all",*REGIONS]:
                            q=np.ones(len(ids),bool) if k=="all" else reg[ids]==k
                            if not q.any():continue
                            mask=np.zeros(N,bool);mask[ids[q]]=True;wt=weights(reg,block,mask)[ids[q]]
                            metrics={v:{"cell_equal":quant(x[q]),"region_block_mean":float(wt@x[q])} for v,x in data.items() if v!="relative_min_information"}
                            q2=q&ratio_supported
                            if q2.any():
                                mk=np.zeros(N,bool);mk[ids[q2]]=True;w2=weights(reg,block,mk)[ids[q2]]
                                metrics["relative_min_information"]={"cell_equal":quant(data["relative_min_information"][q2]),"region_block_mean":float(w2@data["relative_min_information"][q2])}
                            co["scenarios"][str(B)][str(m)][lname][k]={"cells":int(q.sum()),"metrics":metrics}
                        if B==60:
                            for k in ["central_width","central_full","min_eigen_relative","full_rank_fraction","practical_rank_fraction","hidden_ratio_lower","hidden_ratio_upper"]:add(f"B{B}_m{m}_{lname}_{k}",data[k])
                        print("MULTILAYER_SCENARIO",name,B,m,lname,json.dumps({k:float(v.mean()) for k,v in data.items() if k!="relative_min_information"},allow_nan=False),flush=True)
        o["audit"]={"max_hidden_interval_width":maxwidth}
        p=Path("vertical_multilayer_information_96km.tif")
        with rasterio.open(p,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            ds.update_tags(interpretation="Hypothetical multilayer normalized-count information; central vs outer FD only; not calibrated vertical SDM")
            for i,(k,v) in enumerate(bands.items(),1):ds.write(v,i);ds.set_band_description(i,k)
        with rasterio.open(p) as ds:
            for i,(k,v) in enumerate(bands.items(),1):assert ds.descriptions[i-1]==k and np.array_equal(ds.read(i),v)
        o["map"]={"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"bands":list(bands)}
        o["status"]="COMPLETE_CONDITIONAL_MULTILAYER_INFORMATION";save(o)
        print("MULTILAYER_RESULT",json.dumps({"selftest":o["selftest"],"audit":o["audit"],"support":{k:{a:b for a,b in v.items() if a!="scenarios"} for k,v in o["cohorts"].items()},"map":o["map"]},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240];save(o);raise
if __name__=="__main__":main()
