"""Certified simultaneous vertical trait partition capacity on frozen matched range atlas."""
from pathlib import Path
import itertools, json, hashlib
import numpy as np,pandas as pd,rasterio
from scipy.optimize import linprog
from pyproj import Transformer
from partial_id_vertical_fd import artifact,cap,quant
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
OUT=Path("joint_vertical_capacity.json")
M=16
WEIGHTS=(.5,1/3,2/3)
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("JOINT_CAP_STAGE",o["status"],flush=True)
def net(d):
    t=np.arange(-M,M+1,dtype=float)/M
    z=[]
    for axis in range(d):
        for x in itertools.product(t,repeat=d-1):
            v=np.insert(np.asarray(x),axis,1.)
            z.append(v/np.linalg.norm(v))
    return np.unique(np.round(z,15),axis=0)
NET={d:net(d) for d in (2,3)}
def score(x,q):
    q=np.asarray(q,float);p=q.mean()
    if p<=0 or p>=1:return 0.
    c=q@x/len(q)
    return float(c@c/(p*(1-p)))
def exhaust(x):
    n=len(x);best=0.
    for q in itertools.product((0.,1.),repeat=n):
        best=max(best,score(x,q))
    return best
def solve(x):
    """x centered, mean squared norm 1. Return certified interval and one actual witness."""
    n,d=x.shape
    assert n>=2 and d in (1,2,3)
    assert np.max(np.abs(x.mean(0)))<1e-10 and abs(np.mean(np.sum(x*x,1))-1)<1e-10
    p=np.arange(1,n,dtype=float)/n;den=p*(1-p)
    dirs=np.ones((1,1)) if d==1 else NET[d]
    lower=-1.;bestq=None
    for k in range(0,len(dirs),256):
        order=np.argsort(dirs[k:k+256]@x.T,axis=1,kind="stable")
        s=np.cumsum(x[order],axis=1)[:,:-1]/n
        values=np.sum(s*s,axis=2)/den
        i,j=np.unravel_index(np.argmax(values),values.shape);v=float(values[i,j])
        if v>lower:
            lower=v;bestq=np.zeros(n);bestq[order[i,:j+1]]=1.
    assert bestq is not None and abs(score(x,bestq)-lower)<1e-10
    spectrum=float(np.linalg.eigvalsh(x.T@x/n)[-1])
    loss=(d-1)/(4*M*M)
    upper=max(lower,min(1.,spectrum,lower/(1-loss)+1e-12))
    assert lower>=-1e-12 and upper-lower<=loss/(1-loss)+2e-12
    return float(lower),float(upper),bestq
def domains(z):
    z=np.asarray(z,float);x=z-z.mean(0)
    v0=float(np.mean(x[:,0]**2));v1=float(np.mean(np.sum(x[:,1:]**2,1)))
    if min(v0,v1)<=1e-15:return None
    return x[:,:1]/np.sqrt(v0),x[:,1:]/np.sqrt(v1)
def evaluate(z,excheck=False):
    a=domains(z)
    if a is None:return None
    A,W=a;n=len(A);al,au,qa=solve(A);wl,wu,qw=solve(W)
    assert abs(al-au)<1e-10
    assert abs(al-cap(z[:,0])[2])<1e-10
    res={"acoustic_cap":al,"wing_lower":wl,"wing_upper":wu,
         "wing_at_acoustic_witness":score(W,qa),"acoustic_at_wing_witness":score(A,qw)}
    errs=[]
    for w in WEIGHTS:
        X=np.c_[np.sqrt(w)*A,np.sqrt(1-w)*W]
        lo,hi,q=solve(X);sl=w*al+(1-w)*wl;su=w*au+(1-w)*wu
        hi=max(lo,min(hi,su));ca=score(A,q);cw=score(W,q)
        assert abs(lo-(w*ca+(1-w)*cw))<1e-10 and lo<=su+1e-10
        dl=max(0.,sl-hi);du=max(0.,su-lo)
        assert dl<=du+1e-10
        tag="w50" if w==.5 else ("w33" if w<.5 else "w67")
        res.update({tag+"_joint_lower":lo,tag+"_joint_upper":hi,tag+"_cost_lower":dl,tag+"_cost_upper":du,
                    tag+"_witness_acoustic":ca,tag+"_witness_wing":cw})
        if excheck:
            exact=exhaust(X);ew=exhaust(W);ea=exhaust(A)
            assert al-1e-10<=ea<=au+1e-10 and wl-1e-10<=ew<=wu+1e-10 and lo-1e-10<=exact<=hi+1e-10
            errs.append(max(exact-lo,hi-exact,ew-wl,wu-ew))
    return res,errs
def selftest():
    rng=np.random.default_rng(20261204);n=0;err=0.
    for k in range(3,10):
        for z in [rng.normal(size=(k,3)),np.repeat(np.arange(k)[:,None],3,axis=1),rng.integers(0,4,size=(k,3)).astype(float)]:
            r=evaluate(z,True)
            if r is None:continue
            v,e=r;err=max(err,max(e));n+=1
            if np.linalg.matrix_rank(z-z.mean(0))==1:
                # Exact cost is zero for collinear domains; the *certified interval*
                # may retain nonzero width from the direction-net approximation.
                A,W=domains(z)
                exact_cost=.5*(exhaust(A)+exhaust(W))-exhaust(np.c_[A,W]/np.sqrt(2))
                assert abs(exact_cost)<1e-10
                assert v["w50_cost_lower"]-1e-10<=exact_cost<=v["w50_cost_upper"]+1e-10
                err_bound=.5*(1/(4*M*M-1))+2/(4*M*M-2)+1e-10
                assert v["w50_cost_upper"]<=err_bound
    # One domain is constant: correctly not estimable.
    assert evaluate(np.c_[np.ones(5),rng.normal(size=(5,2))]) is None
    return {"synthetic_exhaustive_cases":n,"max_distance_from_exact_to_interval_endpoint":err}
def local(prior,traits,o):
    rows=prior["local"]["64_0"]["rows"]
    fs={}
    for f in sorted({r["forest"] for r in rows}):
        allr=[r for r in rows if r["forest"]==f]
        rr=[r for r in allr if r["species"] in traits.index]
        g={"acoustic_panels":len(allr),"joint_taxa":len(rr),"incompatible_joint_taxa":sum(r["bounds"] is None for r in rr)}
        fs[f]=g
        if len(rr)<3:g["status"]="INSUFFICIENT_JOINT_TAXA";continue
        z=traits.loc[[r["species"] for r in rr]].to_numpy(float);out=evaluate(z)
        if out is None:g["status"]="DEGENERATE_DOMAIN";continue
        A,W=domains(z);X=np.c_[A,W]/np.sqrt(2)
        iv=np.array([r["bounds"] if r["bounds"] is not None else [0.,1.] for r in rr])
        maxval=max(score(X,q) for q in itertools.product(*iv.tolist()))
        zero=linprog(np.zeros(len(rr)),A_eq=X.T,b_eq=np.zeros(3),bounds=[tuple(v) for v in iv],method="highs")
        v,_=out
        g.update(status="OUTER_RELAXATION" if g["incompatible_joint_taxa"] else "EXACT_BOX_CLOSURE",
            zero_partition_feasible=bool(zero.success),conditional_joint_cap=float(maxval),
            unconstrained_joint_lower=v["w50_joint_lower"],unconstrained_joint_upper=v["w50_joint_upper"],
            cap_reduction_lower=max(0.,v["w50_joint_lower"]-maxval),cap_reduction_upper=max(0.,v["w50_joint_upper"]-maxval))
        assert maxval<=v["w50_joint_upper"]+1e-9
    o["local"]=fs
def blockmean(x,m,rc):
    ids=np.flatnonzero(m&np.isfinite(x))
    if not len(ids):return None
    _,inv=np.unique(rc[ids]//5,axis=0,return_inverse=True)
    vals=np.bincount(inv,weights=x[ids])/np.bincount(inv)
    return {"blocks":len(vals),"mean":float(vals.mean())}
def main():
    o={"status":"START","stage":"joint vertical trait partition capacity",
       "limits":["potential expert-range assemblages only","not actual height or ecological fit","equal species/domain weights","non-independent cells","certified optimization intervals not statistical uncertainty","no actual local detection calibration"]}
    try:
        o["selftest"]=selftest()
        prev=artifact(15787546793,"4d1fd1947751da6f97078e12b686f89c0e5bc3691b0483b1fbf5e5631aec9b8c")
        prior=json.loads(prev.read("partial_id_vertical_fd.json"));assert prior["status"]=="COMPLETE_PARTIAL_ID_ATLAS"
        raw=prev.read("partial_id_vertical_fd_96km.tif");assert hashlib.sha256(raw).hexdigest()=="c18ca7f8f94d33c05fe9b2b793f714b13d6701868ea6ad02f1b2d5b6b89c2d6d"
        at=artifact(15776319230,"a2f4121a330171947fb4f275933c25acedaf98f593ff607d21c05c79d9099a2e")
        atm=json.loads(at.read("acoustic_atmosphere_atlas.json"));assert len(atm["species"])==262
        a=source(o);w=wing(o);names,R,shape,crs,T=read_ranges(o);ix={n:i for i,n in enumerate(names)}
        assert set(atm["species"])<=set(a.index)&set(names)
        joint=sorted(set(atm["species"])&set(w.index));assert len(joint)==147
        pf=a.loc[joint,"PF"].to_numpy(float)
        assert np.array_equal(pf,np.array([atm["species"][n]["PF_kHz"] for n in joint],float))
        rawtraits=np.c_[np.log(pf),w.loc[joint,"AR"].to_numpy(float),np.log(w.loc[joint,"WL_N_m2"].to_numpy(float))]
        sd=rawtraits.std(0);assert np.all(sd>0)
        z=rawtraits/sd
        traits=pd.DataFrame(z,index=joint,columns=["logPF","AR","logWL"])
        local(prior,traits,o)
        o["status"]="LOCAL_COMPLETE";save(o)
        J=R[[ix[n] for n in joint]];rich=J.sum(0);full=R.sum(0);N=R.shape[1]
        cov=np.divide(rich,full,out=np.zeros(N,float),where=full>0)
        with rasterio.MemoryFile(raw) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            D={n:ds.read(i).ravel() for i,n in enumerate(ds.descriptions,1)}
            nodata=ds.nodata
        mask=D["joint_richness"]!=nodata;ids=np.flatnonzero(mask)
        assert len(ids)==6590 and np.array_equal(D["joint_richness"][mask],rich[mask]) and np.array_equal(D["mapped_richness"][mask],full[mask])
        assert np.allclose(D["joint_coverage"][mask],cov[mask],atol=1e-7,rtol=1e-6)
        assert np.all(rich[mask]>=5) and np.all(cov[mask]>=.2)
        groups={}
        for i in ids:groups.setdefault(np.packbits(J[:,i]).tobytes(),[]).append(int(i))
        fields={};maxerr=0.;ncheck=0;maxex=0.;degenerate=0;errors=[]
        for key,ii in groups.items():
            m=J[:,ii[0]];zz=z[m]
            assert np.all(J[:,ii]==m[:,None])
            for col,tag in enumerate(["joint_logPF","joint_AR","joint_logWL"]):
                old=D[tag+"_fraction_cap"][ii]
                v,_,c=cap(rawtraits[m,col])
                if v>1e-15:
                    er=float(np.max(np.abs(old-c)));assert er<1e-6;maxerr=max(maxerr,er)
                else:assert np.all(old==nodata)
            doex=len(zz)<=9
            r=evaluate(zz,doex)
            if r is None:degenerate+=len(ii);continue
            vals,err=r
            if doex:ncheck+=1;maxex=max(maxex,max(err))
            for k,v in vals.items():
                if k not in fields:fields[k]=np.full(N,np.nan)
                fields[k][ii]=v
        valid=mask&np.isfinite(fields["w50_joint_lower"])
        assert valid.sum()==len(ids)-degenerate
        o["support"]={"joint_species":147,"prior_cells":len(ids),"scored_cells":int(valid.sum()),"unique_assemblages":len(groups),"degenerate_cells":degenerate,
                      "small_assemblage_exhaustive_checks":ncheck,"max_exhaustive_endpoint_gap":maxex,"max_prior_univariate_cap_replay_error":maxerr,
                      "global_trait_SD":dict(zip(["logPF","AR","logWL"],sd.tolist()))}
        o["numerical"]={tag:{"max_joint_interval_width":float(np.nanmax(fields[tag+"_joint_upper"]-fields[tag+"_joint_lower"])),
                             "max_cost_interval_width":float(np.nanmax(fields[tag+"_cost_upper"]-fields[tag+"_cost_lower"]))}
                        for tag in ("w50","w33","w67")}
        rc=np.array(np.unravel_index(np.arange(N),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        regs={"all":np.ones(N,bool)}
        for r,(l,h,b,t) in REGIONS.items():regs[r]=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t)
        o["regions"]={}
        for r,m in regs.items():
            u=valid&m
            row={"cells":int(u.sum()),"richness":quant(rich[u]),"coverage":quant(cov[u]),"metrics":{k:quant(v[u]) for k,v in fields.items()},
                 "block_equal_primary":{k:blockmean(fields[k],u,rc) for k in ["acoustic_cap","wing_lower","w50_joint_lower","w50_joint_upper","w50_cost_lower","w50_cost_upper"]},
                 "cost_lower_at_least_5pp_fraction":float(np.mean(fields["w50_cost_lower"][u]>=.05)) if u.any() else None,
                 "cost_lower_at_least_10pp_fraction":float(np.mean(fields["w50_cost_lower"][u]>=.10)) if u.any() else None,
                 "richness_strata":{}}
            for l,h in [(5,10),(10,20),(20,40),(40,10000)]:
                q=u&(rich>=l)&(rich<h);n=int(q.sum())
                row["richness_strata"][str(l)+"_"+str(h)]={"cells":n,"mean_joint_bounds":[float(fields["w50_joint_lower"][q].mean()),float(fields["w50_joint_upper"][q].mean())] if n>=20 else None,"mean_cost_bounds":[float(fields["w50_cost_lower"][q].mean()),float(fields["w50_cost_upper"][q].mean())] if n>=20 else None}
            o["regions"][r]=row
        bands={"mapped_richness":full.astype(float),"joint_richness":rich.astype(float),"joint_coverage":cov,
               "actual_partition_lower":np.zeros(N),**fields}
        path=Path("joint_vertical_capacity_96km.tif")
        with rasterio.open(path,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            ds.update_tags(interpretation="Potential joint two-layer trait partition capacity, not observed altitude or SDM. Numerical brackets, no statistical CI.")
            for i,(k,v) in enumerate(bands.items(),1):
                m=mask if i<=3 else valid
                ds.write(np.where(m&np.isfinite(v),v,-9999.).astype("float32").reshape(shape),i);ds.set_band_description(i,k)
        with rasterio.open(path) as ds:
            for i,(k,v) in enumerate(bands.items(),1):
                m=mask if i<=3 else valid
                assert ds.descriptions[i-1]==k and np.array_equal(ds.read(i).ravel(),np.where(m&np.isfinite(v),v,-9999.).astype("float32"))
        o["map"]={"bands":list(bands),"bytes":path.stat().st_size,"sha256":hashlib.sha256(path.read_bytes()).hexdigest()}
        o["status"]="COMPLETE_CERTIFIED_POTENTIAL_ATLAS";save(o)
        print("JOINT_CAP_RESULT",json.dumps({k:o[k] for k in ("selftest","support","numerical","regions","local","map")},allow_nan=False),flush=True)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(ex).__name__+": "+str(ex)[:220];save(o);raise
if __name__=="__main__":main()
