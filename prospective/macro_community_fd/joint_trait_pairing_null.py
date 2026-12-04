"""Conditional local cross-domain assignment diagnostic; fixed map and marginal traits."""
from pathlib import Path
from collections import Counter
import math,itertools,hashlib,json
import numpy as np,pandas as pd,rasterio
from pyproj import Transformer
from partial_id_vertical_fd import artifact,quant
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS
from macro_fd_v34_global_sensory_geography import source
from joint_vertical_capacity import domains,score,solve
OUT=Path("joint_trait_pairing_null.json")
NREP=199
SEED=20261204
M=8
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("PAIRING_NULL_STAGE",o["status"],flush=True)
def directions():
    t=np.arange(-M,M+1)/M
    a=np.array([np.insert(x,j,1.) for j in range(3) for x in itertools.product(t,repeat=2)])
    return a/np.linalg.norm(a,axis=1)[:,None]
NET=directions()
Q={}
def exact(x):
    n=len(x)
    if n not in Q:
        q=((np.arange(1,2**n-1)[:,None]>>np.arange(n))&1).astype(float);p=q.mean(1)
        Q[n]=q/(n*np.sqrt(p*(1-p)))[:,None]
    return float(np.max(np.sum((Q[n]@x)**2,axis=1)))
def bracket(x):
    if len(x)<=9:
        a=exact(x);return a,a
    n=len(x);p=np.arange(1,n)/n
    ids=np.argsort(NET@x.T,axis=1,kind="stable")
    c=np.cumsum(x[ids],axis=1)[:,:-1]/n
    lo=float(np.max(np.sum(c*c,axis=2)/(p*(1-p))))
    spectrum=float(np.linalg.eigvalsh(x.T@x/n)[-1])
    hi=max(lo,min(1.,spectrum,lo/(1-2/(4*M*M))+1e-12))
    assert hi-lo<=2/(4*M*M-2)+2e-12
    return lo,hi
def support(a,groups):
    choices=1;mobile=0
    for ix in groups:
        ct=Counter(a[ix].tolist())
        ways=math.factorial(len(ix))
        for n in ct.values():ways//=math.factorial(n)
        choices*=ways
        if ways>1:mobile+=len(ix)
    return choices,mobile/len(a)
def null(a,w,labels,obs,seed):
    x=np.c_[a,w]/np.sqrt(2)
    groups=[np.flatnonzero(labels==k) for k in sorted(set(labels))]
    ways,mobile=support(a[:,0],groups)
    o={"attainable_assignments":str(ways),"movable_fraction":mobile}
    if ways<20 or mobile<.2:o["status"]="SUPPORT_STOP";return o
    rng=np.random.default_rng(seed);seen=set();vals=[];cache={}
    for i in range(NREP):
        p=a[:,0].copy()
        for g in groups:p[g]=rng.permutation(p[g])
        key=p.tobytes();seen.add(key)
        if key not in cache:cache[key]=bracket(np.c_[p,w]/np.sqrt(2))
        vals.append(cache[key])
    o["distinct_sampled"]=len(seen)
    if len(seen)<20:o["status"]="SAMPLED_SUPPORT_STOP";return o
    z=np.array(vals);l,h=z.mean(0)
    o.update(status="SCORED",null_joint_mean_bounds=[float(l),float(h)],
             observed_minus_null_bounds=[float(obs[0]-h),float(obs[1]-l)],
             null_joint_midpoint_quantiles=np.quantile(z.mean(1),[.05,.5,.95]).tolist(),
             max_null_numerical_width=float(np.max(z[:,1]-z[:,0])))
    return o
def selftest():
    rng=np.random.default_rng(SEED);err=0.
    # Force the approximate path for an independent exhaustive check, even for small portfolios.
    for n in range(5,11):
        for _ in range(4):
            d=domains(rng.normal(size=(n,3)));x=np.c_[*d]/np.sqrt(2)
            p=np.arange(1,n)/n;ix=np.argsort(NET@x.T,axis=1)
            c=np.cumsum(x[ix],axis=1)[:,:-1]/n;lo=float(np.max(np.sum(c*c,axis=2)/(p*(1-p))))
            hi=min(1.,float(np.linalg.eigvalsh(x.T@x/n)[-1]),lo/(1-2/(4*M*M))+1e-12)
            e=exact(x);assert lo-1e-10<=e<=hi+1e-10
            err=max(err,hi-lo)
    assert support(np.array([1.,1.,2.,3.]),[np.arange(4)])[0]==12
    return {"cases":24,"max_test_width":err}
def avg(rows,k):
    rr=[r[k] for r in rows if r[k]["status"]=="SCORED"]
    if not rr:return {"scored":0}
    a=np.array([x["observed_minus_null_bounds"] for x in rr])
    return {"scored":len(rr),"mean_effect_bounds":a.mean(0).tolist(),
            "positive_certified":int((a[:,0]>0).sum()),"negative_certified":int((a[:,1]<0).sum()),
            "mean_mobility":float(np.mean([x["movable_fraction"] for x in rr]))}
def main():
    o={"status":"START","limits":["local conditional permutations, not a coherent global null","mapped potential assemblages, not observed altitude","descriptive blocks, no independent p-values"]}
    try:
        o["selftest"]=selftest()
        z=artifact(15788553115,"b72e4d3686956cd16de60270b6a56aaeb67facb6418830b5f4652d5ad8a45f4c")
        old=json.loads(z.read("joint_vertical_capacity.json"));assert old["status"]=="COMPLETE_CERTIFIED_POTENTIAL_ATLAS"
        raw=z.read("joint_vertical_capacity_96km.tif");assert hashlib.sha256(raw).hexdigest()=="5a5247d707065395c02b533cde17d021f06a14653b94cf85aef568bb60780210"
        at=artifact(15776319230,"a2f4121a330171947fb4f275933c25acedaf98f593ff607d21c05c79d9099a2e")
        atm=json.loads(at.read("acoustic_atmosphere_atlas.json"));assert len(atm["species"])==262
        a=source(o);w=wing(o);names,R,shape,crs,T=read_ranges(o);ix={n:i for i,n in enumerate(names)}
        joint=sorted(set(atm["species"])&set(w.index));assert len(joint)==147
        pf=a.loc[joint,"PF"].to_numpy(float);assert np.array_equal(pf,np.array([atm["species"][n]["PF_kHz"] for n in joint]))
        t=np.c_[np.log(pf),w.loc[joint,"AR"].to_numpy(float),np.log(w.loc[joint,"WL_N_m2"].to_numpy(float))]
        sd=t.std(0);assert np.allclose(sd,list(old["support"]["global_trait_SD"].values()),rtol=1e-12)
        t/=sd
        meta=pd.read_csv("phylacine/Data/Ranges/Spatial_metadata.csv");meta["name"]=meta["Binomial.1.2"].str.strip().str.casefold()
        fam=meta.set_index("name").loc[joint,"Family.1.2"].astype(str).to_numpy()
        gen=np.array([n.split("_")[0] for n in joint])
        J=R[[ix[n] for n in joint]];rich=J.sum(0);full=R.sum(0);N=R.shape[1]
        with rasterio.MemoryFile(raw) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            D={n:ds.read(i).ravel() for i,n in enumerate(ds.descriptions,1)}
            mask=D["joint_richness"]!=ds.nodata
        assert mask.sum()==6590 and np.array_equal(D["joint_richness"][mask],rich[mask]) and np.array_equal(D["mapped_richness"][mask],full[mask])
        assert np.allclose(D["joint_coverage"][mask],rich[mask]/full[mask],atol=1e-7,rtol=1e-6)
        rc=np.array(np.unravel_index(np.arange(N),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(N,"other",dtype="U24")
        for r,(l,h,b,top) in REGIONS.items():
            m=(lon>=l)&(lon<=h)&(lat>=b)&(lat<top);assert np.all(reg[m]=="other");reg[m]=r
        blocks={}
        for i in np.flatnonzero(mask):
            k=(str(reg[i]),int(rc[i,0]//5),int(rc[i,1]//5))
            rank=hashlib.sha256(f"{SEED}:{int(i)}".encode()).hexdigest()
            if k not in blocks or rank<blocks[k][0]:blocks[k]=(rank,int(i))
        o["support"]={"mapped_cells":int(mask.sum()),"selected_region_blocks":len(blocks),"species":len(joint)}
        o["status"]="ROSTER_VERIFIED";save(o)
        rows=[];cache={}
        for idx,(key,(_,i)) in enumerate(sorted(blocks.items())):
            m=J[:,i];ck=np.packbits(m).tobytes()
            if ck not in cache:
                A,W=domains(t[m]);x=np.c_[A,W]/np.sqrt(2)
                lo,hi,q=solve(x)
                # Prior upper was additionally capped by separate marginal maxima.
                obs=[float(D["w50_joint_lower"][i])-2e-7,float(D["w50_joint_upper"][i])+2e-7]
                assert abs(lo-float(D["w50_joint_lower"][i]))<1e-6
                assert obs[0]<=hi+1e-8
                seed=int.from_bytes(hashlib.sha256(ck).digest()[:8],"little")
                cache[ck]={k:null(A,W,l,obs,seed) for k,l in [("unrestricted",np.zeros(len(A),int)),("family",fam[m]),("genus",gen[m])]}
            rows.append({"cell":i,"region":key[0],"block":[key[1],key[2]],"richness":int(rich[i]),
                         "observed_cost_bounds":[float(D["w50_cost_lower"][i]),float(D["w50_cost_upper"][i])],**cache[ck]})
            if (idx+1)%50==0:
                print("PAIRING_NULL_PROGRESS",idx+1,len(blocks),len(cache),flush=True)
        o["support"]["unique_selected_assemblages"]=len(cache);o["rows"]=rows
        o["regions"]={}
        keys=("unrestricted","family","genus")
        for reg0 in ["all",*REGIONS,"other"]:
            rr=[r for r in rows if reg0=="all" or r["region"]==reg0]
            common=[r for r in rr if all(r[k]["status"]=="SCORED" for k in keys)]
            d={"selected":len(rr),"nulls":{k:avg(rr,k) for k in keys},"common_support":{k:avg(common,k) for k in keys},"richness_strata":{}}
            for l,h in [(5,10),(10,20),(20,10000)]:
                r0=[r for r in rr if l<=r["richness"]<h]
                d["richness_strata"][f"{l}_{h}"]={"selected":len(r0),"nulls":{k:avg(r0,k) for k in keys}}
            o["regions"][reg0]=d
        o["status"]="COMPLETE_LOCAL_NULL_DIAGNOSTIC";save(o)
        print("PAIRING_NULL_RESULT",json.dumps({k:o[k] for k in ("selftest","support","regions")},allow_nan=False),flush=True)
    except Exception as ex:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(ex).__name__+": "+str(ex)[:220];save(o);raise
if __name__=="__main__":main()
