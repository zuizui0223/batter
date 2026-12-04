"""Independent LP replay and geographic potential partition bounds."""
from pathlib import Path
import os,io,json,hashlib,zipfile,itertools,base64
import numpy as np,pandas as pd,requests,rasterio
from pyproj import Transformer
from scipy.optimize import linprog,brentq,minimize_scalar
from scipy.spatial import ConvexHull
from numpy.polynomial.legendre import leggauss
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v4_global_ranges import read_ranges,wing,REGIONS,blob
OUT=Path("partial_id_vertical_fd.json")
repo="zuizui0223/batter"
api="https://api.github.com/repos/"+repo
headers=lambda:{"Authorization":"Bearer "+os.environ["GH_TOKEN"],"Accept":"application/vnd.github+json"}
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("PARTIAL_ID_STAGE",o["status"],flush=True)
def pinned(ref,path,sha):
    r=requests.get(api+"/contents/"+path,params={"ref":ref},headers=headers(),timeout=(20,90));r.raise_for_status()
    j=r.json();assert j["sha"]==sha and j["encoding"]=="base64"
    b=base64.b64decode(j["content"]);assert blob(b)==sha
    return b
def artifact(i,sha):
    r=requests.get(api+f"/actions/artifacts/{i}/zip",headers=headers(),timeout=(20,90));r.raise_for_status()
    b=r.content;assert len(b)<10*1024**2 and hashlib.sha256(b).hexdigest()==sha
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
    return z
def radius(f):
    T=293.15;q=T/293.15;h=10**(-6.8346*(273.16/T)**1.261+4.6151)*60
    fo=24+40400*h*(.02+h)/(.391+h)
    fn=q**(-.5)*(9+280*h*np.exp(-4.17*(q**(-1/3)-1)))
    f*=1000
    a=8.686*f*f*(1.84e-11*q**.5+q**(-2.5)*(.01275*np.exp(-2239.1/T)*fo/(fo*fo+f*f)+.1068*np.exp(-3352/T)*fn/(fn*fn+f*f)))
    return brentq(lambda r:20*np.log10(r/.1)+a*(r-.1)-60,.1,100.,xtol=1e-12)
nodes,weights=leggauss(3)
def kernel(d,f,bins):
    r=radius(f);H=d["H"];end=max(H,max(itertools.chain.from_iterable(d["z"])))+10
    edges=np.r_[np.linspace(0,H/2,bins//2+1),np.linspace(H/2,end,bins//2+1)[1:]]
    K=[]
    for hs,e in zip(d["z"],d["e"]):
        a=[]
        for l,u in zip(edges[:-1],edges[1:]):
            v=[]
            for h in hs:
                lo=max(l,h-r);hi=min(u,h+r)
                if hi<=lo:v.append(0.);continue
                z=(lo+hi)/2+(hi-lo)/2*nodes
                v.append((hi-lo)/2*np.dot(weights,np.maximum(0,r*r-(z-h)**2))/(u-l))
            a.append(e*np.mean(v))
        K.append(a)
    K=np.array(K);assert K.max()>0
    return K/K.max()
def bounds(K,n,tol):
    L,B=K.shape;c=K.sum(0);y=np.array(n)/sum(n);u=np.r_[np.zeros(B//2),np.ones(B//2)]
    eq=np.ones((1,B));b=np.ones(1);A=None;rhs=None
    if tol==0:
        eq=np.vstack([eq,(K-y[:,None]*c)[:-1]]);b=np.r_[b,np.zeros(L-1)]
    else:
        hi=np.minimum(1,y+tol);lo=np.maximum(0,y-tol)
        A=np.vstack([K-hi[:,None]*c,lo[:,None]*c-K]);rhs=np.zeros(2*L)
    def solve(obj):
        return linprog(obj,A_ub=A,b_ub=rhs,A_eq=eq,b_eq=b,bounds=(0,None),method="highs",options={"primal_feasibility_tolerance":1e-9,"dual_feasibility_tolerance":1e-9})
    test=solve(-c)
    if not test.success or -test.fun<1e-9:return None
    mn=solve(u);mx=solve(-u);assert mn.success and mx.success
    return [float(np.clip(mn.fun,0,1)),float(np.clip(-mx.fun,0,1))]
def cap(t):
    t=np.asarray(t,float);n=len(t);assert n>=2
    t=np.sort(t-t.mean());V=float(np.mean(t*t))
    if V<=1e-15:return V,0.,0.
    p=np.arange(1,n)/n;c=np.cumsum(t)[:-1]/n
    absolute=float(np.max(c*c/(p*(1-p))))
    assert absolute<=V+1e-10
    return V,absolute,min(1.,absolute/V)
def partition(t,iv):
    t=np.asarray(t,float);t-=t.mean();V=float(np.mean(t*t))
    if V<=1e-15:return None
    a=np.asarray(iv,float);n=len(a)
    P=np.array(list(itertools.product(*a.tolist())),float)
    xy=np.unique(np.round(np.c_[P.mean(1),P@t/n],14),axis=0)
    def B(x):
        p,c=x
        return float(np.clip(c*c/(p*(1-p)*V),0,1)) if 1e-12<p<1-1e-12 else 0.
    mx=max(map(B,xy));mn=min(map(B,xy))
    if xy[:,1].min()<=1e-12 and xy[:,1].max()>=-1e-12:mn=0.
    elif len(xy)>1:
        if np.linalg.matrix_rank(xy-xy.mean(0),tol=1e-11)==2:
            points=xy[ConvexHull(xy).vertices]
        else:
            k=np.argmax(np.ptp(xy,axis=0));points=xy[[np.argmin(xy[:,k]),np.argmax(xy[:,k])]]
        for x,z in zip(points,np.roll(points,-1,axis=0)):
            m=minimize_scalar(lambda v:B(x+v*(z-x)),bounds=(0,1),method="bounded",options={"xatol":1e-13})
            mn=min(mn,m.fun)
    U=cap(t)[2];assert mx<=U+1e-8
    return {"min":mn,"max":mx,"unconstrained_max":U,"upper_share_mean":[float(a[:,0].mean()),float(a[:,1].mean())]}
def audit(o,a):
    inp=json.loads(pinned("2e47ea66bd86f50201f25d0d11908daf50efbe62","prospective/macro_layered_sdm/B15_ACOUSTIC_INPUT.json","12639b6219274d1756a3755546aabbea41c093de"))
    d=pd.read_csv(io.BytesIO(pinned("33d12d9e6f2ca8b5082a66dbca14a04d84a336f9","prospective/macro_community_fd/wing_call_transfer/functional_layer_manuscript/traits.csv","4918c802c8eced5472e6e6bf791ee597abd6973f"))).set_index("species")
    assert d.index.is_unique
    old=json.loads(pinned("0591b2a32113a1036e7268aaca21ed1c77428d68","prospective/macro_community_fd/acoustic_detector_geometry_result.json","543244dc783051e1e3e47292b08a37333bcf316f"))
    use=[]
    for p in inp["panels"]:
        f=d.loc[p["s"],"PF"] if p["s"] in d.index else np.nan
        if sum(p["n"])>=5 and np.isfinite(f) and 10<=f<=110:
            assert p["s"] in a.index and abs(float(a.loc[p["s"],"PF"])-f)<1e-10
            use.append({**p,"PF":float(f)})
    assert len(inp["panels"])==85 and len(use)==41 and len({p["s"] for p in use})==22
    o["audit"]={};o["local"]={}
    for bins in (32,64):
        kernels=[kernel(p,p["PF"],bins) for p in use]
        for tol in (0,.05,.1):
            rows=[{"forest":p["f"],"species":p["s"],"PF":p["PF"],"bounds":bounds(K,p["n"],tol)} for p,K in zip(use,kernels)]
            widths=[r["bounds"][1]-r["bounds"][0] for r in rows if r["bounds"] is not None]
            fs={}
            for f in sorted({r["forest"] for r in rows}):
                rr=[r for r in rows if r["forest"]==f];vv=[r for r in rr if r["bounds"] is not None]
                g={"panels":len(rr),"feasible":len(vv)}
                if len(vv)>=2:g["feasible_only_partition"]=partition(np.log([r["PF"] for r in vv]),[r["bounds"] for r in vv])
                if len(vv)==len(rr):g["full_roster_partition"]=g["feasible_only_partition"]
                g["outer_relaxation_partition"]=partition(np.log([r["PF"] for r in rr]),[r["bounds"] if r["bounds"] is not None else [0,1] for r in rr])
                fs[f]=g
            o["local"][f"{bins}_{tol}"]={"panels":len(rows),"feasible":len(widths),"median_width":float(np.median(widths)),"full_width":sum(v>=1-1e-8 for v in widths),"forests":fs,"rows":rows}
            if tol==0:
                oldr={(r["forest"],r["species"]):r for r in old["bounds"][str(bins)]["rows"]};errors=[]
                assert len(oldr)==len(rows)
                for r in rows:
                    b=oldr[r["forest"],r["species"]].get("bounds");v=r["bounds"]
                    assert (b is None)==(v is None),"feasibility mismatch"
                    if v is not None:errors.extend(np.abs(np.array(v)-b).tolist())
                e=max(errors);assert e<1e-7,e
                o["audit"][str(bins)]={"panels":len(rows),"endpoints":len(errors),"maximum_abs_error":e}
    o["status"]="LOCAL_LP_VERIFIED";save(o)
    print("PARTIAL_ID_LOCAL",json.dumps({"audit":o["audit"],"local":{k:{a:b for a,b in v.items() if a!="rows"} for k,v in o["local"].items()}},allow_nan=False),flush=True)
def selftest():
    rng=np.random.default_rng(20261204);maxerr=0.
    for n in range(3,10):
        for _ in range(8):
            t=rng.normal(size=n);v,x,b=cap(t);c=t-t.mean();best=0.
            for bits in itertools.product((0.,1.),repeat=n):
                p=np.mean(bits)
                if p in (0,1):continue
                z=np.mean(c*bits);best=max(best,z*z/(p*(1-p)))
            maxerr=max(maxerr,abs(best-x))
    assert maxerr<1e-10
    return {"exhaustive_threshold_split_check_max_error":maxerr}
def quant(x):
    x=np.asarray(x,float);x=x[np.isfinite(x)]
    return {"n":len(x),"mean":float(x.mean()),"q05_median_q95":np.quantile(x,[.05,.5,.95]).tolist()} if len(x) else None
def map_atlas(o,a):
    z=artifact(15776319230,"a2f4121a330171947fb4f275933c25acedaf98f593ff607d21c05c79d9099a2e")
    prior=json.loads(z.read("acoustic_atmosphere_atlas.json"))
    raw=z.read("acoustic_atmosphere_atlas_96km.tif")
    assert hashlib.sha256(raw).hexdigest()=="193bd2eee10aeedb135024e6eb5262a58b9f587a5a65d33e298b2d37b57e2b15"
    names,X,shape,crs,T=read_ranges(o);ix={n:i for i,n in enumerate(names)};N=X.shape[1]
    sp=sorted(prior["species"]);assert len(sp)==262
    pf=np.array([float(a.loc[n,"PF"]) for n in sp]);assert np.allclose(pf,[prior["species"][n]["PF_kHz"] for n in sp],atol=0,rtol=0)
    M=X[[ix[n] for n in sp]];full=X.sum(0);cnt=M.sum(0);coverage=np.divide(cnt,full,out=np.zeros(N,float),where=full>0)
    with rasterio.MemoryFile(raw) as m,m.open() as ds:
        assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
        R=ds.read(1).ravel();mask=R!=ds.nodata;assert mask.sum()==8373
        assert np.array_equal(R[mask],full[mask]) and np.array_equal(ds.read(2).ravel()[mask],cnt[mask])
        assert np.allclose(ds.read(3).ravel()[mask],coverage[mask],rtol=1e-6,atol=1e-8)
    assert (cnt[mask]>=5).all() and (coverage[mask]>=.2).all()
    w=wing(o);joint=sorted(set(sp)&set(w.index));assert joint
    J=X[[ix[n] for n in joint]];jc=J.sum(0);jcov=np.divide(jc,full,out=np.zeros(N,float),where=full>0);jm=mask&(jc>=5)&(jcov>=.2)
    bands={};support={}
    def add(name,v,m):
        bands[name]=np.where(m&np.isfinite(v),v,-9999.).astype("float32").reshape(shape)
    add("mapped_richness",full,mask);add("acoustic_richness",cnt,mask);add("acoustic_coverage",coverage,mask);add("joint_richness",jc,jm);add("joint_coverage",jcov,jm)
    add("acoustic_partition_lower",np.zeros(N),mask);add("joint_partition_lower",np.zeros(N),jm)
    def evaluate(tag,mat,t,m):
        v=np.full(N,np.nan);a=np.full(N,np.nan);b=np.full(N,np.nan)
        for i in np.flatnonzero(m):
            v[i],a[i],b[i]=cap(t[mat[:,i]])
            if v[i]<=1e-15:b[i]=np.nan
        for label,x in (("variance",v),("between_variance_cap",a),("fraction_cap",b)):add(tag+"_"+label,x,m)
        support[tag]=(m,v,a,b)
    evaluate("acoustic_logPF",M,np.log(pf),mask)
    evaluate("joint_logPF",J,np.log([a.loc[n,"PF"] for n in joint]),jm)
    evaluate("joint_AR",J,w.loc[joint,"AR"].to_numpy(float),jm)
    evaluate("joint_logWL",J,np.log(w.loc[joint,"WL_N_m2"].to_numpy(float)),jm)
    rc=np.array(np.unravel_index(np.arange(N),shape)).T
    lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
    reg={"all":np.ones(N,bool)}
    for r,(l,h,bot,top) in REGIONS.items():reg[r]=(lon>=l)&(lon<=h)&(lat>=bot)&(lat<top)
    o["geographic"]={"acoustic_species":len(sp),"acoustic_cells":int(mask.sum()),"joint_species":len(joint),"joint_cells":int(jm.sum()),"regions":{}}
    for tag,(m,v,a,b) in support.items():
        o["geographic"]["regions"][tag]={r:{"cells":int((m&q).sum()),"variance":quant(v[m&q]),"absolute_cap":quant(a[m&q]),"fraction_cap":quant(b[m&q])} for r,q in reg.items()}
    path=Path("partial_id_vertical_fd_96km.tif")
    with rasterio.open(path,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
        ds.update_tags(interpretation="Potential two-layer partition bounds; no observed allocation; lower zero; equal species weights; separate trait maxima not jointly attained")
        for i,(n,x) in enumerate(bands.items(),1):ds.write(x,i);ds.set_band_description(i,n)
    with rasterio.open(path) as ds:
        for i,(n,x) in enumerate(bands.items(),1):assert ds.descriptions[i-1]==n and np.array_equal(ds.read(i),x)
    o["geographic"]["map"]={"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"bands":list(bands),"bytes":path.stat().st_size}
def main():
    o={"status":"START","limits":["model conditional bounds not confidence intervals","nominal archived recorder geometry","equal species weights not abundance","unobserved geographic cells have zero lower bound","separate trait caps not simultaneous multidimensional maxima","not calibrated 3D SDM"]}
    try:
        o["algebra_check"]=selftest()
        a=source(o);audit(o,a);map_atlas(o,a)
        o["status"]="COMPLETE_PARTIAL_ID_ATLAS";save(o)
        print("PARTIAL_ID_GEOGRAPHIC",json.dumps(o["geographic"],allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:200];save(o);raise
if __name__=="__main__":main()
