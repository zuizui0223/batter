"""Exact frequency-mixture integration for conditional two-detector vertical geometry."""
from pathlib import Path
import json,hashlib,io
import numpy as np,rasterio
from numpy.polynomial.legendre import leggauss
from pyproj import Transformer
from aviator_acoustic_variation import load,weight,evaluate,fit_predict,reach
from partial_id_vertical_fd import artifact,quant
from macro_fd_v4_global_ranges import wing,read_ranges,REGIONS
from macro_fd_v34_global_sensory_geography import source
from macro_fd_v5_structure import weights
OUT=Path("aviator_mixture_operator.json")
def save(o):
    OUT.write_text(json.dumps(o,indent=2,allow_nan=False)+"\n")
    print("MIXTURE_STAGE",o["status"],flush=True)
def ablate(d,s,a):
    z,f,v,i,j=a.T
    ok=np.isfinite(a).all(1)&(f>=10)&(f<=110)&(v>=0)&(i>0)&(j>=0)
    assert ok.sum()==2900
    d,s=d[ok],s[ok];z,f,v,i,j=a[ok].T;y=np.log(f);i=np.log(i);j=np.log1p(j)
    X={"H":z[:,None],"S":v[:,None],"HS":np.c_[z,v],"I":i[:,None],"D":j[:,None],"ID":np.c_[i,j],"HSI":np.c_[z,v,i],"HSD":np.c_[z,v,j],"B":np.c_[z,v,i,j]}
    P={k:np.empty(len(y)) for k in ["N",*X]}
    for day in sorted(set(d)):
        te=d==day;tr=~te;w=weight(d[tr],s[tr]);P["N"][te]=w@y[tr]
        for k,x in X.items():P[k][te]=fit_predict(x[tr],y[tr],w,x[te])
    w=weight(d,s);n=(P["N"]-y)**2;out={}
    for k,p in P.items():
        e=(p-y)**2
        g=[float(weight(d[d==day],s[d==day])@(n-e)[d==day]) for day in sorted(set(d))]
        out[k]={"MSE":float(w@e),"gain":float(w@(n-e)),"positive_dates":sum(v>0 for v in g),"date_gains":g,"leave_one_range":[float(min((sum(g)-v)/(len(g)-1) for v in g)),float(max((sum(g)-v)/(len(g)-1) for v in g))]}
    return out
def primitive(r,w,x):
    """Weighted antiderivative of max(r^2-u^2,0) from 0 to x."""
    r=np.asarray(r,float);w=np.asarray(w,float);x=np.asarray(x,float);i=np.argsort(r);r=r[i];w=w[i]/w.sum()
    p=np.r_[0.,np.cumsum(w)];p[-1]=1.
    p2=np.r_[0.,np.cumsum(w*r*r)];p3=np.r_[0.,np.cumsum(w*r*r*r)]
    t=np.abs(x);k=np.searchsorted(r,t,side="right")
    F=2*p3[k]/3+t*(p2[-1]-p2[k])-t*t*t*(1-p[k])/3
    return np.sign(x)*F
def operator(r,w,H):
    H=np.asarray(H,float);assert np.all(H>0)
    a=primitive(r,w,-.2*H);b=primitive(r,w,.3*H);c=primitive(r,w,.8*H)
    same=(b-a)/(.5*H);cross=(c-b)/(.5*H)
    assert np.min(cross)>=-1e-8 and np.min(same-cross)>=-1e-8
    cross=np.maximum(0.,cross);total=same+cross
    assert np.all(total>0)
    return np.clip((same-cross)/total,0,1),total
def test():
    rng=np.random.default_rng(20261204);err=0.;n=0
    nodes,ww=leggauss(3)
    for _ in range(130):
        r=np.exp(rng.uniform(-2,4,size=12));w=rng.random(len(r));w/=w.sum();H=float(rng.uniform(5,80))
        v,t=operator(r,w,[H]);q=[]
        for lo,hi in [(0,H/2),(H/2,H)]:
            val=0.
            for rad,wt in zip(r,w):
                l=max(lo,.2*H-rad);u=min(hi,.2*H+rad)
                if u>l:
                    z=(l+u)/2+(u-l)/2*nodes
                    val+=wt*(u-l)/2*np.dot(ww,np.maximum(0,rad**2-(z-.2*H)**2))/(hi-lo)
            q.append(val)
        e=max(abs(t[0]-sum(q)),abs(v[0]-(q[0]-q[1])/sum(q)))
        err=max(err,e);assert e<1e-9;n+=1
    assert operator([.1],[1.],[20.])[0][0]==1.
    return {"independent_quadrature_cases":n,"max_abs_discrepancy":err}
def main():
    o={"status":"START","limits":["single-species empirical logPF deviations used only as hypothetical shared scenario","detected localized calls, no silent calls or height-specific emission model","equal detector exposures and horizontally homogeneous half-canopy","no actual detection calibration or ecological SDM"]}
    try:
        o["selftest"]=test()
        z0=artifact(15804867372,"682789583d892c4715241400c739a46b18d2f319fba5238dd8b626183dfca76e")
        old=json.loads(z0.read("aviator_acoustic_variation.json"));assert old["status"]=="COMPLETE_OBSERVED_CALL_VARIATION"
        d,s,a=load(o)
        f=a[:,1];assert len(f)==2938 and np.isfinite(f).all() and np.all((f>=10)&(f<=110))
        w0=weight(d,s);logf=np.log(f);center=float(w0@logf);delta=logf-center
        assert abs(w0@delta)<1e-12
        var=float(w0@(delta**2));assert abs(var-old["cohorts"]["height5"]["logPF_variance"]["total"])<1e-10
        ab=ablate(d,s,a)
        for k in ("N","H","S","HS","B"):assert abs(ab[k]["MSE"]-old["cohorts"]["behavior5"]["held_date"][k]["MSE"])<1e-10
        o["ablation"]=ab;o["empirical_shape"]={"rows":len(f),"geometric_center_kHz":float(np.exp(center)),"log_variance":var,"delta_min_max":[float(delta.min()),float(delta.max())]}
        o["status"]="AVIATOR_REPLAYED";save(o)
        sc=artifact(15801010321,"f114585a7fa0b7b4f137352ecea4a86380b6564bd3fe4a2944f0fc7f926a058c")
        prev=json.loads(sc.read("structure_constrained_capacity.json"));assert prev["status"]=="COMPLETE_CONDITIONAL_STRUCTURE_CAPACITY"
        raw=sc.read("structure_constrained_capacity_96km.tif");assert hashlib.sha256(raw).hexdigest()=="5b5ed2d115e17401b49d1eb859d6672a576ede472dfb1ce73c312dc9021f9f49"
        at=artifact(15776319230,"a2f4121a330171947fb4f275933c25acedaf98f593ff607d21c05c79d9099a2e")
        atm=json.loads(at.read("acoustic_atmosphere_atlas.json"));assert len(atm["species"])==262
        a=source(o);w=wing(o);ns,R,shape,crs,T=read_ranges(o);ix={n:i for i,n in enumerate(ns)}
        joint=sorted(set(atm["species"])&set(w.index));assert len(joint)==147
        pf=a.loc[joint,"PF"].to_numpy(float);assert np.array_equal(pf,[atm["species"][n]["PF_kHz"] for n in joint])
        J=R[[ix[n] for n in joint]];full=R.sum(0);N=R.shape[1]
        with rasterio.MemoryFile(raw) as mem,mem.open() as ds:
            assert ds.shape==shape and ds.crs==crs and ds.transform.almost_equals(T)
            D={k:ds.read(i).ravel().astype(float) for i,k in enumerate(ds.descriptions,1)}
            base=D["matched_richness"]!=ds.nodata
        assert base.sum()==1585 and np.array_equal(D["matched_richness"][base],J.sum(0)[base])
        assert np.allclose(D["trait_coverage"][base],J.sum(0)[base]/full[base],atol=1e-7)
        H=D["RH98_m"];assert np.all(H[base]>5)
        rc=np.array(np.unravel_index(np.arange(N),shape)).T
        lon,lat=Transformer.from_crs(crs,4326,always_xy=True).transform(T.c+(rc[:,1]+.5)*T.a,T.f+(rc[:,0]+.5)*T.e)
        reg=np.full(N,"other",dtype="U24")
        for k,(l,h,b,t) in REGIONS.items():
            hit=(lon>=l)&(lon<=h)&(lat>=b)&(lat<t);assert np.all(reg[hit]=="other");reg[hit]=k
        assert np.all(reg[base]!="other")
        block=np.unique(rc//5,axis=0,return_inverse=True)[1]
        F=pf[:,None]*np.exp(delta[None,:]);inside=(F>=10)&(F<=110);mass=inside@w0
        exact=inside.all(1);broader=mass>=.9-1e-12;assert np.all(~exact|broader)
        o["cohorts"]={};o["status"]="MAP_ROSTER_VERIFIED";save(o)
        bands={}
        for name,keep in [("full",exact),("truncate90",broader)]:
            n=J[keep].sum(0);cov=np.divide(n,full,out=np.zeros(N,float),where=full>0)
            mask=base&(n>=5)&(cov>=.2);idx=np.flatnonzero(mask);assert len(idx)>0
            roster=np.flatnonzero(keep);present=J[roster][:,idx]
            u={"species":int(keep.sum()),"cells":len(idx),"original_cells":1585,"retained_weight":quant(mass[keep]),"scenarios":{}}
            o["cohorts"][name]=u
            def add(k,x):
                v=np.full(N,-9999.,dtype="float32");v[idx]=np.asarray(x,dtype="float32");bands[name+"_"+k]=v.reshape(shape)
            add("richness",n[idx]);add("coverage",cov[idx]);add("RH98_m",H[idx])
            for B in (40,60,80):
                for rho in (.5,1.):
                    data={k:np.zeros(len(idx)) for k in ("fixed_A","mixture_A","delta_A","abs_delta_A","kernel_ratio","centered_delta_A","frequency_retained_mass","log_center_shift")}
                    for j,sid in enumerate(roster):
                        hit=present[j];hh=H[idx[hit]]
                        if not hit.any():continue
                        freq=pf[sid]*np.exp(rho*delta)
                        q=(freq>=10)&(freq<=110);ww=w0[q].copy()
                        if name=="full":assert q.all()
                        assert ww.sum()>=.9-1e-12
                        freq=freq[q];ww/=ww.sum()
                        gm=float(np.exp(ww@np.log(freq)))
                        r=reach(freq,B)
                        a1,t1=operator(r,ww,hh)
                        a0,t0=operator(reach([pf[sid]],B),[1.],hh)
                        ag,tg=operator(reach([gm],B),[1.],hh)
                        vals=[a0,a1,a1-a0,abs(a1-a0),t1/t0,a1-ag,np.repeat(float(w0[q].sum()),len(hh)),np.repeat(float(np.log(gm/pf[sid])),len(hh))]
                        for k,v in zip(data,vals):data[k][hit]+=v
                    data={k:v/n[idx] for k,v in data.items()}
                    assert np.allclose(data["mixture_A"]-data["fixed_A"],data["delta_A"],atol=1e-12)
                    key=f"B{B}_rho{rho:g}"
                    sm={}
                    for rg in ["all",*REGIONS]:
                        q=np.ones(len(idx),bool) if rg=="all" else reg[idx]==rg
                        if not q.any():continue
                        m=np.zeros(N,bool);m[idx[q]]=True;wt=weights(reg,block,m)[idx[q]]
                        sm[rg]={"cells":int(q.sum()),"blocks":int(len(set(block[idx[q]]))),"metrics":{k:{"region_block_mean":float(wt@v[q]),"cell_equal":quant(v[q])} for k,v in data.items()}}
                    u["scenarios"][key]=sm
                    for k in ("fixed_A","mixture_A","delta_A","abs_delta_A","kernel_ratio","centered_delta_A"):add(key+"_"+k,data[k])
            print("MIXTURE_COHORT",name,json.dumps({"species":u["species"],"cells":u["cells"],"primary":u["scenarios"]["B60_rho1"]["all"]},allow_nan=False),flush=True)
        p=Path("aviator_mixture_operator_96km.tif")
        with rasterio.open(p,"w",driver="GTiff",width=shape[1],height=shape[0],count=len(bands),dtype="float32",crs=crs,transform=T,nodata=-9999.,compress="deflate") as ds:
            ds.update_tags(interpretation="Hypothetical acoustic frequency-mixture expected-record contrast, not actual detection probability or altitude")
            for i,(k,v) in enumerate(bands.items(),1):ds.write(v,i);ds.set_band_description(i,k)
        with rasterio.open(p) as ds:
            for i,(k,v) in enumerate(bands.items(),1):assert ds.descriptions[i-1]==k and np.array_equal(ds.read(i),v)
        o["map"]={"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),"bands":list(bands)}
        o["status"]="COMPLETE_CONDITIONAL_MIXTURE_OPERATOR";save(o)
        print("MIXTURE_RESULT",json.dumps({"ablation":ab,"selftest":o["selftest"],"empirical_shape":o["empirical_shape"],"support":{k:{"species":v["species"],"cells":v["cells"],"retained_weight":v["retained_weight"]} for k,v in o["cohorts"].items()},"map":o["map"]},allow_nan=False),flush=True)
    except Exception as e:
        o["last_status"]=o["status"];o["status"]="STOP";o["error"]=type(e).__name__+": "+str(e)[:240];save(o);raise
if __name__=="__main__":main()
